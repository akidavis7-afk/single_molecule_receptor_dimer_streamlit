from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Any
import pandas as pd
import yaml

from .validation import validate_metadata, validate_tracks, validate_functional_assay
from .colocalization import filter_tracks, detect_colocalization_events, summarize_colocalization_durations, pair_cross_correlation_index, spot_density
from .kinetics import estimate_kinetics, summarize_kinetics_by_condition, functional_integration
from .plots import plot_duration_histogram, plot_colocalization_index, plot_kinetic_constants, plot_functional_integration

@dataclass(frozen=True)
class AnalysisConfig:
    min_quality: float = 0.80
    colocalization_threshold_um: float = 0.20
    pccf_close_um: float = 0.10
    pccf_far_inner_um: float = 0.40
    pccf_far_outer_um: float = 0.50
    analysis_area_um2: float = 100.0
    min_duration_s: float = 0.066


def load_config(path: Path) -> AnalysisConfig:
    raw = yaml.safe_load(path.read_text(encoding='utf-8')) if path.exists() else {}
    return AnalysisConfig(**(raw or {}))


def analyze_frames(metadata: pd.DataFrame, channel_a: pd.DataFrame, channel_b: pd.DataFrame, functional: pd.DataFrame, config: AnalysisConfig) -> dict[str, Any]:
    metadata = validate_metadata(metadata)
    channel_a = validate_tracks(channel_a, metadata, 'channel_a_tracks')
    channel_b = validate_tracks(channel_b, metadata, 'channel_b_tracks')
    functional = validate_functional_assay(functional, metadata)
    channel_a_qc = filter_tracks(channel_a, config.min_quality)
    channel_b_qc = filter_tracks(channel_b, config.min_quality)
    events = detect_colocalization_events(channel_a_qc, channel_b_qc, config.colocalization_threshold_um)
    durations = summarize_colocalization_durations(events, metadata)
    pccf = pair_cross_correlation_index(channel_a_qc, channel_b_qc, config.pccf_close_um, config.pccf_far_inner_um, config.pccf_far_outer_um)
    density_a = spot_density(channel_a_qc, config.analysis_area_um2)
    density_b = spot_density(channel_b_qc, config.analysis_area_um2)
    kinetics = estimate_kinetics(durations, metadata, pccf, density_a, density_b, config.min_duration_s)
    kinetics_summary = summarize_kinetics_by_condition(kinetics)
    integrated = functional_integration(kinetics_summary, functional)
    movie_qc = metadata.merge(density_a.rename(columns={'mean_density_um2':'density_a_um2'}), on='movie_id').merge(density_b.rename(columns={'mean_density_um2':'density_b_um2'}), on='movie_id').merge(pccf, on='movie_id')
    return {'metadata': metadata, 'channel_a_qc': channel_a_qc, 'channel_b_qc': channel_b_qc, 'colocalization_events': events, 'duration_events': durations, 'pccf_colocalization_index': pccf, 'movie_qc': movie_qc, 'kinetic_estimates_by_batch': kinetics, 'kinetic_summary_by_condition': kinetics_summary, 'functional_integration': integrated}


def save_results(results: dict[str, Any], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    table_names = ['movie_qc','colocalization_events','duration_events','pccf_colocalization_index','kinetic_estimates_by_batch','kinetic_summary_by_condition','functional_integration']
    for name in table_names:
        results[name].to_csv(output_dir / f'{name}.csv', index=False)
    plot_duration_histogram(results['duration_events'], output_dir / 'colocalization_duration_histogram.png')
    plot_colocalization_index(results['kinetic_summary_by_condition'], output_dir / 'colocalization_index_by_condition.png')
    plot_kinetic_constants(results['kinetic_summary_by_condition'], output_dir / 'koff_summary.png')
    plot_functional_integration(results['functional_integration'], output_dir / 'functional_integration_scatter.png')
    report = [
        '# Single-molecule receptor dimer QC report', '',
        'Synthetic demonstration data only. This is not a reproduction of the Nature Communications paper or the lab internal analysis pipeline.', '',
        f"Movies: **{results['metadata']['movie_id'].nunique()}**", '',
        f"Colocalization events: **{len(results['duration_events'])}**", '',
        '## Kinetic summary by condition', '',
        results['kinetic_summary_by_condition'].to_markdown(index=False), '',
        '## Important limitation', '',
        'The Kd and kon values are demonstration proxies. Real analysis needs calibrated localization precision, photophysics, trajectory linking decisions, density corrections, and the full mathematical model used by the laboratory.'
    ]
    (output_dir / 'report.md').write_text('\n'.join(report), encoding='utf-8')


def run_from_paths(metadata_path: Path, channel_a_path: Path, channel_b_path: Path, functional_path: Path, config_path: Path, output_dir: Path) -> None:
    results = analyze_frames(pd.read_csv(metadata_path), pd.read_csv(channel_a_path), pd.read_csv(channel_b_path), pd.read_csv(functional_path), load_config(config_path))
    save_results(results, output_dir)
