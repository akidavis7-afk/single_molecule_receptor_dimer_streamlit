from pathlib import Path
import pandas as pd
from single_molecule_dimer_qc.synthetic import generate_demo_data
from single_molecule_dimer_qc.pipeline import AnalysisConfig, analyze_frames, save_results


def test_demo_pipeline_outputs(tmp_path: Path):
    data = tmp_path / 'data'; out = tmp_path / 'out'
    generate_demo_data(data, seed=123)
    results = analyze_frames(pd.read_csv(data/'movie_metadata.csv'), pd.read_csv(data/'channel_a_tracks.csv'), pd.read_csv(data/'channel_b_tracks.csv'), pd.read_csv(data/'functional_assay.csv'), AnalysisConfig())
    save_results(results, out)
    assert (out/'kinetic_summary_by_condition.csv').exists()
    assert (out/'functional_integration.csv').exists()
    assert (out/'report.md').exists()
    assert not results['kinetic_summary_by_condition'].empty
