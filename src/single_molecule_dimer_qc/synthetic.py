from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd

RECEPTORS = ['KOR', 'MOR', 'DOR']
CONDITIONS = ['baseline', 'ctail_blocker', 'agonist']


def _motion(rng, start_x, start_y, frames, diffusion=0.025):
    dx = rng.normal(0, diffusion, size=len(frames)).cumsum()
    dy = rng.normal(0, diffusion, size=len(frames)).cumsum()
    return start_x + dx, start_y + dy


def generate_demo_data(output_dir: Path, seed: int = 20260713) -> None:
    rng = np.random.default_rng(seed)
    output_dir.mkdir(parents=True, exist_ok=True)
    meta, a_rows, b_rows, func = [], [], [], []
    movie_counter = 1
    for batch in ['B1','B2']:
        for receptor in RECEPTORS:
            for condition in CONDITIONS:
                # Synthetic biological pattern: blocker reduces dimerization; agonist modestly changes functional readout.
                base_events = {'KOR': 3, 'MOR': 2, 'DOR': 2}[receptor]
                if condition == 'ctail_blocker':
                    event_multiplier = 0.35
                elif condition == 'agonist':
                    event_multiplier = 1.15
                else:
                    event_multiplier = 1.0
                for cell in range(1, 2):
                    movie_id = f'M{movie_counter:03d}'
                    movie_counter += 1
                    meta.append({
                        'movie_id': movie_id, 'receptor': receptor, 'condition': condition,
                        'cell_id': f'{batch}_C{cell}', 'batch': batch,
                        'frame_rate_hz': 30, 'pixel_size_nm': 160,
                    })
                    frames = np.arange(0, 35)
                    n_a = rng.integers(4, 7)
                    n_b = rng.integers(4, 7)
                    # Non-interacting tracks
                    for i in range(n_a):
                        x0, y0 = rng.uniform(0, 10), rng.uniform(0, 10)
                        xs, ys = _motion(rng, x0, y0, frames)
                        keep = rng.random(len(frames)) > 0.20
                        for f, x, y in zip(frames[keep], xs[keep], ys[keep]):
                            a_rows.append({'movie_id': movie_id, 'track_id': f'A{i:03d}', 'frame': int(f), 'x_um': x, 'y_um': y, 'intensity': rng.normal(1400, 180), 'quality': rng.uniform(0.82, 1.0)})
                    for i in range(n_b):
                        x0, y0 = rng.uniform(0, 10), rng.uniform(0, 10)
                        xs, ys = _motion(rng, x0, y0, frames)
                        keep = rng.random(len(frames)) > 0.20
                        for f, x, y in zip(frames[keep], xs[keep], ys[keep]):
                            b_rows.append({'movie_id': movie_id, 'track_id': f'B{i:03d}', 'frame': int(f), 'x_um': x, 'y_um': y, 'intensity': rng.normal(1350, 175), 'quality': rng.uniform(0.82, 1.0)})
                    # Inject co-diffusing synthetic dimer segments.
                    n_events = rng.poisson(base_events * event_multiplier)
                    for j in range(n_events):
                        start = int(rng.integers(3, 28))
                        dur = int(np.clip(rng.gamma(shape=3.0, scale=2.0), 2, 14))
                        ev_frames = np.arange(start, min(start + dur, 34))
                        x0, y0 = rng.uniform(1, 9), rng.uniform(1, 9)
                        xs, ys = _motion(rng, x0, y0, ev_frames, diffusion=0.018)
                        for f, x, y in zip(ev_frames, xs, ys):
                            a_rows.append({'movie_id': movie_id, 'track_id': f'AD{j:03d}', 'frame': int(f), 'x_um': x, 'y_um': y, 'intensity': rng.normal(1500, 130), 'quality': rng.uniform(0.90, 1.0)})
                            b_rows.append({'movie_id': movie_id, 'track_id': f'BD{j:03d}', 'frame': int(f), 'x_um': x + rng.normal(0, 0.045), 'y_um': y + rng.normal(0, 0.045), 'intensity': rng.normal(1450, 130), 'quality': rng.uniform(0.90, 1.0)})
                for rep in range(1, 4):
                    dimer_factor = {'baseline': 1.0, 'ctail_blocker': 0.55, 'agonist': 1.08}[condition]
                    receptor_factor = {'KOR': 1.18, 'MOR': 0.98, 'DOR': 1.10}[receptor]
                    gprotein = 1.0 * receptor_factor
                    barr = 0.65 * receptor_factor
                    if condition == 'ctail_blocker' and receptor in ['KOR', 'DOR']:
                        gprotein *= {'KOR': 1.20, 'DOR': 0.82}[receptor]
                    if condition == 'agonist':
                        gprotein *= 1.35
                        barr *= 1.25
                    func.append({'sample_id': f'{receptor}_{condition}_{batch}_R{rep}', 'receptor': receptor, 'condition': condition, 'batch': batch, 'gprotein_response': rng.normal(gprotein, 0.08), 'beta_arrestin_response': rng.normal(barr, 0.06), 'internalization_index': rng.normal(0.55 * dimer_factor, 0.05)})
    pd.DataFrame(meta).to_csv(output_dir / 'movie_metadata.csv', index=False)
    pd.DataFrame(a_rows).to_csv(output_dir / 'channel_a_tracks.csv', index=False)
    pd.DataFrame(b_rows).to_csv(output_dir / 'channel_b_tracks.csv', index=False)
    pd.DataFrame(func).to_csv(output_dir / 'functional_assay.csv', index=False)
