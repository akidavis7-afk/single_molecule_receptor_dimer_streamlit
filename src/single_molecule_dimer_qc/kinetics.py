from __future__ import annotations
import numpy as np
import pandas as pd


def estimate_kinetics(durations: pd.DataFrame, metadata: pd.DataFrame, pccf: pd.DataFrame, channel_a_density: pd.DataFrame, channel_b_density: pd.DataFrame, min_duration_s: float = 0.066) -> pd.DataFrame:
    duration_meta = durations.merge(metadata[['movie_id','receptor','condition','batch','cell_id']], on='movie_id', how='left')
    pccf_meta = pccf.merge(metadata[['movie_id','receptor','condition','batch','cell_id']], on='movie_id', how='left')
    density = channel_a_density.merge(channel_b_density, on='movie_id', suffixes=('_a','_b'))
    density = density.merge(metadata[['movie_id','receptor','condition','batch','cell_id']], on='movie_id')
    rows = []
    for keys, group in pccf_meta.groupby(['receptor','condition','batch'], sort=True):
        dg = duration_meta[(duration_meta['receptor']==keys[0]) & (duration_meta['condition']==keys[1]) & (duration_meta['batch']==keys[2])]
        valid = dg.loc[dg['duration_s'] >= min_duration_s, 'duration_s']
        mean_duration = float(valid.mean()) if len(valid) else np.nan
        koff = float(1 / mean_duration) if mean_duration and np.isfinite(mean_duration) and mean_duration > 0 else np.nan
        idx = float(group['colocalization_index'].mean())
        dens_group = density[(density['receptor']==keys[0]) & (density['condition']==keys[1]) & (density['batch']==keys[2])]
        mean_density = float((dens_group['mean_density_um2_a'] + dens_group['mean_density_um2_b']).mean() / 2)
        # Demonstration-only Kd proxy: higher colocalization at fixed density gives lower Kd.
        kd_copies_um2 = mean_density / max(idx - 1.0, 0.05)
        kon = koff / kd_copies_um2 if np.isfinite(koff) and kd_copies_um2 > 0 else np.nan
        rows.append({'receptor': keys[0], 'condition': keys[1], 'batch': keys[2], 'events': int(len(valid)), 'mean_duration_s': mean_duration, 'koff_s_inv': koff, 'mean_density_copies_um2': mean_density, 'colocalization_index': idx, 'kd_copies_um2_proxy': kd_copies_um2, 'kon_um2_copy_s_proxy': kon})
    return pd.DataFrame(rows)


def summarize_kinetics_by_condition(kinetics: pd.DataFrame) -> pd.DataFrame:
    return kinetics.groupby(['receptor','condition'], as_index=False).agg(events=('events','sum'), mean_duration_ms=('mean_duration_s', lambda x: 1000 * np.nanmean(x)), mean_koff_s_inv=('koff_s_inv','mean'), mean_kd_copies_um2_proxy=('kd_copies_um2_proxy','mean'), mean_kon_um2_copy_s_proxy=('kon_um2_copy_s_proxy','mean'), mean_colocalization_index=('colocalization_index','mean')).sort_values(['receptor','condition'])


def functional_integration(kinetics_summary: pd.DataFrame, functional: pd.DataFrame) -> pd.DataFrame:
    func = functional.groupby(['receptor','condition'], as_index=False).agg(gprotein_response=('gprotein_response','mean'), beta_arrestin_response=('beta_arrestin_response','mean'), internalization_index=('internalization_index','mean'))
    out = kinetics_summary.merge(func, on=['receptor','condition'], how='left')
    out['gprotein_per_dimer_index'] = out['gprotein_response'] / out['mean_colocalization_index'].replace(0, np.nan)
    return out
