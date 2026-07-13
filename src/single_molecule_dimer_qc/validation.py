from __future__ import annotations
import pandas as pd

META_REQUIRED = {"movie_id", "receptor", "condition", "cell_id", "batch", "frame_rate_hz", "pixel_size_nm"}
TRACK_REQUIRED = {"movie_id", "track_id", "frame", "x_um", "y_um", "intensity", "quality"}
FUNCTION_REQUIRED = {"sample_id", "receptor", "condition", "batch", "gprotein_response", "beta_arrestin_response", "internalization_index"}


def _require(df: pd.DataFrame, cols: set[str], name: str) -> None:
    missing = cols.difference(df.columns)
    if missing:
        raise ValueError(f"{name} missing columns: {sorted(missing)}")
    if df.empty:
        raise ValueError(f"{name} is empty")


def validate_metadata(metadata: pd.DataFrame) -> pd.DataFrame:
    _require(metadata, META_REQUIRED, 'metadata')
    out = metadata.copy()
    for col in ["movie_id", "receptor", "condition", "cell_id", "batch"]:
        out[col] = out[col].astype(str)
    out['frame_rate_hz'] = pd.to_numeric(out['frame_rate_hz'], errors='raise')
    out['pixel_size_nm'] = pd.to_numeric(out['pixel_size_nm'], errors='raise')
    if out['movie_id'].duplicated().any():
        raise ValueError('movie_id must be unique in metadata')
    if (out['frame_rate_hz'] <= 0).any() or (out['pixel_size_nm'] <= 0).any():
        raise ValueError('frame_rate_hz and pixel_size_nm must be positive')
    return out.sort_values(['receptor','condition','batch','cell_id']).reset_index(drop=True)


def validate_tracks(tracks: pd.DataFrame, metadata: pd.DataFrame, name: str) -> pd.DataFrame:
    _require(tracks, TRACK_REQUIRED, name)
    out = tracks.copy()
    out['movie_id'] = out['movie_id'].astype(str)
    out['track_id'] = out['track_id'].astype(str)
    out['frame'] = pd.to_numeric(out['frame'], errors='raise').astype(int)
    for col in ['x_um','y_um','intensity','quality']:
        out[col] = pd.to_numeric(out[col], errors='raise')
    unknown = sorted(set(out['movie_id']) - set(metadata['movie_id']))
    if unknown:
        raise ValueError(f"{name} has unknown movie_id values: {unknown[:5]}")
    if (out['frame'] < 0).any() or (out['intensity'] <= 0).any():
        raise ValueError(f"{name} has invalid frame or intensity values")
    return out.reset_index(drop=True)


def validate_functional_assay(functional: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    _require(functional, FUNCTION_REQUIRED, 'functional_assay')
    out = functional.copy()
    for col in ['sample_id','receptor','condition','batch']:
        out[col] = out[col].astype(str)
    for col in ['gprotein_response','beta_arrestin_response','internalization_index']:
        out[col] = pd.to_numeric(out[col], errors='raise')
    valid_pairs = set(map(tuple, metadata[['receptor','condition','batch']].drop_duplicates().to_numpy()))
    bad = [tuple(x) for x in out[['receptor','condition','batch']].drop_duplicates().to_numpy() if tuple(x) not in valid_pairs]
    if bad:
        raise ValueError(f'functional assay contains receptor/condition/batch not found in metadata: {bad[:5]}')
    return out.reset_index(drop=True)
