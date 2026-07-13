from __future__ import annotations
import numpy as np
import pandas as pd


def filter_tracks(tracks: pd.DataFrame, min_quality: float = 0.80) -> pd.DataFrame:
    return tracks.loc[tracks['quality'] >= min_quality].copy()


def spot_density(tracks: pd.DataFrame, area_um2: float = 100.0) -> pd.DataFrame:
    per_movie = tracks.groupby(['movie_id','frame'], as_index=False).size().rename(columns={'size':'spots'})
    return per_movie.groupby('movie_id', as_index=False).agg(mean_spots=('spots','mean')).assign(mean_density_um2=lambda d: d['mean_spots'] / area_um2)


def detect_colocalization_events(channel_a: pd.DataFrame, channel_b: pd.DataFrame, threshold_um: float = 0.20) -> pd.DataFrame:
    rows = []
    for (movie_id, frame), a_group in channel_a.groupby(['movie_id','frame'], sort=False):
        b_group = channel_b[(channel_b['movie_id'] == movie_id) & (channel_b['frame'] == frame)]
        if b_group.empty:
            continue
        ax = a_group[['x_um','y_um']].to_numpy(float)
        bx = b_group[['x_um','y_um']].to_numpy(float)
        distances = np.sqrt(((ax[:, None, :] - bx[None, :, :]) ** 2).sum(axis=2))
        for i, j in zip(*np.where(distances <= threshold_um)):
            rows.append({
                'movie_id': movie_id, 'frame': int(frame),
                'track_a': str(a_group.iloc[i]['track_id']), 'track_b': str(b_group.iloc[j]['track_id']),
                'distance_um': float(distances[i, j]),
            })
    return pd.DataFrame(rows, columns=['movie_id','frame','track_a','track_b','distance_um'])


def summarize_colocalization_durations(events: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    if events.empty:
        return pd.DataFrame(columns=['movie_id','track_a','track_b','start_frame','end_frame','frames','duration_s','mean_distance_um'])
    rows = []
    for (movie_id, a, b), group in events.groupby(['movie_id','track_a','track_b'], sort=True):
        frames = sorted(group['frame'].unique())
        start = prev = frames[0]
        distances = {int(r.frame): float(r.distance_um) for r in group.itertuples()}
        for frame in frames[1:] + [None]:
            if frame is None or frame != prev + 1:
                subframes = list(range(start, prev + 1))
                fps = float(metadata.loc[metadata['movie_id'] == movie_id, 'frame_rate_hz'].iloc[0])
                rows.append({'movie_id': movie_id, 'track_a': a, 'track_b': b, 'start_frame': int(start), 'end_frame': int(prev), 'frames': len(subframes), 'duration_s': len(subframes) / fps, 'mean_distance_um': float(np.mean([distances[f] for f in subframes if f in distances]))})
                if frame is not None:
                    start = frame
            prev = frame if frame is not None else prev
    return pd.DataFrame(rows).sort_values(['movie_id','start_frame']).reset_index(drop=True)


def pair_cross_correlation_index(channel_a: pd.DataFrame, channel_b: pd.DataFrame, close_um: float = 0.10, far_inner_um: float = 0.40, far_outer_um: float = 0.50) -> pd.DataFrame:
    rows = []
    for movie_id in sorted(set(channel_a['movie_id']).intersection(channel_b['movie_id'])):
        close = far = frames_seen = 0
        for frame, a_group in channel_a[channel_a['movie_id']==movie_id].groupby('frame'):
            b_group = channel_b[(channel_b['movie_id']==movie_id) & (channel_b['frame']==frame)]
            if a_group.empty or b_group.empty:
                continue
            ax = a_group[['x_um','y_um']].to_numpy(float)
            bx = b_group[['x_um','y_um']].to_numpy(float)
            dist = np.sqrt(((ax[:, None, :] - bx[None, :, :]) ** 2).sum(axis=2))
            close += int((dist <= close_um).sum())
            far += int(((dist >= far_inner_um) & (dist <= far_outer_um)).sum())
            frames_seen += 1
        index = (close / max(frames_seen, 1)) / (far / max(frames_seen, 1) + 1e-9)
        rows.append({'movie_id': movie_id, 'close_pairs_per_frame': close / max(frames_seen, 1), 'far_pairs_per_frame': far / max(frames_seen, 1), 'colocalization_index': index})
    return pd.DataFrame(rows)
