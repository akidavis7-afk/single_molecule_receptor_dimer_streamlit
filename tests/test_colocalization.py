import pandas as pd
from single_molecule_dimer_qc.colocalization import detect_colocalization_events, summarize_colocalization_durations


def test_detects_close_tracks_and_duration():
    meta = pd.DataFrame({'movie_id':['m1'], 'receptor':['KOR'], 'condition':['baseline'], 'cell_id':['c1'], 'batch':['B1'], 'frame_rate_hz':[30], 'pixel_size_nm':[160]})
    a = pd.DataFrame({'movie_id':['m1','m1'], 'track_id':['a','a'], 'frame':[1,2], 'x_um':[0,0], 'y_um':[0,0], 'intensity':[1,1], 'quality':[1,1]})
    b = pd.DataFrame({'movie_id':['m1','m1'], 'track_id':['b','b'], 'frame':[1,2], 'x_um':[0.05,0.04], 'y_um':[0.02,0.03], 'intensity':[1,1], 'quality':[1,1]})
    events = detect_colocalization_events(a, b, threshold_um=0.2)
    durations = summarize_colocalization_durations(events, meta)
    assert len(events) == 2
    assert durations.iloc[0]['frames'] == 2
