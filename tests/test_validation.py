import pandas as pd
import pytest
from single_molecule_dimer_qc.validation import validate_metadata


def test_metadata_requires_unique_movie_id():
    df = pd.DataFrame({'movie_id':['m1','m1'], 'receptor':['KOR','KOR'], 'condition':['baseline','baseline'], 'cell_id':['c1','c2'], 'batch':['B1','B1'], 'frame_rate_hz':[30,30], 'pixel_size_nm':[160,160]})
    with pytest.raises(ValueError):
        validate_metadata(df)
