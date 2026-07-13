from pathlib import Path

def test_streamlit_has_uploaders_and_path_patch():
    text = Path('streamlit_app.py').read_text(encoding='utf-8')
    assert 'file_uploader' in text
    assert 'SRC_DIR' in text
    assert 'Run single-molecule dimer analysis' in text
