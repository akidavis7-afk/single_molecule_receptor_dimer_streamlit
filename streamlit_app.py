from __future__ import annotations
from pathlib import Path
import sys
ROOT_DIR = Path(__file__).resolve().parent
SRC_DIR = ROOT_DIR / 'src'
if SRC_DIR.exists() and str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from io import BytesIO
import zipfile
import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from single_molecule_dimer_qc.pipeline import AnalysisConfig, analyze_frames
from single_molecule_dimer_qc.synthetic import generate_demo_data

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / 'data'

def ensure_demo():
    if not (DATA_DIR / 'movie_metadata.csv').exists():
        generate_demo_data(DATA_DIR)

def load_data(use_demo, uploads):
    if use_demo:
        ensure_demo()
        return (pd.read_csv(DATA_DIR/'movie_metadata.csv'), pd.read_csv(DATA_DIR/'channel_a_tracks.csv'), pd.read_csv(DATA_DIR/'channel_b_tracks.csv'), pd.read_csv(DATA_DIR/'functional_assay.csv'))
    missing = [k for k,v in uploads.items() if v is None]
    if missing:
        raise ValueError('Upload all four CSV files: ' + ', '.join(missing))
    return (pd.read_csv(uploads['metadata']), pd.read_csv(uploads['channel_a']), pd.read_csv(uploads['channel_b']), pd.read_csv(uploads['functional']))

def zip_tables(results):
    names = ['movie_qc','colocalization_events','duration_events','pccf_colocalization_index','kinetic_estimates_by_batch','kinetic_summary_by_condition','functional_integration']
    buffer = BytesIO()
    with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as z:
        for name in names:
            z.writestr(name + '.csv', results[name].to_csv(index=False))
    buffer.seek(0); return buffer.getvalue()

def simple_bar(df, x, y, title, ylabel):
    fig, ax = plt.subplots(figsize=(8,5))
    ax.bar(df[x].astype(str), df[y])
    ax.set_title(title); ax.set_ylabel(ylabel); ax.tick_params(axis='x', rotation=30)
    fig.tight_layout(); return fig

def integration_plot(df):
    fig, ax = plt.subplots(figsize=(8,5))
    ax.scatter(df['mean_colocalization_index'], df['gprotein_response'], s=80, alpha=0.75)
    for _, row in df.iterrows():
        ax.annotate(f"{row['receptor']} {row['condition']}", (row['mean_colocalization_index'], row['gprotein_response']), xytext=(5,5), textcoords='offset points', fontsize=8)
    ax.set_xlabel('Mean colocalization index'); ax.set_ylabel('G-protein response')
    ax.set_title('Dimerization proxy vs functional response'); ax.grid(alpha=0.25)
    fig.tight_layout(); return fig

st.set_page_config(page_title='Single-molecule receptor dimer QC', page_icon='🔬', layout='wide')
st.title('🔬 Single-molecule receptor dimer QC companion')
st.caption('Synthetic-data demonstration for dual-color receptor colocalization, duration, kinetic-proxy, and functional integration review.')
st.info('This app uses synthetic demonstration data. It is not a reproduction of the Nature Communications paper or the lab internal analysis pipeline.')

with st.sidebar:
    st.header('Settings')
    min_quality = st.slider('Minimum spot quality', 0.0, 1.0, 0.80, 0.01)
    threshold_um = st.slider('Colocalization threshold (µm)', 0.05, 0.50, 0.20, 0.01)
    close_um = st.slider('PCCF close radius (µm)', 0.05, 0.30, 0.10, 0.01)
    area_um2 = st.number_input('Analysis area (µm²)', min_value=10.0, max_value=1000.0, value=100.0, step=10.0)

tabs = st.tabs(['1. Data','2. Run analysis','3. Movie QC','4. Colocalization','5. Kinetics','6. Functional integration','About'])
with tabs[0]:
    source = st.radio('Data source', ['Bundled synthetic demonstration', 'Upload four CSV files'], horizontal=True)
    use_demo = source == 'Bundled synthetic demonstration'
    uploads = {'metadata': None, 'channel_a': None, 'channel_b': None, 'functional': None}
    if use_demo:
        ensure_demo(); st.success('Synthetic demo data are ready.')
        st.dataframe(pd.read_csv(DATA_DIR/'movie_metadata.csv'), width='stretch', hide_index=True)
    else:
        c1, c2 = st.columns(2)
        uploads['metadata'] = c1.file_uploader('movie_metadata.csv', type='csv')
        uploads['channel_a'] = c2.file_uploader('channel_a_tracks.csv', type='csv')
        uploads['channel_b'] = c1.file_uploader('channel_b_tracks.csv', type='csv')
        uploads['functional'] = c2.file_uploader('functional_assay.csv', type='csv')
with tabs[1]:
    if st.button('Run single-molecule dimer analysis', type='primary', width='stretch'):
        try:
            frames = load_data(use_demo, uploads)
            config = AnalysisConfig(min_quality=float(min_quality), colocalization_threshold_um=float(threshold_um), pccf_close_um=float(close_um), analysis_area_um2=float(area_um2))
            st.session_state['results'] = analyze_frames(*frames, config)
            st.success('Analysis completed.')
        except Exception as exc:
            st.error(str(exc))
    if 'results' in st.session_state:
        r = st.session_state['results']; c1,c2,c3,c4 = st.columns(4)
        c1.metric('Movies', r['metadata']['movie_id'].nunique())
        c2.metric('Channel A spots', len(r['channel_a_qc']))
        c3.metric('Channel B spots', len(r['channel_b_qc']))
        c4.metric('Duration events', len(r['duration_events']))
with tabs[2]:
    if 'results' not in st.session_state: st.warning('Run analysis first.')
    else: st.dataframe(st.session_state['results']['movie_qc'], width='stretch', hide_index=True)
with tabs[3]:
    if 'results' not in st.session_state: st.warning('Run analysis first.')
    else:
        r = st.session_state['results']
        st.dataframe(r['duration_events'].head(500), width='stretch', hide_index=True)
        fig = simple_bar(r['kinetic_summary_by_condition'], 'condition', 'mean_colocalization_index', 'Colocalization index by condition', 'Mean index')
        st.pyplot(fig, width='stretch'); plt.close(fig)
with tabs[4]:
    if 'results' not in st.session_state: st.warning('Run analysis first.')
    else:
        st.dataframe(st.session_state['results']['kinetic_summary_by_condition'], width='stretch', hide_index=True)
with tabs[5]:
    if 'results' not in st.session_state: st.warning('Run analysis first.')
    else:
        r = st.session_state['results']
        fig = integration_plot(r['functional_integration'])
        st.pyplot(fig, width='stretch'); plt.close(fig)
        st.dataframe(r['functional_integration'], width='stretch', hide_index=True)
        st.download_button('Download result tables as ZIP', data=zip_tables(r), file_name='single_molecule_dimer_results.zip', mime='application/zip', width='stretch')
with tabs[6]:
    st.markdown("""
### Scope
This app starts from already exported spot/track tables. It does not perform raw microscopy segmentation, localization fitting, camera calibration, or lab-specific mathematical modeling.

### Required CSV files
- `movie_metadata.csv`
- `channel_a_tracks.csv`
- `channel_b_tracks.csv`
- `functional_assay.csv`

### Caveat
Kd and kon are demonstration proxies here. Real single-molecule receptor-dimer analysis needs calibrated localization precision, photophysics correction, density correction, incidental-overlap controls, and lab-specific modeling.
""")
