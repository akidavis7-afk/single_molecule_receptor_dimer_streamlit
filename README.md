# Single-molecule receptor dimer QC companion

Synthetic-data workflow for dual-color single-molecule receptor dimer analysis.

The project demonstrates a dry-lab support workflow for exported single-molecule
tracking tables: trajectory QC, colocalization event detection, duration
summaries, PCCF-like colocalization indexes, demonstration kinetic proxies, and
functional-assay integration.

This is not a reproduction of the Nature Communications paper and does not
claim to match the lab's internal mathematical model or imaging workflow.

[Click here to view the Live Interactive Web App Demo]( https://singlemoleculereceptordimerapp-eyfoyvugtu43vxy8anot5m.streamlit.app/)

## Local Windows CMD test

```cmd
python -m pip install -r requirements.txt
python -m pip install -e .
python run.py demo --data-dir data --config configs\demo.yaml --output-dir results\demo
python -m pytest -q
```

## Analyze exported tables

```cmd
python run.py analyze --metadata data\movie_metadata.csv --channel-a data\channel_a_tracks.csv --channel-b data\channel_b_tracks.csv --functional data\functional_assay.csv --config configs\demo.yaml --output-dir results\analysis
```

## Docker

```cmd
docker build -t single-molecule-receptor-dimer .
docker run --rm -v "%cd%\results:/app/results" single-molecule-receptor-dimer
```

## Input tables

- `movie_metadata.csv`: movie_id, receptor, condition, cell_id, batch, frame_rate_hz, pixel_size_nm
- `channel_a_tracks.csv`: movie_id, track_id, frame, x_um, y_um, intensity, quality
- `channel_b_tracks.csv`: same as channel A
- `functional_assay.csv`: sample_id, receptor, condition, batch, gprotein_response, beta_arrestin_response, internalization_index

## Main outputs

- `movie_qc.csv`
- `colocalization_events.csv`
- `duration_events.csv`
- `pccf_colocalization_index.csv`
- `kinetic_estimates_by_batch.csv`
- `kinetic_summary_by_condition.csv`
- `functional_integration.csv`
- `report.md`
- four summary PNG plots

## Scientific limitation

The Kd and kon values are demonstration proxies. Real analysis requires calibrated localization precision, photophysics, trajectory linking decisions, molecular-density correction, incidental-overlap correction, and the full theoretical model used by the laboratory.


## Streamlit interface

```cmd
python -m pip install -r requirements.txt
python -m pip install -e .
python run.py generate-demo --output-dir data
python -m streamlit run streamlit_app.py
```

Open `http://localhost:8501`.

Docker:

```cmd
docker build -t single-molecule-receptor-dimer-app .
docker run --rm -p 8501:8501 single-molecule-receptor-dimer-app
```
