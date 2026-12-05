"""Main entry point for the Streamlit scRNA-seq Analysis Dashboard.

Launch command:
    streamlit run app/dashboard.py
"""
from pathlib import Path
import streamlit as st
from pipeline.validation import load_yaml_config

st.set_page_config(
    page_title="scRNA-seq Analysis Framework",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

st.title("🧬 Beginner-Friendly Single-Cell RNA-seq Analysis Framework")
st.markdown(
    """
    Welcome to the interactive **Single-Cell RNA-seq Analysis & Quality-Gate Dashboard**.
    This application guides you step-by-step from raw data validation through Scanpy single-cell
    clustering, pseudobulk differential expression, transcription factor regulon scoring, and
    pathway enrichment.

    **Safety Design**: No heavy computation runs automatically when you open or refresh a page.
    Every analysis stage is triggered explicitly via a **Run Module** button and guarded by an
    automated **PASS / WARNING / FAIL Quality Gate**.
    """
)

cfg_path = Path("configs/default.yaml")
thresh_path = Path("configs/thresholds.yaml")

col1, col2 = st.columns(2)
with col1:
    st.subheader("Active Project Configuration (`configs/default.yaml`)")
    if cfg_path.exists():
        cfg = load_yaml_config(str(cfg_path))
        st.json(cfg)
    else:
        st.error("Missing `configs/default.yaml`.")

with col2:
    st.subheader("Active Quality-Gate Thresholds (`configs/thresholds.yaml`)")
    if thresh_path.exists():
        thresh = load_yaml_config(str(thresh_path))
        st.json(thresh)
    else:
        st.error("Missing `configs/thresholds.yaml`.")

st.info(
    "Use the left sidebar to navigate sequentially through Modules **01_data_intake** to **07_reports**, "
    "or execute the entire workflow from the terminal via `python3 scripts/run_pipeline_cli.py`."
)
