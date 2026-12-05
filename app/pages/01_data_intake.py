"""Page 01: Module A — Data Intake, Format & Metadata Validation."""
import streamlit as st
from app.components.status_panel import render_gate_badge
from app.components.troubleshooting import render_exception_help, render_log_viewer
from pipeline.validation import load_yaml_config, validate_expression_and_metadata

st.title("01 — Module A: Data Intake & Metadata Validation")
st.markdown(
    "Validate that your gene expression count matrix and cell metadata table exist, match in cell IDs, "
    "contain non-negative finite values, and include biological replicate identifiers."
)

cfg = load_yaml_config("configs/default.yaml")
counts_path = st.text_input("Expression Count Matrix Path", value=cfg["paths"]["counts_matrix_path"])
meta_path = st.text_input("Cell Metadata Table Path", value=cfg["paths"]["metadata_path"])
species = st.selectbox("Species", ["Homo sapiens", "Mus musculus"], index=0)

if st.button("Run Data Intake Validation", type="primary"):
    try:
        res = validate_expression_and_metadata(counts_path, meta_path, expected_species=species)
        st.session_state["intake_result"] = res.to_dict()
    except Exception as exc:
        render_exception_help(exc)

if "intake_result" in st.session_state:
    render_gate_badge(st.session_state["intake_result"])

render_log_viewer()
