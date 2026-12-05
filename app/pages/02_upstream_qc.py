"""Page 02: Module B & Gateway 1 — Upstream FASTQ QC & Cell Ranger Orchestration."""
import streamlit as st
from app.components.status_panel import render_gate_badge
from app.components.troubleshooting import render_exception_help, render_log_viewer
from pipeline.execution import run_module_b_upstream_qc
from pipeline.gateways import evaluate_gateway_1_upstream
from pipeline.validation import load_yaml_config

st.title("02 — Module B: Upstream Quality Control & Gateway 1")
st.markdown(
    "Inspect sequencing read quality with **FastQC** and **MultiQC**, or verify readiness of a "
    "precomputed expression matrix via **Gateway 1** before launching Scanpy."
)

cfg = load_yaml_config("configs/default.yaml")
thresh = load_yaml_config("configs/thresholds.yaml")

if st.button("Evaluate Gateway 1 & Upstream Status", type="primary"):
    try:
        up_summary = run_module_b_upstream_qc(cfg, logs_dir=cfg["paths"]["logs_dir"], thresholds=thresh)
        g1_res = evaluate_gateway_1_upstream(cfg, thresh, up_summary)
        st.session_state["up_summary"] = up_summary
        st.session_state["gateway_1"] = g1_res.to_dict()
    except Exception as exc:
        render_exception_help(exc)

if "gateway_1" in st.session_state:
    render_gate_badge(st.session_state["gateway_1"])
if "up_summary" in st.session_state:
    st.subheader("Upstream Execution Summary")
    st.json(st.session_state["up_summary"])

render_log_viewer()
