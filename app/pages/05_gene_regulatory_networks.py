"""Page 05: Module E & Gateway 4 — Gene Regulatory Network & Regulon Activity Analysis."""
import json
from pathlib import Path
import pandas as pd
import streamlit as st
from app.components.plots import display_saved_plot, display_saved_table
from app.components.status_panel import render_gate_badge
from app.components.troubleshooting import render_exception_help, render_log_viewer
from pipeline.execution import run_module_e_grn_pyscenic
from pipeline.gateways import evaluate_gateway_4_pyscenic
from pipeline.validation import load_yaml_config

st.title("05 — Module E: Gene Regulatory Networks (pySCENIC / AUCell) & Gateway 4")
cfg = load_yaml_config("configs/default.yaml")
thresh = load_yaml_config("configs/thresholds.yaml")

if st.button("Run GRN Inference & Regulon Activity Scoring", type="primary"):
    try:
        proc_dir = Path(cfg["paths"]["data_processed_dir"])
        norm_p = proc_dir / "normalized_log1p_matrix.csv"
        meta_p = proc_dir / "processed_cell_metadata.csv"
        if not (norm_p.exists() and meta_p.exists()):
            st.error("Processed matrices not found. Please execute Module 03 first.")
        else:
            log1p_df = pd.read_csv(norm_p, index_col=0)
            meta_df = pd.read_csv(meta_p, index_col=0)
            grn_sum, adj_df, auc_df = run_module_e_grn_pyscenic(log1p_df, meta_df, cfg)
            g4 = evaluate_gateway_4_pyscenic(grn_sum, thresh)
            st.session_state["gateway_4"] = g4.to_dict()
    except Exception as exc:
        st.session_state.pop("gateway_4", None)
        render_exception_help(exc)

tables = Path(cfg["paths"]["results_tables_dir"])
plots = Path(cfg["paths"]["results_plots_dir"])
manifest = tables / "grn_run_summary.json"
if manifest.is_file():
    summary = json.loads(manifest.read_text())
    g4 = evaluate_gateway_4_pyscenic(summary, thresh)
    render_gate_badge(g4.to_dict())
    if g4.status != "FAIL" and summary.get("external_requested") == bool(cfg.get("grn_pyscenic", {}).get("enable_external_pyscenic")):
        external = summary["execution_mode"] == "external_pyscenic_cli"
        st.caption(f"Last completed run: {summary['execution_mode']}")
        display_saved_plot(str(plots / "07_regulon_activity_heatmap.png"), "Figure 7: Transcription Factor Regulon Activity Heatmap")
        display_saved_table(str(tables / "grn_tf_target_adjacencies.csv"), "GRNBoost2 TF-target importance" if external else "Demo Spearman co-expression associations")
        display_saved_table(str(tables / "regulon_auc_activity_matrix.csv"), "Per-cell AUCell activity scores" if external else "Demo rank-enrichment scores (not AUCell)")
        display_saved_table(str(tables / "grn_regulon_membership.csv"), "Regulon membership" if external else "Demo gene signatures")
    else:
        st.warning("No validated result for the current mode. Run Module E again; old artifacts are not current results.")
else:
    st.info("Run Module E to create a validated result manifest.")
render_log_viewer()
