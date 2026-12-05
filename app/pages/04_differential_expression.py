"""Page 04: Module D & Gateway 3 — Differential Gene Expression Analysis."""
from pathlib import Path
import pandas as pd
import streamlit as st
from app.components.plots import display_saved_plot, display_saved_table
from app.components.status_panel import render_gate_badge
from app.components.troubleshooting import render_exception_help, render_log_viewer
from pipeline.execution import run_module_d_differential_expression
from pipeline.gateways import evaluate_gateway_3_de
from pipeline.validation import load_yaml_config

st.title("04 — Module D: Differential Gene Expression & Gateway 3")
st.markdown(
    "Compare gene expression across experimental conditions (`Stimulated` vs `Control`) using "
    "summed raw UMI counts per sample and exploratory log2-CPM Welch or paired t-tests with FDR correction. "
    "Rerun Module C before Module D; paired mode requires explicit donor IDs. Neither method is batch-adjusted or a count-likelihood model."
)

cfg = load_yaml_config("configs/default.yaml")
thresh = load_yaml_config("configs/thresholds.yaml")

if st.button("Run Differential Expression Analysis", type="primary"):
    try:
        norm_p = Path("data/processed/normalized_log1p_matrix.csv")
        meta_p = Path("data/processed/processed_cell_metadata.csv")
        if not (norm_p.exists() and meta_p.exists()):
            st.error("Processed matrices not found. Please execute Module 03 (Scanpy Analysis) first.")
        else:
            log1p_df = pd.read_csv(norm_p, index_col=0)
            meta_df = pd.read_csv(meta_p, index_col=0)
            de_df = run_module_d_differential_expression(log1p_df, meta_df, cfg)
            g3 = evaluate_gateway_3_de(de_df, meta_df, cfg, thresh)
            st.session_state["gateway_3"] = g3.to_dict()
    except Exception as exc:
        render_exception_help(exc)

if "gateway_3" in st.session_state:
    render_gate_badge(st.session_state["gateway_3"])

display_saved_plot("results/plots/06_differential_expression_volcano.png", "Figure 6: Differential Expression Volcano Plot")
display_saved_table("results/tables/differential_expression_results.csv", "Differential Expression Statistical Results")
if cfg.get("differential_expression", {}).get("enable_population_de", False):
    st.caption("Optional population comparisons; cluster labels are not validated cell types. Global FDR covers all tested population-gene pairs.")
    display_saved_table("results/tables/population_de_status.csv", "Population DE eligibility")
    display_saved_table("results/tables/population_de_results.csv", "Population DE results")
render_log_viewer()
