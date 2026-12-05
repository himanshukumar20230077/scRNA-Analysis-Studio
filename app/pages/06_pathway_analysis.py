"""Page 06: Actual Module F and Gateway 5."""
import json
from pathlib import Path
import pandas as pd
import streamlit as st
from app.components.plots import display_saved_plot, display_saved_table
from app.components.status_panel import render_gate_badge
from app.components.troubleshooting import render_exception_help, render_log_viewer
from pipeline.execution import run_module_f_pathway_analysis, _pathway_settings, _pathway_gene_sets
from pipeline.gateways import evaluate_gateway_5_pathway
from pipeline.validation import load_yaml_config

st.title("06 — Module F: Pathway Enrichment & Activity / Gateway 5")
cfg = load_yaml_config("configs/default.yaml")
thresh = load_yaml_config("configs/thresholds.yaml")
tables = Path(cfg["paths"]["results_tables_dir"])
plots = Path(cfg["paths"]["results_plots_dir"])
proc = Path(cfg["paths"]["data_processed_dir"])
manifest = tables / "pathway_run_summary.json"
inputs = [tables / "differential_expression_results.csv", proc / "normalized_log1p_matrix.csv", proc / "processed_cell_metadata.csv"]
st.caption("Directional Fisher ORA, GSEApy prerank and Decoupler. Per-cell scores are descriptive, not donor-level significance.")
if st.button("Run Pathway Enrichment & Activity Analysis", type="primary"):
    try:
        tables.mkdir(parents=True, exist_ok=True)
        manifest.write_text(json.dumps({"status":"RUNNING"}))
        if not all(p.is_file() for p in inputs):
            raise FileNotFoundError("Required inputs missing. Run Modules 03 and 04 first.")
        de = pd.read_csv(inputs[0], dtype={"gene":str})
        expr = pd.read_csv(inputs[1], index_col=0)
        meta = pd.read_csv(inputs[2], index_col=0)
        summary, ora, activity = run_module_f_pathway_analysis(de,expr,meta,cfg,logs_dir=cfg["paths"]["logs_dir"])
    except Exception as exc:
        manifest.write_text(json.dumps({"status":"ERROR","error":str(exc)}))
        render_exception_help(exc)

if manifest.is_file():
    try:
        summary = json.loads(manifest.read_text())
        if summary.get("status") != "COMPLETED":
            raise ValueError("No completed pathway run: " + summary.get("error", summary.get("status", "unknown")))
        if summary.get("settings") != _pathway_settings(cfg):
            raise ValueError("Pathway configuration changed. Run Module F again.")
        if summary.get("resource") != _pathway_gene_sets(cfg)[1]:
            raise ValueError("Gene-set resource changed. Run Module F again.")
        if any(not p.is_file() or p.stat().st_mtime_ns > manifest.stat().st_mtime_ns for p in inputs):
            raise ValueError("Upstream inputs missing or newer than pathway results. Run Modules C/D/F as needed.")
        ora = pd.read_csv(tables / "pathway_enrichment_ora.csv")
        gate = evaluate_gateway_5_pathway(ora,summary,thresh)
        render_gate_badge(gate.to_dict())
        if gate.status != "FAIL":
            st.caption(f"Last completed result: {summary['resource']['library']} | {summary['activity_method']} | GSEA: {summary['gsea_status']}")
            c1,c2,c3=st.columns(3)
            c1.metric("ORA tests",summary["n_pathways_tested"])
            c2.metric("GSEA gene sets",summary["n_gsea_pathways"])
            c3.metric("Activity gene sets",summary["n_activity_pathways"])
            display_saved_plot(str(plots / "08_pathway_enrichment_barplot.png"), "Directional ORA")
            display_saved_table(str(tables / "pathway_enrichment_ora.csv"), "Fisher ORA — up/down queries")
            display_saved_plot(str(plots / "10_pathway_gsea_nes.png"), "GSEApy normalized enrichment scores")
            display_saved_table(str(tables / "pathway_enrichment_gsea.csv"), "Actual GSEApy results")
            display_saved_plot(str(plots / "09_pathway_activity_heatmap.png"), "Decoupler activity by group")
            display_saved_table(str(tables / "pathway_activity_scores.csv"), "Per-cell Decoupler scores")
            with st.expander("Pathway run provenance"):
                st.json(summary)
            st.download_button("Download pathway run summary", manifest.read_bytes(), file_name=manifest.name, mime="application/json")
    except Exception as exc:
        st.warning(f"No current validated pathway results: {exc}")
else:
    st.info("Run Module F to generate a pathway result manifest. Older tables are not shown as current results.")
render_log_viewer()
