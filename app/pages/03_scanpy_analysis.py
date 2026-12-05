"""Page 03: Module C & Gateway 2 — Scanpy Single-Cell Preprocessing, UMAP & Clustering."""
import streamlit as st
from app.components.plots import display_saved_plot, display_saved_table
from app.components.status_panel import render_gate_badge
from app.components.troubleshooting import render_exception_help, render_log_viewer
from pipeline.execution import run_module_c_scanpy_analysis
from pipeline.gateways import evaluate_gateway_1_upstream, evaluate_gateway_2_scanpy_qc
from pipeline.validation import load_yaml_config

st.title("03 — Module C: Scanpy Single-Cell Analysis & Gateway 2")
cfg = load_yaml_config("configs/default.yaml")
thresh = load_yaml_config("configs/thresholds.yaml")

col1, col2, col3 = st.columns(3)
with col1:
    min_genes = st.number_input("Min Genes per Cell", value=int(thresh["gateway_2_scanpy_qc"]["min_genes_per_cell"]), min_value=1)
with col2:
    max_mt = st.number_input("Max Mitochondrial %", value=float(thresh["gateway_2_scanpy_qc"]["max_pct_counts_mt"]), min_value=1.0, max_value=100.0)
with col3:
    n_hvgs = st.number_input("Number of HVGs", value=int(cfg["scanpy_analysis"]["n_top_genes"]), min_value=5)

thresh["gateway_2_scanpy_qc"]["min_genes_per_cell"] = min_genes
thresh["gateway_2_scanpy_qc"]["max_pct_counts_mt"] = max_mt
cfg["scanpy_analysis"]["n_top_genes"] = n_hvgs

if st.button("Run Scanpy Preprocessing, Clustering & Marker Analysis", type="primary"):
    try:
        upstream_summary = st.session_state.get("up_summary")
        g1 = evaluate_gateway_1_upstream(cfg, thresh, upstream_summary)
        if g1.status == "FAIL":
            st.error("Cannot run Module C because Gateway 1 failed.")
            render_gate_badge(g1.to_dict())
        else:
            qc_sum, log1p_df, meta_df, markers_df = run_module_c_scanpy_analysis(
                cfg, thresh, upstream_summary=upstream_summary
            )
            st.caption(f"Input: {qc_sum['input_source']} · {qc_sum['input_matrix_path']}")
            g2 = evaluate_gateway_2_scanpy_qc(qc_sum, thresh)
            st.session_state["gateway_2"] = g2.to_dict()
    except Exception as exc:
        render_exception_help(exc)

if "gateway_2" in st.session_state:
    render_gate_badge(st.session_state["gateway_2"])

display_saved_plot("results/plots/01_qc_metrics_violin.png", "Figure 1: Per-Cell QC Metrics Distribution")
display_saved_plot("results/plots/02_qc_counts_vs_genes_scatter.png", "Figure 2: Total UMI Counts vs. Genes Colored by MT%")
display_saved_plot("results/plots/03_highly_variable_genes.png", "Figure 3: Highly Variable Gene Dispersion")
display_saved_plot("results/plots/04_umap_clusters_and_annotations.png", "Figure 4: 2D Manifold Embedding Colored by Cluster and Annotation")
display_saved_plot("results/plots/05_cluster_markers_heatmap.png", "Figure 5: Top Cluster Marker Genes Heatmap")
display_saved_table("results/tables/cluster_marker_genes.csv", "Cluster Marker Genes Table")
render_log_viewer()
