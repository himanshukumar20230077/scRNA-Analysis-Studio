"""Reproducible pipeline run summary and Markdown/JSON report generator."""
import json
import platform
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple
import pandas as pd


def generate_pipeline_report(
    config: Dict[str, Any],
    thresholds: Dict[str, Any],
    gate_results: Dict[str, Dict[str, Any]],
    qc_summary: Dict[str, Any],
    de_df: pd.DataFrame,
    grn_summary: Dict[str, Any],
    pathway_df: pd.DataFrame,
    reports_dir: str = "results/reports",
) -> Tuple[Path, Path]:
    """Generates both a machine-readable JSON run manifest and a human-readable Markdown report."""
    out_dir = Path(reports_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")

    pathway_summary = gate_results.get("gateway_5_pathway", {}).get("metrics", {})
    manifest = {
        "generated_at_utc": ts,
        "project": config.get("project", {}),
        "system_environment": {
            "python_version": platform.python_version(),
            "platform": platform.platform(),
        },
        "quality_gates": gate_results,
        "scanpy_qc_summary": qc_summary,
        "grn_summary": grn_summary,
        "de_design": de_df.attrs.get("de_design", {}) if de_df is not None else {},
        "population_de": de_df.attrs.get("population_de", {}) if de_df is not None else {},
        "top_differential_genes": de_df.head(10).astype(object).where(pd.notna(de_df.head(10)), None).to_dict(orient="records") if de_df is not None and not de_df.empty else [],
        "pathway_summary": pathway_summary,
        "pathway_enrichment": pathway_df.to_dict(orient="records") if pathway_df is not None and not pathway_df.empty else [],
        "configured_thresholds": thresholds,
    }

    json_path = out_dir / "pipeline_run_summary.json"
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, default=str)

    # Build Markdown report
    lines = [
        f"# Single-Cell RNA-seq Pipeline Execution & Quality-Gate Report",
        f"",
        f"- **Project Name**: {config.get('project', {}).get('name', 'scRNA-seq Analysis')}",
        f"- **Species**: {config.get('project', {}).get('species', 'Homo sapiens')}",
        f"- **Random Seed**: {config.get('project', {}).get('random_seed', 42)}",
        f"- **Generated Timestamp**: {ts}",
        f"- **Python / OS Platform**: Python {platform.python_version()} ({platform.platform()})",
        f"",
        f"## 1. Automated Quality Gate Outcomes",
        f"",
        f"| Gateway Stage | Status | Summary / Messages | Warnings |",
        f"| :--- | :--- | :--- | :--- |",
    ]

    for g_name, g_data in gate_results.items():
        status = g_data.get("status", "UNKNOWN")
        msgs = "; ".join(g_data.get("messages", [])) or "None"
        warns = "; ".join(g_data.get("warnings", [])) or "None"
        lines.append(f"| `{g_name}` | **{status}** | {msgs} | {warns} |")

    lines.extend([
        f"",
        f"## 2. Single-Cell Quality Control & Preprocessing Summary",
        f"",
        f"- **Input Source**: `{qc_summary.get('input_source', 'unknown')}`",
        f"- **Input Matrix**: `{qc_summary.get('input_matrix_path', 'unknown')}`",
        f"- **Execution Backend**: `{qc_summary.get('execution_backend', 'unknown')}`",
        f"- **Initial Matrix Dimensions**: {qc_summary.get('initial_cells', 0)} cells x {qc_summary.get('initial_genes', 0)} genes",
        f"- **Retained Post-QC Dimensions**: {qc_summary.get('retained_cells', 0)} cells x {qc_summary.get('retained_genes', 0)} genes",
        f"- **Highly Variable Genes Selected**: {qc_summary.get('n_hvgs_selected', 0)}",
        f"- **Principal Components Computed**: {qc_summary.get('n_pcs_computed', 0)} (Top 2 PCs explain {qc_summary.get('pca_variance_explained_top2', 0)}% variance)",
        f"- **Unsupervised Clusters Identified**: {qc_summary.get('n_clusters_found', 0)}",
        f"",
        f"## 3. Top Differentially Expressed Genes (Condition Comparison)",
        f"",
    ])

    if de_df is not None and not de_df.empty:
        if "de_method" in de_df.columns:
            lines.append(f"**DE method:** `{de_df.de_method.iloc[0]}` on log2(CPM + 1) of summed raw UMIs per sample. Complete donor pairs: {de_df.attrs.get('de_design', {}).get('n_donor_pairs', 0)}. Log2FC uses mean CPM + 1. Overall comparison is unstratified; no batch adjustment; not a count-likelihood DE method.")
            lines.append("")
        lines.append("| Gene | Log2FC | Pseudobulk P-val | Adjusted P-val (FDR) | Regulation |")
        lines.append("| :--- | :---: | :---: | :---: | :--- |")
        for _, r in de_df.head(10).iterrows():
            lines.append(
                f"| **{r['gene']}** | {r['log2fc']:.3f} | {r['pseudobulk_pval']:.2e} | {r['padj']:.2e} | {r['regulation']} |"
            )
    else:
        lines.append("_No differential expression table generated._")

    population = de_df.attrs.get("population_de", {}) if de_df is not None else {}
    if population.get("enabled"):
        lines.append("")
        lines.append("**Optional population DE:** Exploratory log2-CPM tests using the configured design; paired populations retain only complete eligible donor pairs. Global BH across all tested population-gene pairs; within-population BH also reported. Labels are not inferred cell types. Pathway analysis still uses overall DE.")
        for item in population.get("statuses", []):
            lines.append(f"- {item['population']}: {item['status']} ({item['n_reference_samples']} reference, {item['n_treatment_samples']} treatment samples).")
    else:
        lines.append("\nOptional population DE disabled.")

    lines.extend([
        f"",
        f"## 4. Gene Regulatory Network (GRN) & Pathway Enrichment Summary",
        f"",
        f"- **GRN Execution Mode**: `{grn_summary.get('execution_mode', 'N/A')}`",
        f"- **Transcription Factors Evaluated**: {grn_summary.get('n_tfs_evaluated', 0)}",
        f"- **Scored Regulons**: {grn_summary.get('n_regulons_scored', 0)}",
        f"",
    ])

    lines.extend([
        f"- **ORA method**: `{pathway_summary.get('ora_method', 'not verified')}`; eligible background: {pathway_summary.get('n_background_genes', 0)} genes; up/down queries: {pathway_summary.get('n_up_query', 0)}/{pathway_summary.get('n_down_query', 0)}.",
        f"- **Gene-set resource**: `{pathway_summary.get('resource', {})}`",
        f"- **GSEA status / method**: {pathway_summary.get('gsea_status', 'unknown')} / {pathway_summary.get('gsea_method')}; {pathway_summary.get('n_gsea_pathways', 0)} gene sets; GSEApy {pathway_summary.get('gseapy_version', 'unknown')}; {pathway_summary.get('permutation_num', 0)} permutations.",
        f"- **Activity method**: `{pathway_summary.get('activity_method', 'not verified')}`; Decoupler {pathway_summary.get('decoupler_version', 'unknown')}; matrix {pathway_summary.get('activity_shape', [])}.",
        "- Full outputs: `pathway_enrichment_ora.csv`, `pathway_enrichment_gsea.csv`, `pathway_gsea_ranking.csv`, `pathway_activity_scores.csv`, `pathway_activity_pvalues.csv`, `pathway_activity_network.csv`, `pathway_run_summary.json`.",
        "- GSEA uses the signed replicate-level t statistic; undefined statistics are excluded. Gene-set permutations do not provide independent donor-level inference. Ties and zero estimated permutation p/q values require caution. Activity scores are descriptive unsigned gene-set enrichment, not proof of pathway activation or independent condition-level significance.",
        "- ORA uses one-sided Fisher tests and BH across both tested directions; odds ratios use a 0.5 continuity correction. No significant DE genes means no ORA query, not a top-gene substitute.",
        "",
    ])
    if pathway_df is not None and not pathway_df.empty:
        lines.append("| Pathway Name | Direction | Overlap | Corrected Odds Ratio | P-value | Adjusted P-val (FDR) | Genes |")
        lines.append("| :--- | :--- | :---: | :---: | :---: | :---: | :--- |")
        for _, row in pathway_df.head(30).iterrows():
            lines.append(f"| `{row['pathway']}` | {row.get('direction', 'unknown')} | {row['overlap_count']}/{row['pathway_size']} | {row['odds_ratio']:.2f} | {row['pval']:.2e} | {row['padj']:.2e} | {row['overlapping_genes']} |")
        lines.append("\nFirst 30 ORA rows shown; see full CSV for all tests.")
    else:
        lines.append("_No eligible ORA tests; consult Gateway 5 and the pathway summary._")

    if pathway_summary.get("top_gsea"):
        lines.extend(["", "**GSEApy preranked enrichment (top 10 by q-value)**", "",
                      "| Pathway | ES | NES | Nominal P | FDR q |", "| :--- | ---: | ---: | ---: | ---: |"])
        for row in pathway_summary["top_gsea"]:
            lines.append(f"| `{row['pathway']}` | {row['ES']:.3f} | {row['NES']:.3f} | {row['NOM p-val']:.2e} | {row['FDR q-val']:.2e} |")
    lines.extend([
        f"",
        f"## 5. Scientific Limitations & Reproducibility Notes",
        f"",
        f"1. **Threshold Context**: All quality-control thresholds in `configs/thresholds.yaml` are starting points and must be calibrated for tissue type and sequencing chemistry.",
        f"2. **Biological Replication**: Condition comparisons require independent biological replicates (`sample_id`) to prevent pseudoreplication.",
        ("3. **GRN Mode Disclosure**: Actual GRNBoost2, cisTarget and AUCell executed successfully; motif support is computational inference, not proof of causal regulation."
         if grn_summary.get("execution_mode") == "external_pyscenic_cli" and gate_results.get("gateway_4_pyscenic", {}).get("status") == "PASS"
         else "3. **GRN Mode Disclosure**: No validated external pySCENIC result is established by this report. Demo scores are not motif-pruned regulons or actual AUCell."),
    ])

    md_path = out_dir / "pipeline_summary_report.md"
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return json_path, md_path
