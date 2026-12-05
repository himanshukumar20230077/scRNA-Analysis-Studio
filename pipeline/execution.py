"""Modules B, C, D, E, F: Upstream orchestration and downstream single-cell analysis engines."""
import csv
import gzip
import json
import os
import shlex
import shutil
import subprocess
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Dict, List, Optional, Tuple
from zipfile import BadZipFile, ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats, sparse
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform

from pipeline.cellranger import read_cellranger_input, run_cellranger_count
from pipeline.logging_config import record_audit_event, setup_logger
from pipeline.native_scanpy import scanpy_markers, scanpy_process, scanpy_qc


# Built-in curated human immune & cellular hallmark gene sets (HGNC symbols)
BUILTIN_GENE_SETS: Dict[str, List[str]] = {
    "T_Cell_Receptor_Signaling": [
        "CD3D", "CD3E", "CD3G", "CD2", "IL7R", "CCR7", "LCK", "ZAP70", "CD8A", "CD8B", "TCF7", "LEF1"
    ],
    "Cytotoxic_NK_Effector_Function": [
        "GNLY", "NKG7", "GZMB", "GZMA", "PRF1", "KLRD1", "FGFBP2", "CST7", "IFNG", "TBX21"
    ],
    "B_Cell_Antigen_Presentation": [
        "MS4A1", "CD79A", "CD79B", "CD19", "HLA-DRA", "HLA-DRB1", "CD74", "BANK1", "PAX5", "SPIB"
    ],
    "Myeloid_Inflammatory_Response": [
        "LYZ", "S100A8", "S100A9", "CD14", "LGALS3", "FCGR3A", "MS4A7", "CST3", "IL1B", "TNF", "SPI1", "CEBPB"
    ],
    "Interferon_Alpha_Beta_Signaling": [
        "ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF7", "IRF1", "CXCL10", "RSAD2"
    ],
    "Oxidative_Phosphorylation_Mito": [
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ND1", "MT-ND2", "MT-ND4", "MT-ATP6"
    ],
}

# Built-in known Human Transcription Factors (Lambert et al. / cisTarget subset)
BUILTIN_HUMAN_TFS: List[str] = [
    "STAT1", "IRF7", "IRF1", "TCF7", "LEF1", "TBX21", "PAX5", "SPIB", "SPI1", "CEBPB"
]


def benjamini_hochberg_fdr(pvals: np.ndarray) -> np.ndarray:
    """Computes Benjamini-Hochberg False Discovery Rate (FDR) adjusted p-values."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    nan_mask = np.isnan(p)
    valid_p = p[~nan_mask]
    m = len(valid_p)
    if m == 0:
        return p

    order = np.argsort(valid_p)
    ranked_p = valid_p[order]
    ranks = np.arange(1, m + 1, dtype=float)
    adj = ranked_p * m / ranks
    # Enforce monotonicity from largest to smallest rank
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)

    out_valid = np.empty_like(valid_p)
    out_valid[order] = adj
    out = np.full(n, np.nan, dtype=float)
    out[~nan_mask] = out_valid
    return out


# ==============================================================================
# MODULE B: UPSTREAM QUALITY CONTROL & CELL RANGER ORCHESTRATION
# ==============================================================================
def _run_qc_command(command, summary, logger):
    summary["executed_commands"].append(shlex.join(command))
    logger.info("Running %s", shlex.join(command))
    proc = subprocess.run(command, capture_output=True, text=True, errors="replace", check=False)
    if proc.stdout.strip():
        logger.info("%s", proc.stdout.strip())
    if proc.stderr.strip():
        logger.warning("%s", proc.stderr.strip())
    if proc.returncode != 0:
        detail = (proc.stderr.strip() or proc.stdout.strip()).splitlines()
        raise ValueError(f"{Path(command[0]).name} exited with code {proc.returncode}"
                         + (f": {detail[-1]}" if detail else ""))
    return proc.stdout.strip() or proc.stderr.strip()


def _require_qc_file(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing or empty QC output: {path}")


def _fastqc_zip_warnings(path):
    _require_qc_file(path)
    with ZipFile(path) as archive:
        members = archive.namelist()
        data = [name for name in members if name.endswith("/fastqc_data.txt")]
        summaries = [name for name in members if name.endswith("/summary.txt")]
        if len(data) != 1 or len(summaries) != 1 or not archive.getinfo(data[0]).file_size:
            raise ValueError(f"Invalid FastQC ZIP: {path}")
        rows = [line.split("\t") for line in archive.read(summaries[0]).decode("utf-8").splitlines()]
        if not rows or any(len(row) != 3 or row[0] not in {"PASS", "WARN", "FAIL"} for row in rows):
            raise ValueError(f"Invalid FastQC summary: {path}")
    return [f"FastQC {status}: {filename} / {metric}" for status, metric, filename in rows
            if status != "PASS"]


def _fastqc_inputs(fastq_dir, min_size):
    if not fastq_dir.is_dir():
        raise ValueError(f"FASTQ directory does not exist: {fastq_dir}")
    suffixes = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
    inputs = []
    stems = set()
    for path in sorted(fastq_dir.iterdir()):
        suffix = next((item for item in suffixes if path.name.endswith(item)), None)
        if suffix is None or not path.is_file():
            continue
        if path.stat().st_size < min_size:
            raise ValueError(f"FASTQ file is smaller than {min_size} bytes: {path}")
        opener = gzip.open if suffix.endswith(".gz") else open
        with opener(path, "rb") as handle:
            if not handle.readline().startswith(b"@"):
                raise ValueError(f"FASTQ file has an invalid first record header: {path}")
        stem = path.name[:-len(suffix)]
        if stem in stems:
            raise ValueError(f"FASTQ inputs would overwrite the same FastQC reports: {stem}")
        stems.add(stem)
        inputs.append((path, stem))
    if not inputs:
        raise ValueError(f"No FASTQ files found in {fastq_dir}")
    return inputs


def _run_fastq_qc(up_cfg, qc_dir, min_size, summary, logger):
    fastqc_enabled = up_cfg.get("enable_fastqc", False)
    fastqc_zips = []
    for tool in ("fastqc", "multiqc"):
        if not up_cfg.get(f"enable_{tool}", False):
            continue
        status = f"{tool}_status"
        binary = shutil.which(tool)
        if binary is None:
            summary[status] = "MISSING_BINARY"
            summary["errors"].append(f"{tool} is enabled but missing from PATH.")
            continue
        try:
            version = _run_qc_command([binary, "--version"], summary, logger)
            if not version:
                raise ValueError(f"{tool} returned no version information.")
            summary["tool_versions"][tool] = version
            with TemporaryDirectory(prefix=f".{tool}-", dir=qc_dir) as staging_dir:
                staging = Path(staging_dir)
                if tool == "fastqc":
                    threads = up_cfg.get("localcores", 2)
                    if type(threads) is not int or threads < 1:
                        raise ValueError("upstream.localcores must be a positive integer.")
                    inputs = _fastqc_inputs(Path(up_cfg.get("fastq_dir", "data/raw/fastqs")), min_size)
                    command = [binary, "--outdir", str(staging), "--threads", str(threads)]
                    _run_qc_command(command + [str(path) for path, _ in inputs], summary, logger)
                    reports = []
                    for _, stem in inputs:
                        html = staging / f"{stem}_fastqc.html"
                        archive = staging / f"{stem}_fastqc.zip"
                        _require_qc_file(html)
                        summary["warnings"].extend(_fastqc_zip_warnings(archive))
                        reports.extend((html, archive))
                    for report in reports:
                        destination = qc_dir / report.name
                        report.replace(destination)
                        summary["outputs"][tool].append(str(destination))
                    fastqc_zips = [qc_dir / report.name for report in reports if report.suffix == ".zip"]
                else:
                    if fastqc_enabled and summary["fastqc_status"] != "COMPLETED":
                        raise ValueError("MultiQC needs successful FastQC output from this run.")
                    if not fastqc_enabled:
                        fastqc_zips = sorted(qc_dir.glob("*_fastqc.zip"))
                        for archive in fastqc_zips:
                            summary["warnings"].extend(_fastqc_zip_warnings(archive))
                    if not fastqc_zips:
                        raise ValueError(f"No FastQC ZIP reports to aggregate in {qc_dir}.")
                    command = [binary, "--module", "fastqc", "--outdir", str(staging)]
                    _run_qc_command(command + [str(path) for path in fastqc_zips], summary, logger)
                    report = staging / "multiqc_report.html"
                    table = staging / "multiqc_data" / "multiqc_fastqc.txt"
                    _require_qc_file(report)
                    _require_qc_file(table)
                    with table.open(encoding="utf-8", newline="") as handle:
                        rows = list(csv.DictReader(handle, delimiter="\t"))
                    if len(rows) != len(fastqc_zips):
                        raise ValueError(f"MultiQC reported {len(rows)} samples for "
                                         f"{len(fastqc_zips)} FastQC ZIPs.")
                    shutil.copytree(table.parent, qc_dir / table.parent.name, dirs_exist_ok=True)
                    report.replace(qc_dir / report.name)
                    summary["outputs"][tool] = [
                        str(qc_dir / report.name),
                        str(qc_dir / table.parent.name / table.name),
                    ]
            summary[status] = "COMPLETED"
        except (ValueError, OSError, EOFError, BadZipFile) as exc:
            summary[status] = "FAILED"
            summary["errors"].append(f"{tool}: {exc}")

    for warning in summary["warnings"]:
        logger.warning("%s", warning)
    for error in summary["errors"]:
        logger.error("%s", error)


def run_module_b_upstream_qc(
    config: Dict[str, Any],
    logs_dir: str = "logs",
    *,
    thresholds: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Orchestrates FastQC, MultiQC, and Cell Ranger count when enabled and installed."""
    logger = setup_logger("module_b_upstream", logs_dir=logs_dir)
    up_cfg = config.get("upstream", {})
    qc_dir = Path(config.get("paths", {}).get("results_qc_dir", "results/qc"))
    qc_dir.mkdir(parents=True, exist_ok=True)

    summary: Dict[str, Any] = {
        "fastqc_status": "SKIPPED",
        "multiqc_status": "SKIPPED",
        "cellranger_status": "SKIPPED",
        "executed_commands": [],
        "tool_versions": {},
        "outputs": {"fastqc": [], "multiqc": [], "cellranger": []},
        "warnings": [],
        "errors": [],
        "notes": [],
    }

    g1 = (thresholds or {}).get("gateway_1_upstream", {})
    _run_fastq_qc(up_cfg, qc_dir, g1.get("min_fastq_file_size_bytes", 100), summary, logger)

    if up_cfg.get("enable_cellranger", False):
        if summary["errors"]:
            summary["cellranger_status"] = "BLOCKED"
            summary["errors"].append("Cell Ranger was blocked by an enabled upstream QC tool.")
        else:
            run_cellranger_count(config, g1.get("min_fastq_file_size_bytes", 100), summary, logger)
    else:
        summary["notes"].append(
            "Cell Ranger skipped (enable_cellranger=false). Using downstream count matrix."
        )

    statuses = (summary["fastqc_status"], summary["multiqc_status"], summary["cellranger_status"])
    audit_status = "COMPLETED" if all(item in {"SKIPPED", "COMPLETED"} for item in statuses) else "FAILED"
    record_audit_event("module_b_upstream", audit_status, summary, logs_dir=logs_dir)
    return summary


# ==============================================================================
# MODULE C: SCANPY / REFERENCE SCIPY DOWNSTREAM ANALYSIS
# ==============================================================================
def run_module_c_scanpy_analysis(
    config: Dict[str, Any],
    thresholds: Dict[str, Any],
    logs_dir: str = "logs",
    *,
    upstream_summary: Optional[Dict[str, Any]] = None,
) -> Tuple[Dict[str, Any], pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Executes the 14-step single-cell QC, normalization, HVG, PCA, neighborhood,
    2D embedding, clustering, and marker gene discovery workflow.

    Loads either a verified Cell Ranger matrix or a configured precomputed matrix,
    then runs the configured Scanpy or SciPy reference backend.
    """
    logger = setup_logger("module_c_scanpy", logs_dir=logs_dir)
    paths = config.get("paths", {})
    sc_cfg = config.get("scanpy_analysis", {})
    g2_thresh = thresholds.get("gateway_2_scanpy_qc", {})
    seed = int(config.get("project", {}).get("random_seed", 42))
    np.random.seed(seed)

    plots_dir = Path(paths.get("results_plots_dir", "results/plots"))
    tables_dir = Path(paths.get("results_tables_dir", "results/tables"))
    proc_dir = Path(paths.get("data_processed_dir", "data/processed"))
    for d in (plots_dir, tables_dir, proc_dir):
        d.mkdir(parents=True, exist_ok=True)

    backend = config.get("project", {}).get("execution_backend", "auto")
    if backend not in {"auto", "native_scanpy", "reference_scipy"}:
        raise ValueError(f"Unsupported project.execution_backend: {backend!r}")
    scanpy = None
    if backend != "reference_scipy":
        try:
            import scanpy
        except ModuleNotFoundError as exc:
            if backend == "native_scanpy" or exc.name != "scanpy":
                raise
            logger.warning("Scanpy is unavailable. Using the reference_scipy backend.")
    scanpy_version = version("scanpy") if scanpy is not None else None
    execution_backend = "native_scanpy" if scanpy is not None else "reference_scipy"
    logger.info("Module C backend: %s%s", execution_backend,
                f" ({scanpy_version})" if scanpy_version else "")

    # Step 1 & 2: Read valid expression matrix and metadata
    if config.get("upstream", {}).get("enable_cellranger", False):
        counts, features, meta_df = read_cellranger_input(config, upstream_summary)
        if scanpy is None:
            counts_df = pd.DataFrame(counts.toarray(), index=meta_df.index, columns=features.index)
        features.to_csv(proc_dir / "cellranger_gene_features.csv")
        input_source = "cellranger"
        input_path = upstream_summary["cellranger_matrix_dir"]
    else:
        counts_df = pd.read_csv(paths["counts_matrix_path"], index_col=0, dtype={0:str})
        meta_df = pd.read_csv(paths["metadata_path"], dtype={"cell_id":str,"sample_id":str,"condition":str,"donor_id":str}).set_index("cell_id")
        if set(counts_df.columns) == set(meta_df.index) and set(counts_df.index) != set(meta_df.index):
            counts_df = counts_df.T
        counts_df = counts_df.loc[meta_df.index]
        counts = counts_df.to_numpy()
        features = pd.DataFrame({"gene_symbol": counts_df.columns.astype(str)},
                                index=counts_df.columns.astype(str))
        input_path = paths["counts_matrix_path"]
        demo_file = Path("data/processed/demo_synthetic_counts.csv").resolve()
        input_source = "synthetic_demo" if Path(input_path).resolve() == demo_file or config.get("project", {}).get("input_mode") == "Demo" else "precomputed_matrix"
    logger.info("Module C selected %s input: %s", input_source, input_path)

    initial_cells, initial_genes = counts.shape
    logger.info(f"Loaded raw matrix: {initial_cells} cells x {initial_genes} genes.")

    # Step 3 & 4: Calculate Per-Cell and Per-Gene Quality Control (QC) Metrics
    if scanpy is not None:
        adata = scanpy_qc(scanpy, counts, meta_df, features, sc_cfg)
        if input_source == "cellranger":
            adata.uns["input_matrix_path"] = input_path
        meta_df = adata.obs
    else:
        mt_prefix = sc_cfg.get("mitochondrial_prefix", "MT-")
        ribo_prefixes = tuple(sc_cfg.get("ribo_prefixes", ["RPS", "RPL"]))

        mt_cols = [c for c in counts_df.columns if str(c).startswith(mt_prefix)]
        ribo_cols = [c for c in counts_df.columns if str(c).startswith(ribo_prefixes)]

        total_counts = counts_df.sum(axis=1)
        n_genes_by_counts = (counts_df > 0).sum(axis=1)
        mt_counts = counts_df[mt_cols].sum(axis=1) if mt_cols else pd.Series(0.0, index=counts_df.index)
        ribo_counts = counts_df[ribo_cols].sum(axis=1) if ribo_cols else pd.Series(0.0, index=counts_df.index)

        pct_counts_mt = np.where(total_counts > 0, 100.0 * mt_counts / total_counts, 0.0)
        pct_counts_ribo = np.where(total_counts > 0, 100.0 * ribo_counts / total_counts, 0.0)

        meta_df = meta_df.copy()
        meta_df["total_counts"] = total_counts.values
        meta_df["n_genes_by_counts"] = n_genes_by_counts.values
        meta_df["pct_counts_mt"] = pct_counts_mt
        meta_df["pct_counts_ribo"] = pct_counts_ribo

    # Save pre-filter QC violin and scatter plots
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), dpi=150)
    sns.violinplot(y=meta_df["n_genes_by_counts"], ax=axes[0], color="#4C72B0", inner="quart", cut=0)
    axes[0].axhline(g2_thresh.get("min_genes_per_cell", 5), color="#C44E52", linestyle="--", label="Min Cutoff")
    axes[0].set_title("Detected Genes per Cell", fontweight="bold")
    axes[0].set_ylabel("Number of Genes")

    sns.violinplot(y=meta_df["total_counts"], ax=axes[1], color="#55A868", inner="quart", cut=0)
    axes[1].axhline(g2_thresh.get("min_counts_per_cell", 20), color="#C44E52", linestyle="--")
    axes[1].set_title("Total UMI Counts per Cell", fontweight="bold")
    axes[1].set_ylabel("Total UMI Counts")

    sns.violinplot(y=meta_df["pct_counts_mt"], ax=axes[2], color="#DD8452", inner="quart", cut=0)
    axes[2].axhline(g2_thresh.get("max_pct_counts_mt", 20.0), color="#C44E52", linestyle="--", label="Max MT%")
    axes[2].set_title("Mitochondrial UMI Fraction (%)", fontweight="bold")
    axes[2].set_ylabel("% Mitochondrial Counts")
    plt.tight_layout()
    qc_violin_path = plots_dir / "01_qc_metrics_violin.png"
    plt.savefig(qc_violin_path, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 4.8), dpi=150)
    sc_plot = ax.scatter(
        meta_df["total_counts"],
        meta_df["n_genes_by_counts"],
        c=meta_df["pct_counts_mt"],
        cmap="viridis",
        alpha=0.8,
        edgecolors="none",
        s=35,
    )
    plt.colorbar(sc_plot, ax=ax, label="% Mitochondrial Counts")
    ax.axhline(g2_thresh.get("min_genes_per_cell", 5), color="#C44E52", linestyle="--", lw=1.2)
    ax.axvline(g2_thresh.get("min_counts_per_cell", 20), color="#C44E52", linestyle="--", lw=1.2)
    ax.set_xlabel("Total UMI Counts per Cell")
    ax.set_ylabel("Detected Genes per Cell")
    ax.set_title("Cell Quality Control: Counts vs. Genes Colored by MT%", fontweight="bold")
    plt.tight_layout()
    qc_scatter_path = plots_dir / "02_qc_counts_vs_genes_scatter.png"
    plt.savefig(qc_scatter_path, bbox_inches="tight")
    plt.close(fig)

    # Step 5: Filter Low-Quality Cells and Lowly Expressed Genes
    min_genes = g2_thresh.get("min_genes_per_cell", 5)
    max_genes = g2_thresh.get("max_genes_per_cell", 8000)
    min_counts = g2_thresh.get("min_counts_per_cell", 20)
    max_mt = g2_thresh.get("max_pct_counts_mt", 20.0)
    min_cells_gene = g2_thresh.get("min_cells_per_gene", 3)

    cell_mask = (
        (meta_df["n_genes_by_counts"] >= min_genes)
        & (meta_df["n_genes_by_counts"] <= max_genes)
        & (meta_df["total_counts"] >= min_counts)
        & (meta_df["pct_counts_mt"] <= max_mt)
    )
    if scanpy is not None:
        adata = scanpy_process(scanpy, adata, cell_mask, min_cells_gene, sc_cfg, seed)
        retained_cells, retained_genes = adata.shape
        filtered_meta = adata.obs
        log1p_df = adata.to_df()
        hvg_table = pd.DataFrame({
            "gene": adata.var_names,
            "mean_log1p": log1p_df.mean(axis=0).to_numpy(),
            "variance": log1p_df.var(axis=0, ddof=1).to_numpy(),
            "normalized_dispersion": adata.var["dispersions_norm"].to_numpy(),
            "highly_variable": adata.var["highly_variable"].to_numpy(),
        }).sort_values("normalized_dispersion", ascending=False)
        n_top_genes = int(adata.var["highly_variable"].sum())
        n_pcs = adata.obsm["X_pca"].shape[1]
        explained_var_ratio = adata.uns["pca"]["variance_ratio"]
    else:
        filtered_counts = counts_df.loc[cell_mask].copy()
        filtered_meta = meta_df.loc[cell_mask].copy()

        gene_cells_detected = (filtered_counts > 0).sum(axis=0)
        gene_mask = gene_cells_detected >= min_cells_gene
        filtered_counts = filtered_counts.loc[:, gene_mask].copy()

        retained_cells, retained_genes = filtered_counts.shape
        logger.info(
            f"After QC filtering: retained {retained_cells}/{initial_cells} cells and "
            f"{retained_genes}/{initial_genes} genes."
        )

        # Step 6: Library-Size Normalization (CP10k) and Log1p Transformation
        target_sum = float(sc_cfg.get("target_sum", 10000.0))
        cell_sums = filtered_counts.sum(axis=1).replace(0, 1.0)
        norm_counts = filtered_counts.div(cell_sums, axis=0) * target_sum
        log1p_df = np.log1p(norm_counts)

        # Step 7: Highly Variable Gene (HVG) Selection (Dispersion / Mean-Variance Ranking)
        gene_means = log1p_df.mean(axis=0)
        gene_vars = log1p_df.var(axis=0, ddof=1).fillna(0.0)
        dispersion = np.where(gene_means > 1e-8, gene_vars / (gene_means + 1e-6), 0.0)
        hvg_table = pd.DataFrame({
            "gene": log1p_df.columns,
            "mean_log1p": gene_means.values,
            "variance": gene_vars.values,
            "normalized_dispersion": dispersion,
        }).sort_values("normalized_dispersion", ascending=False)

        n_top_genes = min(int(sc_cfg.get("n_top_genes", 50)), retained_genes)
        top_hvgs = set(hvg_table.head(n_top_genes)["gene"].tolist())
        hvg_table["highly_variable"] = hvg_table["gene"].isin(top_hvgs)
    hvg_table.to_csv(tables_dir / "highly_variable_genes.csv", index=False)

    fig, ax = plt.subplots(figsize=(6.5, 4.5), dpi=150)
    non_hvg = hvg_table[~hvg_table["highly_variable"]]
    yes_hvg = hvg_table[hvg_table["highly_variable"]]
    ax.scatter(non_hvg["mean_log1p"], non_hvg["normalized_dispersion"], c="#999999", s=22, alpha=0.6, label="Other Genes")
    ax.scatter(yes_hvg["mean_log1p"], yes_hvg["normalized_dispersion"], c="#1B4F72", s=32, alpha=0.9, label=f"Top {n_top_genes} HVGs")
    ax.set_xlabel("Mean Log-Normalized Expression")
    ax.set_ylabel("Normalized Dispersion (Variance / Mean)")
    ax.set_title("Highly Variable Gene (HVG) Selection", fontweight="bold")
    ax.legend()
    plt.tight_layout()
    hvg_plot_path = plots_dir / "03_highly_variable_genes.png"
    plt.savefig(hvg_plot_path, bbox_inches="tight")
    plt.close(fig)

    if scanpy is None:
        # Step 8: Z-Score Scaling of Highly Variable Genes
        hvg_cols = [c for c in log1p_df.columns if c in top_hvgs]
        scaled_hvg = log1p_df[hvg_cols].copy()
        col_means = scaled_hvg.mean(axis=0)
        col_stds = scaled_hvg.std(axis=0, ddof=1).replace(0.0, 1.0)
        scaled_hvg = (scaled_hvg - col_means) / col_stds
        max_val = float(sc_cfg.get("scale_max_value", 10.0))
        scaled_hvg = scaled_hvg.clip(-max_val, max_val)

        # Step 9: Principal Component Analysis (PCA via SVD)
        X_scaled = scaled_hvg.to_numpy(dtype=float)
        n_pcs = min(int(sc_cfg.get("n_pcs", 10)), X_scaled.shape[0] - 1, X_scaled.shape[1])
        U, S, Vt = np.linalg.svd(X_scaled, full_matrices=False)
        pca_coords = U[:, :n_pcs] * S[:n_pcs]
        explained_var = (S ** 2) / max(1, (X_scaled.shape[0] - 1))
        explained_var_ratio = explained_var[:n_pcs] / max(1e-12, explained_var.sum())

        # Step 10 & 11: Nearest-Neighbor Graph & 2D Nonlinear Spectral/UMAP Embedding
        dist_matrix = squareform(pdist(pca_coords, metric="euclidean"))
        k_nn = min(int(sc_cfg.get("n_neighbors", 10)), max(2, retained_cells - 1))
        sigma = np.median(np.sort(dist_matrix, axis=1)[:, 1:k_nn + 1])
        sigma = max(float(sigma), 1e-4)
        affinity = np.exp(-(dist_matrix ** 2) / (2.0 * (sigma ** 2)))
        np.fill_diagonal(affinity, 0.0)
        deg = affinity.sum(axis=1)
        deg_inv_sqrt = np.diag(1.0 / np.sqrt(np.maximum(deg, 1e-8)))
        norm_laplacian = np.eye(retained_cells) - deg_inv_sqrt @ affinity @ deg_inv_sqrt
        eigvals, eigvecs = np.linalg.eigh(norm_laplacian)
        # Combine top principal components and Laplacian eigenmaps for smooth 2D manifold coordinates
        embed_x = 0.75 * pca_coords[:, 0] + 0.25 * (eigvecs[:, 1] * np.std(pca_coords[:, 0]))
        embed_y = 0.75 * pca_coords[:, 1] + 0.25 * (eigvecs[:, 2] * np.std(pca_coords[:, 1]))

        filtered_meta["PC1"] = pca_coords[:, 0]
        filtered_meta["PC2"] = pca_coords[:, 1]
        filtered_meta["UMAP1"] = embed_x
        filtered_meta["UMAP2"] = embed_y

        # Step 12: Unsupervised Cell Clustering (Ward Hierarchical / Leiden-equivalent)
        n_clusters = int(sc_cfg.get("n_Clusters_fallback", 4))
        Z = linkage(pca_coords, method="ward")
        raw_clusters = fcluster(Z, t=n_clusters, criterion="maxclust")
        filtered_meta["cluster"] = [f"Cluster_{c}" for c in raw_clusters]

    # Plot PCA & 2D Embedding Colored by Cluster and Condition
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=150)
    palette = sns.color_palette("tab10", n_colors=max(4, filtered_meta["cluster"].nunique()))
    sns.scatterplot(
        data=filtered_meta, x="UMAP1", y="UMAP2", hue="cluster",
        palette=palette, s=45, alpha=0.9, ax=axes[0]
    )
    axes[0].set_title("2D Manifold Embedding Colored by Unsupervised Cluster", fontweight="bold")
    axes[0].legend(title="Cluster", loc="best", frameon=True)

    cond_Field = "cell_type_truth" if "cell_type_truth" in filtered_meta.columns else "condition"
    sns.scatterplot(
        data=filtered_meta, x="UMAP1", y="UMAP2", hue=cond_Field,
        palette="Set2", s=45, alpha=0.9, ax=axes[1]
    )
    axes[1].set_title(f"2D Manifold Embedding Colored by {cond_Field}", fontweight="bold")
    axes[1].legend(title=cond_Field, loc="best", frameon=True)
    plt.tight_layout()
    umap_plot_path = plots_dir / "04_umap_clusters_and_annotations.png"
    plt.savefig(umap_plot_path, bbox_inches="tight")
    plt.close(fig)

    # Step 13: Cluster Marker-Gene Discovery (One-vs-Rest Mann-Whitney U / Wilcoxon)
    marker_rows = []
    clusters = sorted(filtered_meta["cluster"].unique())
    top_n_markers = int(sc_cfg.get("top_n_markers_per_cluster", 10))

    if scanpy is not None:
        markers_df = scanpy_markers(scanpy, adata, top_n_markers)
    else:
        for cl in clusters:
            in_mask = (filtered_meta["cluster"] == cl).values
            out_mask = ~in_mask
            if in_mask.sum() < 2 or out_mask.sum() < 2:
                continue
            in_expr = log1p_df.loc[in_mask]
            out_expr = log1p_df.loc[out_mask]

            pvals = []
            lfc_list = []
            scores = []
            for g in log1p_df.columns:
                x = in_expr[g].values
                y = out_expr[g].values
                mean_in = float(np.mean(np.expm1(x)))
                mean_out = float(np.mean(np.expm1(y)))
                lfc = float(np.log2((mean_in + 0.1) / (mean_out + 0.1)))
                try:
                    stat, pv = stats.mannwhitneyu(x, y, alternative="two-sided")
                except ValueError:
                    pv = 1.0
                pvals.append(pv)
                lfc_list.append(lfc)
                scores.append(lfc * (-np.log10(max(pv, 1e-15))))

            padj = benjamini_hochberg_fdr(np.array(pvals))
            cl_df = pd.DataFrame({
                "cluster": cl,
                "gene": log1p_df.columns,
                "log2fc_vs_rest": lfc_list,
                "pval": pvals,
                "padj": padj,
                "marker_score": scores,
            }).sort_values("marker_score", ascending=False)
            marker_rows.append(cl_df.head(top_n_markers))

        markers_df = pd.concat(marker_rows, ignore_index=True) if marker_rows else pd.DataFrame()
    markers_df.to_csv(tables_dir / "cluster_marker_genes.csv", index=False)

    # Marker Gene Heatmap (Top 3 markers per cluster)
    if not markers_df.empty:
        top3_genes = []
        for cl in clusters:
            sub = markers_df[markers_df["cluster"] == cl].head(3)["gene"].tolist()
            for g in sub:
                if g not in top3_genes:
                    top3_genes.append(g)
        cluster_means = log1p_df[top3_genes].groupby(filtered_meta["cluster"]).mean()
        fig, ax = plt.subplots(figsize=(9.5, 4.2), dpi=150)
        sns.heatmap(
            cluster_means, cmap="YlGnBu", annot=True, fmt=".2f",
            cbar_kws={"label": "Mean Log1p Expression"}, ax=ax
        )
        ax.set_title("Top Cluster Marker Genes (Mean Log1p Expression)", fontweight="bold")
        ax.set_xlabel("Marker Genes")
        ax.set_ylabel("Cluster")
        plt.tight_layout()
        plt.savefig(plots_dir / "05_cluster_markers_heatmap.png", bbox_inches="tight")
        plt.close(fig)

    # Step 14: Save Intermediate Processed Tables
    log1p_df.to_csv(proc_dir / "normalized_log1p_matrix.csv")
    filtered_meta.to_csv(proc_dir / "processed_cell_metadata.csv")
    if scanpy is not None:
        adata.uns["input_source"] = input_source
        adata.uns["input_matrix_path"] = input_path
        adata.uns["scanpy_version"] = scanpy_version
        adata.write_h5ad(proc_dir / "scanpy_processed.h5ad")

    save_filtered_raw_counts(proc_dir / "filtered_raw_counts.npz",
                             adata.layers["counts"] if scanpy is not None else filtered_counts.to_numpy(),
                             log1p_df.index, log1p_df.columns)

    qc_summary = {
        "input_source": input_source,
        "input_matrix_path": input_path,
        "execution_backend": execution_backend,
        "scanpy_version": scanpy_version,
        "initial_cells": int(initial_cells),
        "initial_genes": int(initial_genes),
        "retained_cells": int(retained_cells),
        "retained_genes": int(retained_genes),
        "matrix_is_finite": bool(np.isfinite(log1p_df.to_numpy()).all()),
        "n_hvgs_selected": int(n_top_genes),
        "n_pcs_computed": int(n_pcs),
        "pca_variance_explained_top2": round(float(explained_var_ratio[:2].sum() * 100.0), 2),
        "n_clusters_found": int(len(clusters)),
        "has_pca": True,
        "has_embedding": True,
        "has_clusters": True,
    }
    record_audit_event("module_c_scanpy", "COMPLETED", qc_summary, logs_dir=logs_dir)
    return qc_summary, log1p_df, filtered_meta, markers_df


# ==============================================================================
# MODULE D: DIFFERENTIAL GENE EXPRESSION (PSEUDOBULK + CELL-LEVEL SAFEGUARDS)
# ==============================================================================
def save_filtered_raw_counts(path, counts, cells, genes):
    """Store the post-QC raw matrix as CSR arrays with explicit identifiers."""
    raw = sparse.csr_matrix(counts)
    raw.sum_duplicates()
    raw.eliminate_zeros()
    np.savez_compressed(path, data=raw.data, indices=raw.indices,
                        indptr=raw.indptr, shape=np.asarray(raw.shape),
                        cells=np.asarray(cells, dtype=str), genes=np.asarray(genes, dtype=str))


def aggregate_pseudobulk_counts(raw, meta, group_col, rep_col, ref_grp, trt_grp):
    """Sum integer UMI counts by independent sample; no cell-level inference."""
    raw = sparse.csr_matrix(raw)
    if raw.shape[0] != len(meta) or not meta.index.is_unique:
        raise ValueError("Raw count rows must match unique metadata cell IDs.")
    if not np.isfinite(raw.data).all() or (raw.data < 0).any() or not np.equal(raw.data, np.floor(raw.data)).all():
        raise ValueError("Pseudobulk requires finite nonnegative integer raw UMI counts.")
    if raw.data.size and raw.data.max() >= 2**63:
        raise ValueError("Raw counts exceed int64 range.")
    if group_col == rep_col or ref_grp == trt_grp:
        raise ValueError("Condition and replicate columns and contrast groups must be distinct.")
    if not {rep_col, group_col}.issubset(meta.columns):
        raise ValueError("Missing replicate or condition metadata.")
    labels = meta[[rep_col, group_col]].copy()
    if labels.isna().any().any() or labels.astype(str).apply(lambda col: col.str.strip().eq("")).any().any():
        raise ValueError("Missing sample or condition labels.")
    labels = labels.astype(str)
    if (labels.groupby(rep_col)[group_col].nunique() != 1).any():
        raise ValueError("Each sample must belong to exactly one condition; paired designs require a separate model.")
    selected = labels[group_col].isin([ref_grp, trt_grp]).to_numpy()
    labels = labels.loc[selected]
    raw = raw[selected].astype(np.int64)
    sample_ids, codes = np.unique(labels[rep_col].to_numpy(), return_inverse=True)
    design = sparse.csr_matrix((np.ones(len(codes), dtype=np.int64),
                                (codes, np.arange(len(codes)))),
                               shape=(len(sample_ids), len(codes)))
    sums = (design @ raw).toarray()
    sample_meta = labels.groupby(rep_col)[group_col].first().reindex(sample_ids).to_frame()
    sample_meta["n_cells"] = np.bincount(codes, minlength=len(sample_ids))
    sample_meta["total_umi"] = sums.sum(axis=1)
    if any((sample_meta[group_col] == group).sum() < 2 for group in (ref_grp, trt_grp)):
        raise ValueError("Pseudobulk comparison requires at least two independent samples per condition.")
    if (sample_meta["total_umi"] <= 0).any():
        raise ValueError("Pseudobulk sample has zero retained UMIs.")
    return sums, sample_meta


def load_filtered_raw_counts(path, log1p_df, target_sum):
    """Require the raw artifact from Module C; reject mismatched or stale expression."""
    if not path.is_file():
        raise FileNotFoundError(f"{path} missing. Rerun Module C before Module D.")
    with np.load(path, allow_pickle=False) as saved:
        cells = saved["cells"]
        genes = saved["genes"]
        if not np.array_equal(cells, log1p_df.index.astype(str)) or not np.array_equal(genes, log1p_df.columns.astype(str)):
            raise ValueError("Raw count identifiers do not match normalized expression; rerun Module C.")
        raw = sparse.csr_matrix((saved["data"], saved["indices"], saved["indptr"]),
                                shape=tuple(saved["shape"]))
    if raw.shape != log1p_df.shape:
        raise ValueError("Raw count dimensions do not match normalized expression.")
    if not np.isfinite(raw.data).all() or (raw.data < 0).any():
        raise ValueError("Raw count matrix has invalid values.")
    # Check in small row blocks to avoid another full dense copy.
    for start in range(0, raw.shape[0], 128):
        stop = min(start + 128, raw.shape[0])
        block = raw[start:stop].toarray().astype(float)
        totals = block.sum(axis=1)
        expected = np.log1p(block * (target_sum / np.where(totals > 0, totals, 1))[:, None])
        if not np.allclose(expected, log1p_df.iloc[start:stop].to_numpy(), rtol=1e-6, atol=1e-7):
            raise ValueError("Raw counts and normalized values do not agree; rerun Module C.")
    return raw


def donor_sample_map(meta, de_cfg):
    """Validate explicit donor identity for each sample in the selected contrast."""
    group = de_cfg.get("group_column", "condition")
    rep = de_cfg.get("replicate_column", "sample_id")
    donor = de_cfg.get("donor_column", "donor_id")
    ref = de_cfg.get("reference_group", "Control")
    trt = de_cfg.get("treatment_group", "Stimulated")
    if donor in {group, rep} or donor not in meta:
        raise ValueError("Paired DE requires a distinct explicit donor metadata column.")
    labels = meta.loc[meta[group].astype(str).isin([ref, trt]), [rep, group, donor]].copy()
    if labels.isna().any().any() or labels.astype(str).apply(lambda s: s.str.strip().eq("")).any().any():
        raise ValueError("Missing sample, condition or donor labels in paired DE.")
    labels = labels.astype(str).drop_duplicates()
    if labels[rep].duplicated().any():
        raise ValueError("Each sample must map to exactly one donor and condition.")
    if labels.duplicated([donor, group]).any():
        raise ValueError("Multiple samples per donor-condition are not supported; resolve technical replicates first.")
    return labels.set_index(rep)


def paired_samples(sample_meta, mapping, de_cfg, min_pairs, allow_incomplete=False):
    group = de_cfg.get("group_column", "condition")
    donor = de_cfg.get("donor_column", "donor_id")
    ref = de_cfg.get("reference_group", "Control")
    trt = de_cfg.get("treatment_group", "Stimulated")
    if not isinstance(min_pairs, int) or isinstance(min_pairs, bool) or min_pairs < 2:
        raise ValueError("Minimum donor pairs must be an integer >= 2.")
    sm = sample_meta.join(mapping[[donor]], how="left")
    if sm[donor].isna().any():
        raise ValueError("Missing donor mapping for retained samples.")
    ref_map = sm.loc[sm[group].eq(ref)].reset_index().set_index(donor)
    trt_map = sm.loc[sm[group].eq(trt)].reset_index().set_index(donor)
    donors = sorted(set(ref_map.index) & set(trt_map.index))
    if not allow_incomplete and (len(donors) != len(ref_map) or len(donors) != len(trt_map)):
        raise ValueError("Paired DE requires one reference and one treatment sample per donor; incomplete pairs found.")
    rep = sample_meta.index.name
    return ref_map.loc[donors, rep].tolist(), trt_map.loc[donors, rep].tolist(), sm, len(donors)


def exploratory_test(x, y, paired=False):
    """Signed treatment-minus-reference t statistic and existing conservative p-value."""
    x, y = np.log2(np.asarray(x, dtype=float)+1), np.log2(np.asarray(y, dtype=float)+1)
    if paired:
        if len(x) != len(y) or len(x) < 2:
            raise ValueError("Paired test requires aligned donor pairs.")
        if np.ptp(x-y) == 0:
            return np.nan, 1.0
        result = stats.ttest_rel(x, y)
    else:
        if np.ptp(x)==0 and np.ptp(y)==0:
            return np.nan, 1.0
        result = stats.ttest_ind(x, y, equal_var=False)
    if not np.isfinite(result.statistic) or not np.isfinite(result.pvalue):
        return np.nan, 1.0
    return float(result.statistic), float(result.pvalue)


def exploratory_pvalue(x, y, paired=False):
    return exploratory_test(x, y, paired)[1]


def de_design(de_cfg):
    design = de_cfg.get("experimental_design", "independent")
    if design not in {"independent", "paired"}:
        raise ValueError("experimental_design must be independent or paired.")
    return design


def run_population_de(raw, meta, genes, de_cfg):
    """Exploratory sample-level comparison within each labelled population."""
    group = de_cfg.get("group_column", "condition")
    rep = de_cfg.get("replicate_column", "sample_id")
    ref = de_cfg.get("reference_group", "Control")
    trt = de_cfg.get("treatment_group", "Stimulated")
    pop_col = de_cfg.get("population_column", "cluster")
    min_cells = de_cfg.get("min_cells_per_sample_population", 10)
    min_reps = de_cfg.get("min_samples_per_condition_population", 3)
    if not isinstance(min_cells, int) or isinstance(min_cells, bool) or min_cells < 1:
        raise ValueError("Population minimum cells must be a positive integer.")
    if not isinstance(min_reps, int) or isinstance(min_reps, bool) or min_reps < 2:
        raise ValueError("Population minimum samples must be an integer >= 2.")
    if pop_col in {group, rep} or pop_col not in meta.columns:
        raise ValueError("Population column must be present and distinct from sample and condition.")
    raw = sparse.csr_matrix(raw)
    if raw.shape != (len(meta), len(genes)) or not pd.Index(genes).is_unique:
        raise ValueError("Population count dimensions or gene identifiers are invalid.")
    # Validate sample identity and integer counts across the entire contrast first.
    aggregate_pseudobulk_counts(raw, meta, group, rep, ref, trt)
    paired = de_design(de_cfg) == "paired"
    mapping = donor_sample_map(meta, de_cfg) if paired else None
    contrast = meta[group].astype(str).isin([ref, trt])
    pop = meta[pop_col]
    if pop[contrast].isna().any() or pop[contrast].astype(str).str.strip().eq("").any():
        raise ValueError("Population labels are missing in the selected contrast.")
    pop = pop.astype(str)
    rows, statuses = [], []
    for label in sorted(pop[contrast].unique()):
        mask = (contrast & pop.eq(label)).to_numpy()
        sub = meta.loc[mask].copy()
        sample_sizes = sub[rep].astype(str).value_counts()
        keep = sub[rep].astype(str).map(sample_sizes).ge(min_cells).to_numpy()
        kept = sub.loc[keep]
        kept_raw = raw[mask][keep]
        # A retained sample also needs a positive library size.
        lib = pd.Series(np.asarray(kept_raw.sum(axis=1)).ravel(), index=kept.index)
        sample_lib = lib.groupby(kept[rep].astype(str)).sum()
        positive = kept[rep].astype(str).map(sample_lib).gt(0).to_numpy()
        kept = kept.loc[positive]
        kept_raw = kept_raw[positive]
        n_pairs = 0
        if paired:
            eligible = mapping.loc[mapping.index.isin(kept[rep].astype(str))]
            donor = de_cfg.get("donor_column", "donor_id")
            complete = set(eligible.loc[eligible[group].eq(ref), donor]) & set(eligible.loc[eligible[group].eq(trt), donor])
            valid_samples = eligible.index[eligible[donor].isin(complete)]
            paired_mask = kept[rep].astype(str).isin(valid_samples).to_numpy()
            kept = kept.loc[paired_mask]
            kept_raw = kept_raw[paired_mask]
            n_pairs = len(complete)
        n_ref = kept.loc[kept[group].astype(str).eq(ref), rep].nunique()
        n_trt = kept.loc[kept[group].astype(str).eq(trt), rep].nunique()
        status = {"population": label, "population_column": pop_col,
                  "n_reference_samples": int(n_ref), "n_treatment_samples": int(n_trt),
                  "n_cells_used": len(kept), "n_cells_excluded": len(sub)-len(kept),
                  "status": "TESTED" if min(n_ref,n_trt) >= min_reps else "SKIPPED_INSUFFICIENT_SAMPLES"}
        if paired:
            status["n_donor_pairs"] = n_pairs
        statuses.append(status)
        if status["status"] != "TESTED":
            continue
        sums, sm = aggregate_pseudobulk_counts(kept_raw, kept, group, rep, ref, trt)
        cpm = sums / sm["total_umi"].to_numpy()[:, None] * 1e6
        if paired:
            rs, ts, _, _ = paired_samples(sm, mapping, de_cfg, min_reps)
            x, y = cpm[sm.index.get_indexer(ts)], cpm[sm.index.get_indexer(rs)]
        else:
            x = cpm[sm[group].eq(trt).to_numpy()]
            y = cpm[sm[group].eq(ref).to_numpy()]
        for j, gene in enumerate(genes):
            p = exploratory_pvalue(x[:, j], y[:, j], paired)
            rows.append({"population": label, "gene": gene, "mean_reference_cpm": float(y[:,j].mean()),
                         "mean_treatment_cpm": float(x[:,j].mean()),
                         "log2fc": float(np.log2((x[:,j].mean()+1)/(y[:,j].mean()+1))), "pval": p,
                         "de_method": "exploratory_population_log2cpm_paired_t" if paired else "exploratory_population_log2cpm_welch"})
    cols = ["population", "gene", "mean_reference_cpm", "mean_treatment_cpm", "log2fc", "pval", "de_method"]
    result = pd.DataFrame(rows, columns=cols)
    result["padj_global"] = benjamini_hochberg_fdr(result["pval"].to_numpy())
    result["padj_within_population"] = result.groupby("population")["pval"].transform(lambda s: benjamini_hochberg_fdr(s.to_numpy()))
    fdr = float(de_cfg.get("fdr_threshold", 0.05))
    lfc = float(de_cfg.get("log2fc_threshold", 0.5))
    result["regulation"] = np.select([(result.padj_global <= fdr) & (result.log2fc >= lfc),
                                      (result.padj_global <= fdr) & (result.log2fc <= -lfc)],
                                     [f"Up in {trt}", f"Down in {trt}"], default="Not Significant")
    return result.sort_values(["population", "padj_global", "gene"]), pd.DataFrame(statuses)


def run_module_d_differential_expression(
    log1p_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    config: Dict[str, Any],
    logs_dir: str = "logs",
) -> pd.DataFrame:
    """Performs Differential Gene Expression between experimental conditions.

    Sums raw counts per sample and performs exploratory Welch or paired t-tests on log2(CPM + 1).
    Cell-level rank tests are descriptive only; no batch or count-likelihood model is fitted.
    """
    logger = setup_logger("module_d_de", logs_dir=logs_dir)
    de_cfg = config.get("differential_expression", {})
    paths = config.get("paths", {})
    tables_dir = Path(paths.get("results_tables_dir", "results/tables"))
    plots_dir = Path(paths.get("results_plots_dir", "results/plots"))

    group_col = de_cfg.get("group_column", "condition")
    rep_col = de_cfg.get("replicate_column", "sample_id")
    ref_grp = de_cfg.get("reference_group", "Control")
    trt_grp = de_cfg.get("treatment_group", "Stimulated")

    if not log1p_df.index.is_unique or not log1p_df.columns.is_unique or not meta_df.index.equals(log1p_df.index):
        raise ValueError("Module D requires aligned, unique cell and gene identifiers.")
    raw = load_filtered_raw_counts(
        Path(paths.get("data_processed_dir", "data/processed")) / "filtered_raw_counts.npz",
        log1p_df, float(config.get("scanpy_analysis", {}).get("target_sum", 10000.0)))
    sums, sample_meta = aggregate_pseudobulk_counts(raw, meta_df, group_col, rep_col, ref_grp, trt_grp)
    paired = de_design(de_cfg) == "paired"
    n_pairs = 0
    if paired:
        mapping = donor_sample_map(meta_df, de_cfg)
        min_pairs = de_cfg.get("min_donor_pairs", 3)
        ref_samples, trt_samples, sample_meta, n_pairs = paired_samples(sample_meta, mapping, de_cfg, min_pairs)
        if n_pairs < min_pairs:
            raise ValueError(f"Paired DE requires at least {min_pairs} complete donor pairs.")
    method = "exploratory_pseudobulk_log2cpm_paired_t" if paired else "exploratory_pseudobulk_log2cpm_welch"
    pb_counts = pd.DataFrame(sums, index=sample_meta.index, columns=log1p_df.columns)
    pb_expr = pb_counts.div(sample_meta["total_umi"], axis=0) * 1_000_000.0
    sample_cond = sample_meta[group_col]
    tables_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)
    pb_counts.to_csv(tables_dir / "pseudobulk_raw_counts.csv")
    sample_meta.to_csv(tables_dir / "pseudobulk_sample_metadata.csv")
    pb_expr.to_csv(tables_dir / "pseudobulk_cpm.csv")

    if not paired:
        ref_samples = sample_cond[sample_cond == ref_grp].index.tolist()
        trt_samples = sample_cond[sample_cond == trt_grp].index.tolist()

    ref_cells_mask = (meta_df[group_col] == ref_grp).values
    trt_cells_mask = (meta_df[group_col] == trt_grp).values

    rows = []
    for gene in log1p_df.columns:
        pb_ref = pb_expr.loc[ref_samples, gene].values
        pb_trt = pb_expr.loc[trt_samples, gene].values

        mean_ref = float(np.mean(pb_ref))
        mean_trt = float(np.mean(pb_trt))
        log2fc = float(np.log2((mean_trt + 1.0) / (mean_ref + 1.0)))

        pb_stat, pb_pval = exploratory_test(pb_trt, pb_ref, paired)

        # Also record Wilcoxon rank-sum across cells for effect consistency check
        try:
            _, cell_pval = stats.mannwhitneyu(
                log1p_df.loc[trt_cells_mask, gene].values,
                log1p_df.loc[ref_cells_mask, gene].values,
                alternative="two-sided",
            )
        except ValueError:
            cell_pval = 1.0

        # Use only biological replicate-level p-values for inference
        inferential_pval = float(pb_pval)

        rows.append({
            "gene": gene,
            "mean_reference": round(mean_ref, 4),
            "mean_treatment": round(mean_trt, 4),
            "log2fc": round(log2fc, 4),
            "pseudobulk_pval": float(pb_pval),
            "pseudobulk_t_statistic": pb_stat,
            "wilcoxon_cell_pval": float(cell_pval),
            "pval": inferential_pval,
            "de_method": method,
        })

    de_df = pd.DataFrame(rows)
    de_df["padj"] = benjamini_hochberg_fdr(de_df["pval"].values)
    de_df["neg_log10_padj"] = -np.log10(np.clip(de_df["padj"].values, 1e-15, 1.0))

    fdr_cut = float(de_cfg.get("fdr_threshold", 0.05))
    lfc_cut = float(de_cfg.get("log2fc_threshold", 0.5))

    def classify_gene(r: pd.Series) -> str:
        if r["padj"] <= fdr_cut and r["log2fc"] >= lfc_cut:
            return f"Up in {trt_grp}"
        if r["padj"] <= fdr_cut and r["log2fc"] <= -lfc_cut:
            return f"Down in {trt_grp}"
        return "Not Significant"

    de_df["regulation"] = de_df.apply(classify_gene, axis=1)
    de_df = de_df.sort_values(["padj", "log2fc"], ascending=[True, False]).reset_index(drop=True)
    de_df.to_csv(tables_dir / "differential_expression_results.csv", index=False)

    # Volcano Plot
    fig, ax = plt.subplots(figsize=(7.2, 5.0), dpi=150)
    colors = {
        f"Up in {trt_grp}": "#C0392B",
        f"Down in {trt_grp}": "#2874A6",
        "Not Significant": "#95A5A6",
    }
    for label, grp in de_df.groupby("regulation"):
        ax.scatter(
            grp["log2fc"], grp["neg_log10_padj"],
            c=colors.get(label, "#95A5A6"), label=f"{label} ({len(grp)})",
            s=36, alpha=0.85
        )
    ax.axhline(-np.log10(fdr_cut), color="#555555", linestyle="--", lw=1.0)
    ax.axvline(lfc_cut, color="#555555", linestyle="--", lw=1.0)
    ax.axvline(-lfc_cut, color="#555555", linestyle="--", lw=1.0)

    # Annotate top 8 DE genes
    for _, r in de_df.head(8).iterrows():
        ax.annotate(
            str(r["gene"]),
            (float(r["log2fc"]), float(r["neg_log10_padj"])),
            xytext=(4, 4), textcoords="offset points", fontsize=8, fontweight="bold"
        )

    ax.set_xlabel(f"Log2 Fold Change ({trt_grp} vs. {ref_grp})")
    ax.set_ylabel("-Log10 Adjusted P-Value (Benjamini-Hochberg FDR)")
    ax.set_title(f"Differential Gene Expression Volcano Plot ({trt_grp} vs. {ref_grp})", fontweight="bold")
    ax.legend(frameon=True, loc="upper left")
    plt.tight_layout()
    plt.savefig(plots_dir / "06_differential_expression_volcano.png", bbox_inches="tight")
    plt.close(fig)

    # Separate optional population results: never replace the overall DE input to Module F.
    if de_cfg.get("enable_population_de", False):
        population_results, population_status = run_population_de(raw, meta_df, log1p_df.columns, de_cfg)
        population_results.to_csv(tables_dir / "population_de_results.csv", index=False)
        population_status.to_csv(tables_dir / "population_de_status.csv", index=False)
        de_df.attrs["population_de"] = {"enabled": True, "statuses": population_status.to_dict(orient="records")}
    else:
        de_df.attrs["population_de"] = {"enabled": False, "statuses": []}
        # Clear stale optional outputs without deleting unrelated files.
        for output in ("population_de_results.csv", "population_de_status.csv"):
            (tables_dir / output).unlink(missing_ok=True)
    de_df.attrs["de_design"] = {"design": "paired" if paired else "independent", "method": method, "n_donor_pairs": n_pairs}
    logger.info(f"Completed DE analysis across {len(de_df)} genes.")
    record_audit_event("module_d_de", "COMPLETED", {"tested_genes": len(de_df), "method": method,
        "n_samples": len(sample_meta), "n_donor_pairs": n_pairs}, logs_dir=logs_dir)
    return de_df


# ==============================================================================
# MODULE E: GENE REGULATORY NETWORK ANALYSIS (pySCENIC / AUCell REGULON SCORING)
# ==============================================================================
def _pyscenic_command_prefix(grn_cfg):
    """Resolve the active Conda installation, not the main Python's pySCENIC."""
    conda = os.environ.get("CONDA_EXE") or shutil.which("conda")
    if not conda or not Path(conda).is_file():
        raise FileNotFoundError("Conda executable not found; initialize Miniconda first.")
    prefix = grn_cfg.get("conda_env_prefix")
    selector = ["--prefix", str(Path(prefix).expanduser().resolve())] if prefix else [
        "--name", str(grn_cfg.get("conda_env_name", "scrna_pyscenic"))]
    return [conda, "run", "--no-capture-output", *selector]


def _run_external_pyscenic(expr, config, work, logger):
    """Run the verified CLI chain in isolation; never substitute demo results."""
    cfg = config.get("grn_pyscenic", {})
    if config.get("project", {}).get("species", "Homo sapiens") != "Homo sapiens":
        raise ValueError("External Module E currently supports the configured human HGNC reference set only.")
    refs = {}
    for key in ("tf_list_path", "feather_db_path", "motif_annotations_path"):
        if not cfg.get(key):
            raise ValueError(f"Missing pySCENIC reference configuration: {key}")
        p = Path(cfg[key]).expanduser().resolve()
        if not p.is_file() or not p.stat().st_size:
            raise FileNotFoundError(f"Missing or empty pySCENIC reference: {p}")
        refs[key] = p
    workers = int(cfg.get("num_workers", 4))
    auc_threshold = float(cfg.get("auc_threshold", 0.05))
    rank_threshold = int(cfg.get("rank_threshold", 5000))
    nes_threshold = float(cfg.get("nes_threshold", 3.0))
    seed = int(config.get("project", {}).get("random_seed", 42))
    if workers < 1 or not 0 < auc_threshold <= 1 or rank_threshold < 1 or not np.isfinite(nes_threshold) or nes_threshold < 0:
        raise ValueError("Invalid pySCENIC worker or enrichment parameters.")
    if round(expr.shape[1] * auc_threshold) < 2:
        raise ValueError("Too few expression genes for the configured AUCell threshold.")
    prefix = _pyscenic_command_prefix(cfg)
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    commands = []
    def run(stage, args):
        command = prefix + args
        log_path = work / f"{stage}.log"
        logger.info("pySCENIC %s: %s", stage, shlex.join(command))
        with log_path.open("w", encoding="utf-8") as handle:
            proc = subprocess.run(command, cwd=work, env=env, stdout=handle,
                                  stderr=subprocess.STDOUT, check=False)
        # Limit console output, but preserve full per-stage log in run directory.
        with log_path.open("r", encoding="utf-8", errors="replace") as handle:
            from collections import deque
            tail = "".join(deque(handle, maxlen=15))
        logger.info("pySCENIC %s (exit=%s):\n%s", stage, proc.returncode, tail)
        commands.append({"stage": stage, "command": shlex.join(command), "exit_code": proc.returncode})
        if proc.returncode:
            raise RuntimeError(f"pySCENIC {stage} failed (exit {proc.returncode}); see {log_path}\n{tail}")
    exp = work / "expression.csv"
    expr.to_csv(exp, index_label="Cell")
    # Official TF list only; exclude constant predictors, check DB overlap in its own environment.
    official = set(refs["tf_list_path"].read_text().split())
    candidates = [g for g in expr.columns if g in official and expr[g].nunique() > 1]
    (work / "candidate_tfs.txt").write_text("\n".join(candidates) + "\n")
    (work / "expression_genes.json").write_text(json.dumps(list(expr.columns)))
    preflight = '''import json, sys
from pathlib import Path
from importlib.metadata import version
from ctxcore.rnkdb import FeatherRankingDatabase
p = Path.cwd()
db = FeatherRankingDatabase(fname=sys.argv[1], name="module_e")
genes = set(db.genes)
expr = set(json.loads((p / "expression_genes.json").read_text()))
tfs = [g for g in (p / "candidate_tfs.txt").read_text().split() if g in genes]
if not tfs or len(expr & genes) < 3:
    raise ValueError("No usable human TFs or insufficient gene-symbol overlap with the ranking database.")
if version("pyscenic") != "0.12.1":
    raise ValueError("This integration was designed for pySCENIC 0.12.1.")
if not 0 < float(sys.argv[2]) <= int(sys.argv[3]) / db.total_genes:
    raise ValueError("cisTarget AUC threshold exceeds rank_threshold / database genes.")
(p / "tfs.txt").write_text("\\n".join(tfs) + "\\n")
(p / "preflight.json").write_text(json.dumps(dict(version=version("pyscenic"), python=sys.version.split()[0], database_genes=db.total_genes, overlapping_genes=len(expr & genes), tfs=tfs)))
'''
    run("preflight", ["python", "-c", preflight, str(refs["feather_db_path"]), str(auc_threshold), str(rank_threshold)])
    info = json.loads((work / "preflight.json").read_text())
    adj = work / "adjacencies.csv"
    motifs = work / "cisTarget_enrichment.csv"
    auc = work / "aucell.csv"
    run("grn", ["pyscenic", "grn", "--method", "grnboost2", "--num_workers", str(workers),
                "--seed", str(seed), "--output", str(adj), str(exp), str(work / "tfs.txt")])
    edges = pd.read_csv(adj, dtype={"TF": str, "target": str})
    if not {"TF", "target", "importance"}.issubset(edges.columns) or edges.empty:
        raise ValueError("Invalid or empty GRNBoost2 output.")
    if (not set(edges.TF).issubset(info["tfs"]) or not set(edges.target).issubset(expr.columns)
            or (edges.TF == edges.target).any() or edges.duplicated(["TF", "target"]).any()
            or not np.isfinite(edges.importance).all() or (edges.importance < 0).any()):
        raise ValueError("Invalid GRNBoost2 TF-target associations.")
    run("ctx", ["pyscenic", "ctx", str(adj), str(refs["feather_db_path"]),
                "--annotations_fname", str(refs["motif_annotations_path"]), "--expression_mtx_fname", str(exp),
                "--mode", "custom_multiprocessing", "--num_workers", str(workers), "--rank_threshold", str(rank_threshold),
                "--auc_threshold", str(auc_threshold), "--nes_threshold", str(nes_threshold), "--output", str(motifs)])
    enrich = pd.read_csv(motifs, header=[0, 1], index_col=[0, 1])
    nes = enrich[("Enrichment", "NES")]
    if enrich.empty or not np.isfinite(nes).all() or (nes < nes_threshold).any():
        raise ValueError("No valid cisTarget motif enrichment records; external mode cannot complete.")
    extract = '''import json, sys
from pathlib import Path
from pyscenic.cli.utils import load_signatures
regulons = load_signatures(sys.argv[1])
rows = [dict(name=r.name, genes={str(g): float(w) for g,w in r.gene2weight.items()}) for r in regulons]
Path(sys.argv[2]).write_text(json.dumps(rows))
'''
    run("regulons", ["python", "-c", extract, str(motifs), str(work / "regulons.json")])
    regulon_rows = json.loads((work / "regulons.json").read_text())
    regulons = {r["name"]: r["genes"] for r in regulon_rows}
    if not regulons or len(regulons) != len(regulon_rows):
        raise ValueError("No unique cisTarget regulons could be extracted.")
    for name, genes in regulons.items():
        if not genes or not set(genes).issubset(expr.columns) or not np.isfinite(list(genes.values())).all() or min(genes.values()) < 0:
            raise ValueError(f"Invalid regulon membership: {name}")
    run("aucell", ["pyscenic", "aucell", "--num_workers", str(workers), "--seed", str(seed),
                   "--auc_threshold", str(auc_threshold), "--output", str(auc), str(exp), str(motifs)])
    scores = pd.read_csv(auc, dtype={"Cell": str}).set_index("Cell")
    if (not scores.index.equals(expr.index) or set(scores.columns) != set(regulons)
            or scores.shape != (len(expr), len(regulons)) or not np.isfinite(scores.to_numpy()).all()
            or (scores.to_numpy() < 0).any() or (scores.to_numpy() > 1.000001).any()):
        raise ValueError("AUCell output does not match expected cells/regulons or contains invalid scores.")
    return edges, scores, regulons, {"execution_mode": "external_pyscenic_cli", "external_steps": commands,
        "reference_files": {k: str(v) for k, v in refs.items()}, "references_validated": True,
        "pyscenic_version": info["version"], "external_python_version": info["python"],
        "database_genes": info["database_genes"], "database_gene_overlap": info["overlapping_genes"],
        "n_tfs_evaluated": len(info["tfs"]), "n_motif_records": len(enrich), "max_nes": float(nes.max()),
        "run_directory": str(work), "num_workers": workers, "seed": seed, "auc_threshold": auc_threshold,
        "rank_threshold": rank_threshold, "nes_threshold": nes_threshold}


def run_module_e_grn_pyscenic(
    log1p_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    config: Dict[str, Any],
    logs_dir: str = "logs",
) -> Tuple[Dict[str, Any], pd.DataFrame, pd.DataFrame]:
    """Execute actual pySCENIC when enabled; otherwise explicitly run the demo."""
    from tempfile import mkdtemp
    logger = setup_logger("module_e_pyscenic", logs_dir=logs_dir)
    cfg = config.get("grn_pyscenic", {})
    paths = config.get("paths", {})
    tables_dir = Path(paths.get("results_tables_dir", "results/tables")).resolve()
    plots_dir = Path(paths.get("results_plots_dir", "results/plots")).resolve()
    tables_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)
    manifest = tables_dir / "grn_run_summary.json"
    external = bool(cfg.get("enable_external_pyscenic", False))
    summary = {"status": "RUNNING", "external_requested": external, "execution_mode": "none"}
    manifest.write_text(json.dumps(summary, indent=2))
    try:
        expr = log1p_df.copy()
        meta = meta_df.copy()
        if expr.index.hasnans or expr.columns.hasnans or meta.index.hasnans:
            raise ValueError("Missing cell or gene identifiers in Module E input.")
        expr.index = expr.index.map(str)
        expr.columns = expr.columns.map(str)
        meta.index = meta.index.map(str)
        if (expr.shape[0] < 3 or expr.shape[1] < 3 or not expr.index.is_unique or not expr.columns.is_unique
                or not meta.index.is_unique or set(meta.index) != set(expr.index)
                or any(not g.strip() for g in expr.columns) or any(not c.strip() for c in expr.index)):
            raise ValueError("Module E requires unique, aligned cell IDs and gene symbols; at least three cells and genes.")
        expr = expr.apply(pd.to_numeric, errors="raise")
        if not np.isfinite(expr.to_numpy()).all() or (expr.to_numpy() < 0).any():
            raise ValueError("Module E requires finite nonnegative expression values.")
        meta = meta.loc[expr.index]
        group_key = "cluster" if "cluster" in meta.columns else "condition"
        if group_key not in meta or meta[group_key].isna().any():
            raise ValueError("Module E requires complete cluster or condition labels.")
        if external:
            work = Path(mkdtemp(prefix="pyscenic_run_", dir=tables_dir))
            summary["run_directory"] = str(work)
            adjacencies_df, auc_df, regulons, details = _run_external_pyscenic(expr, config, work, logger)
            summary.update(details)
        else:
            tfs = [g for g in expr.columns if g in BUILTIN_HUMAN_TFS and expr[g].nunique() > 1]
            if not tfs:
                raise ValueError("No expressed built-in TFs for the co-expression demo; arbitrary genes will not be treated as TFs.")
            corr = expr.corr(method="spearman").fillna(0.0)
            rows, regulons = [], {}
            for tf in tfs:
                tf_corrs = corr.loc[tf].drop(labels=[tf]).sort_values(ascending=False)
                targets = tf_corrs[tf_corrs > 0.15].head(8)
                if len(targets) < 3:
                    targets = tf_corrs.head(4)
                regulons[f"{tf}(+)"] = {g: 1.0 for g in [tf] + targets.index.tolist()}
                for target, weight in targets.items():
                    rows.append({"TF": tf, "target": target, "spearman_importance": round(float(weight), 4), "regulon_name": f"{tf}(+)"})
            adjacencies_df = pd.DataFrame(rows)
            ranks = expr.rank(axis=1, ascending=False, method="average")
            cutoff = max(5, int(0.25 * expr.shape[1]))
            scores = {name: ((cutoff - ranks[list(genes)] + 1).clip(lower=0) / cutoff).mean(axis=1)
                      for name, genes in regulons.items()}
            auc_df = pd.DataFrame(scores, index=expr.index)
            summary.update(execution_mode="coexpression_aucell_demo", n_tfs_evaluated=len(tfs), references_validated=False)
        mean_auc = auc_df.groupby(meta[group_key]).mean()
        fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=150)
        label = "AUCell activity" if external else "Demo rank-enrichment score"
        try:
            sns.heatmap(mean_auc, cmap="magma", annot=mean_auc.size <= 150, fmt=".2f", cbar_kws={"label": label}, ax=ax)
            ax.set_title(f"{label} by {group_key.capitalize()}", fontweight="bold")
            ax.set_xlabel("Inferred Regulon")
            ax.set_ylabel(group_key.capitalize())
            fig.tight_layout()
            fig.savefig(plots_dir / "07_regulon_activity_heatmap.png", bbox_inches="tight")
        finally:
            plt.close(fig)
        adjacencies_df.to_csv(tables_dir / "grn_tf_target_adjacencies.csv", index=False)
        auc_df.to_csv(tables_dir / "regulon_auc_activity_matrix.csv", index_label="Cell")
        pd.DataFrame([{"regulon": name, "gene": g, "weight": w} for name, genes in regulons.items()
                      for g, w in genes.items()]).to_csv(tables_dir / "grn_regulon_membership.csv", index=False)
        summary.update(status="COMPLETED", n_regulons_scored=len(regulons), n_adjacency_edges=len(adjacencies_df),
                       auc_matrix_shape=list(auc_df.shape), regulon_sizes={name: len(genes) for name, genes in regulons.items()},
                       expression_input="Module C normalized log1p expression (all retained genes, not scaled/HVG-only)")
        manifest.write_text(json.dumps(summary, indent=2))
        record_audit_event("module_e_pyscenic", "COMPLETED", summary, logs_dir=logs_dir)
        return summary, adjacencies_df, auc_df
    except Exception as exc:
        summary.update(status="FAIL", execution_mode="none", error=str(exc))
        manifest.write_text(json.dumps(summary, indent=2))
        record_audit_event("module_e_pyscenic", "ERROR", summary, logs_dir=logs_dir)
        logger.exception("Module E failed; previous results must not be interpreted as current.")
        raise

# ==============================================================================
# MODULE F: PATHWAY ENRICHMENT (ORA / GSEApy) & PATHWAY ACTIVITY (decoupler)
# ==============================================================================
def _pathway_gene_sets(config):
    """Read only local, explicitly selected gene sets; exact gene IDs, no silent remapping."""
    import hashlib
    cfg = config.get("pathway_analysis", {})
    library = cfg.get("gene_set_library", "builtin_immune_hallmark")
    species = config.get("project", {}).get("species", "Homo sapiens")
    if library == "builtin_immune_hallmark":
        if species != "Homo sapiens":
            raise ValueError("Built-in pathway gene sets use human gene symbols; select a matching local GMT.")
        sets = {k: list(v) for k, v in BUILTIN_GENE_SETS.items()}
        return sets, {"library": library, "scope": "six curated demonstration gene sets", "species": species,
                      "sha256": hashlib.sha256(json.dumps(sets, sort_keys=True).encode()).hexdigest()}
    if library != "local_gmt":
        raise ValueError("Select builtin_immune_hallmark or local_gmt; remote lookups are not supported.")
    if cfg.get("gene_set_species") != species or not str(cfg.get("gene_set_version", "")).strip():
        raise ValueError("Local GMT requires matching gene_set_species and an explicit gene_set_version.")
    path = Path(cfg.get("gene_set_path", "")).expanduser().resolve()
    raw = path.read_bytes()
    sets = {}
    for line in raw.decode("utf-8-sig").splitlines():
        if not line.strip():
            continue
        fields = line.rstrip().split("\t")
        if len(fields) < 3 or not fields[0].strip() or fields[0] in sets or any(not g.strip() for g in fields[2:]):
            raise ValueError("Invalid or duplicate pathway in GMT file.")
        sets[fields[0]] = sorted(set(g.strip() for g in fields[2:]))
    if not sets:
        raise ValueError("Empty GMT gene-set library.")
    return sets, {"library": library, "path": str(path), "version": cfg["gene_set_version"], "species": species,
                  "sha256": hashlib.sha256(raw).hexdigest()}


ORA_COLUMNS = ["pathway", "direction", "overlap_count", "pathway_size", "query_size", "overlap_ratio",
               "odds_ratio", "pval", "overlapping_genes", "padj", "neg_log10_padj"]
GSEA_COLUMNS = ["pathway", "ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val", "Lead_genes"]


def _pathway_ora(sets, background, queries, min_size, max_size):
    rows = []
    for direction, query in queries.items():
        if not query:
            continue
        for name, members in sets.items():
            pw = set(members) & background
            if not min_size <= len(pw) <= max_size:
                continue
            overlap = sorted(query & pw)
            a, b, c = len(overlap), len(pw-query), len(query-pw)
            d = len(background)-a-b-c
            _, p = stats.fisher_exact([[a,b],[c,d]], alternative="greater")
            # Consistent Haldane-Anscombe corrected effect estimate; exact Fisher p-value.
            odds = (a+0.5)*(d+0.5)/((b+0.5)*(c+0.5))
            rows.append(dict(pathway=name, direction=direction, overlap_count=a, pathway_size=len(pw),
                             query_size=len(query), overlap_ratio=a/len(pw), odds_ratio=odds,
                             pval=float(p), overlapping_genes=";".join(overlap)))
    result = pd.DataFrame(rows, columns=ORA_COLUMNS[:-2])
    result["padj"] = benjamini_hochberg_fdr(result["pval"].to_numpy(dtype=float))
    result["neg_log10_padj"] = -np.log10(np.clip(result["padj"], 1e-300, 1))
    return result.sort_values(["padj", "odds_ratio"], ascending=[True, False]).reset_index(drop=True)


def _pathway_settings(config):
    return {"pathway_analysis": config.get("pathway_analysis", {}),
            "differential_expression": config.get("differential_expression", {}),
            "project_species": config.get("project", {}).get("species", "Homo sapiens"),
            "seed": config.get("project", {}).get("random_seed", 42)}


def run_module_f_pathway_analysis(
    de_df: pd.DataFrame,
    log1p_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    config: Dict[str, Any],
    logs_dir: str = "logs",
) -> Tuple[Dict[str, Any], pd.DataFrame, pd.DataFrame]:
    """Directional Fisher ORA, GSEApy prerank, and real Decoupler activity inference."""
    logger = setup_logger("module_f_pathway", logs_dir=logs_dir)
    cfg = config.get("pathway_analysis", {})
    de_cfg = config.get("differential_expression", {})
    paths = config.get("paths", {})
    tables = Path(paths.get("results_tables_dir", "results/tables"))
    plots = Path(paths.get("results_plots_dir", "results/plots"))
    tables.mkdir(parents=True, exist_ok=True)
    plots.mkdir(parents=True, exist_ok=True)
    manifest = tables / "pathway_run_summary.json"
    summary = {"status": "RUNNING", "settings": _pathway_settings(config)}
    manifest.write_text(json.dumps(summary, indent=2))
    try:
        import gseapy as gp
        import decoupler as dc
        from importlib.metadata import version
        sets, resource = _pathway_gene_sets(config)
        method = cfg.get("method", "ora_and_preranked")
        activity_method = cfg.get("activity_method", "zscore")
        if method not in {"ora_and_preranked", "ora"} or activity_method not in {"zscore", "ulm"}:
            raise ValueError("Unsupported pathway or activity method.")
        min_size, max_size = int(cfg.get("min_pathway_size",3)), int(cfg.get("max_pathway_size",500))
        fdr, lfc = float(de_cfg.get("fdr_threshold",.05)), float(de_cfg.get("log2fc_threshold",.5))
        pathway_fdr = float(cfg.get("fdr_threshold",.1))
        permutations, workers = int(cfg.get("permutation_num",1000)), int(cfg.get("num_workers",2))
        seed = int(config.get("project", {}).get("random_seed",42))
        if not (2 <= min_size <= max_size and 0 < fdr <= 1 and np.isfinite(lfc) and lfc > 0
                and 0 < pathway_fdr <= 1 and permutations >= 100 and workers >= 1):
            raise ValueError("Invalid Module F thresholds or permutation/worker settings.")
        expr, meta = log1p_df.copy(), meta_df.copy()
        if expr.index.hasnans or expr.columns.hasnans or meta.index.hasnans:
            raise ValueError("Missing expression or metadata identifiers.")
        expr.index, expr.columns, meta.index = expr.index.map(str), expr.columns.map(str), meta.index.map(str)
        if (expr.empty or not expr.index.is_unique or not expr.columns.is_unique or not meta.index.is_unique
                or set(meta.index)!=set(expr.index) or any(not g.strip() for g in expr.columns)
                or any(not c.strip() for c in expr.index)):
            raise ValueError("Module F requires unique aligned expression and metadata identifiers.")
        expr = expr.apply(pd.to_numeric, errors="raise")
        if not np.isfinite(expr.to_numpy()).all() or (expr.to_numpy()<0).any():
            raise ValueError("Module F requires finite nonnegative normalized log1p expression.")
        meta = meta.loc[expr.index]
        group = "cluster" if "cluster" in meta else de_cfg.get("group_column", "condition")
        if group not in meta or meta[group].isna().any():
            raise ValueError("Missing grouping labels for activity visualization.")
        cols = ["gene", "log2fc", "pval", "padj", "pseudobulk_t_statistic"]
        if not set(cols).issubset(de_df.columns):
            raise ValueError("Rerun Module D to create the signed pseudobulk statistic and DE results.")
        de = de_df[cols].copy()
        if de.gene.isna().any():
            raise ValueError("Missing DE gene identifier.")
        de.gene = de.gene.astype(str)
        if de.empty or de.gene.duplicated().any() or not set(de.gene).issubset(expr.columns):
            raise ValueError("DE gene identifiers must be unique and present in expression; rerun Modules C/D.")
        for c in cols[1:]:
            de[c] = pd.to_numeric(de[c], errors="raise")
        if (not np.isfinite(de[["log2fc","pval","padj"]].to_numpy()).all()
                or ((de[["pval","padj"]]<0)|(de[["pval","padj"]]>1)).any().any()
                or np.isinf(de.pseudobulk_t_statistic).any()):
            raise ValueError("Invalid differential expression statistics.")
        valid = de[np.isfinite(de.pseudobulk_t_statistic)].copy()
        background = set(valid.gene)
        if not background:
            raise ValueError("No genes with finite replicate-level statistics; inspect Module D.")
        queries = {"up": set(valid.loc[(valid.padj<=fdr)&(valid.log2fc>=lfc),"gene"]),
                   "down": set(valid.loc[(valid.padj<=fdr)&(valid.log2fc<=-lfc),"gene"])}
        ora = _pathway_ora(sets, background, queries, min_size, max_size)
        ora.to_csv(tables / "pathway_enrichment_ora.csv", index=False)
        warnings = []
        if not any(queries.values()):
            warnings.append("No significant DE query genes; ORA not performed (no artificial fallback).")
        elif ora.empty:
            warnings.append("No gene sets overlap the eligible ORA universe within configured size limits.")
        ranking = valid[["gene","pseudobulk_t_statistic"]].sort_values(
            ["pseudobulk_t_statistic","gene"], ascending=[False,True], kind="mergesort")
        ranking.to_csv(tables / "pathway_gsea_ranking.csv", index=False)
        ties = int(ranking.pseudobulk_t_statistic.duplicated(keep=False).sum())
        if ties:
            warnings.append(f"{ties} ranked genes have tied statistics; GSEA tie order may affect enrichment.")
        gsea = pd.DataFrame(columns=GSEA_COLUMNS)
        gsea_status = "DISABLED" if method == "ora" else "NOT_TESTABLE"
        gsea_sets = {k: sorted(set(v)&background) for k,v in sets.items()
                     if min_size <= len(set(v)&background) <= max_size and len(set(v)&background)<len(background)}
        if method == "ora_and_preranked":
            if ranking.pseudobulk_t_statistic.nunique() < 2 or not gsea_sets:
                warnings.append("Preranked GSEA not testable: insufficient rank variation or eligible sets.")
            else:
                result = gp.prerank(rnk=ranking, gene_sets=gsea_sets, min_size=min_size, max_size=max_size,
                                    permutation_num=permutations, threads=workers, seed=seed, outdir=None,
                                    no_plot=True, ascending=None, method="permutation", verbose=False)
                gsea = result.res2d.rename(columns={"Term":"pathway"})[GSEA_COLUMNS].copy()
                for c in GSEA_COLUMNS[1:6]:
                    gsea[c] = pd.to_numeric(gsea[c], errors="raise")
                if (gsea.empty or gsea.pathway.duplicated().any() or set(gsea.pathway)!=set(gsea_sets)
                        or not np.isfinite(gsea[GSEA_COLUMNS[1:6]].to_numpy()).all()
                        or ((gsea[GSEA_COLUMNS[3:6]]<0)|(gsea[GSEA_COLUMNS[3:6]]>1)).any().any()):
                    raise ValueError("Invalid GSEApy result table.")
                gsea_status = "COMPLETED"
                if (gsea[GSEA_COLUMNS[3:6]]==0).any().any():
                    warnings.append("Zero permutation p/q values are finite-resolution estimates, not exact zero probabilities.")
        gsea.to_csv(tables / "pathway_enrichment_gsea.csv", index=False)
        # Use expressed genes, not only DE genes; membership weights are unsigned (+1).
        expr = expr.loc[:, (expr!=0).any(axis=0)]
        expressed = set(expr.columns)
        activity_sets = {k: sorted(set(v)&expressed) for k,v in sets.items()
                         if min_size<=len(set(v)&expressed)<=max_size and len(set(v)&expressed)<len(expressed)}
        if not activity_sets or (expr==0).all(axis=1).any():
            raise ValueError("No eligible activity network or empty cells; check gene identifiers and input matrix.")
        network = pd.DataFrame([(k,g,1.0) for k,v in activity_sets.items() for g in v], columns=["source","target","weight"])
        network.to_csv(tables / "pathway_activity_network.csv", index=False)
        activity, pvals = getattr(dc.mt, activity_method)(data=expr, net=network, tmin=min_size)
        def validate_scores(frame):
            if (not isinstance(frame,pd.DataFrame) or not frame.index.is_unique or not frame.columns.is_unique
                    or set(frame.index)!=set(expr.index) or set(frame.columns)!=set(activity_sets)
                    or not np.isfinite(frame.to_numpy()).all()):
                raise ValueError("Invalid Decoupler output dimensions, labels, or values.")
            return frame.loc[expr.index, sorted(activity_sets)]
        activity = validate_scores(activity)
        pvals = validate_scores(pvals)
        if ((pvals<0)|(pvals>1)).any().any():
            raise ValueError("Decoupler returned invalid p-values.")
        activity.to_csv(tables / "pathway_activity_scores.csv", index_label="cell_id")
        pvals.to_csv(tables / "pathway_activity_pvalues.csv", index_label="cell_id")
        # Always regenerate the original figure, even when ORA is legitimately empty.
        fig, ax = plt.subplots(figsize=(8,4.5), dpi=150)
        if ora.empty:
            ax.text(.5,.5,"No eligible ORA tests\nSee pathway run summary",ha="center",va="center",transform=ax.transAxes)
            ax.set_axis_off()
        else:
            plot = ora.head(20).iloc[::-1]
            ax.barh(plot.pathway + " (" + plot.direction + ")", plot.neg_log10_padj)
            ax.axvline(-np.log10(pathway_fdr),ls="--",color="gray")
            ax.set_xlabel("-log10 BH-adjusted p-value")
        ax.set_title("Directional pathway ORA")
        fig.tight_layout(); fig.savefig(plots / "08_pathway_enrichment_barplot.png",bbox_inches="tight"); plt.close(fig)
        fig, ax = plt.subplots(figsize=(9,4.5),dpi=150)
        means = activity.groupby(meta[group], observed=True).mean().iloc[:30,:30]
        sns.heatmap(means,cmap="vlag",center=0,ax=ax)
        ax.set_title(f"Decoupler {activity_method}: mean activity by {group} (up to 30 groups/sets)")
        fig.tight_layout(); fig.savefig(plots / "09_pathway_activity_heatmap.png",bbox_inches="tight"); plt.close(fig)
        fig, ax = plt.subplots(figsize=(8,4.5),dpi=150)
        if gsea.empty:
            ax.text(.5,.5,"No GSEA results: " + gsea_status,ha="center",va="center",transform=ax.transAxes); ax.set_axis_off()
        else:
            plot = gsea.loc[gsea.NES.abs().nlargest(20).index].sort_values("NES")
            ax.barh(plot.pathway,plot.NES); ax.axvline(0,color="gray"); ax.set_xlabel("Normalized enrichment score")
        ax.set_title("GSEApy preranked enrichment")
        fig.tight_layout(); fig.savefig(plots / "10_pathway_gsea_nes.png",bbox_inches="tight"); plt.close(fig)
        if resource["library"] == "builtin_immune_hallmark":
            warnings.append("Six built-in demonstration gene sets: not a comprehensive pathway database.")
        summary.update(status="COMPLETED", resource=resource, ora_method="directional_fisher_bh_across_directions",
                       gsea_status=gsea_status, gsea_method="gseapy_prerank_permutation" if gsea_status=="COMPLETED" else None,
                       activity_method="decoupler_"+activity_method, gseapy_version=version("gseapy"), decoupler_version=version("decoupler"),
                       n_background_genes=len(background), n_excluded_de_genes=len(de)-len(valid), n_query_genes=sum(map(len,queries.values())),
                       n_up_query=len(queries["up"]), n_down_query=len(queries["down"]), n_pathways_tested=len(ora),
                       n_gsea_pathways=len(gsea), n_significant_gsea=int((gsea["FDR q-val"]<=pathway_fdr).sum()),
                       top_gsea=gsea.sort_values("FDR q-val").head(10).to_dict(orient="records"),
                       n_ranked_genes=len(ranking), n_tied_ranked_genes=ties,
                       n_activity_pathways=len(activity_sets), activity_shape=list(activity.shape), n_cells=len(expr), activity_group=group,
                       permutation_num=permutations, seed=seed, min_pathway_size=min_size,max_pathway_size=max_size,
                       de_fdr=fdr,de_log2fc=lfc,pathway_fdr=pathway_fdr,warnings=warnings)
        record_audit_event("module_f_pathway","COMPLETED",summary,logs_dir=logs_dir)
        manifest.write_text(json.dumps(summary,indent=2))
        return summary, ora, activity
    except Exception as exc:
        summary.update(status="ERROR", error=str(exc))
        manifest.write_text(json.dumps(summary,indent=2))
        record_audit_event("module_f_pathway","ERROR",summary,logs_dir=logs_dir)
        logger.exception("Module F failed; previous artifacts are not current results.")
        raise
