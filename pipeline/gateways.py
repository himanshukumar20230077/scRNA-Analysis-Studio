"""Automated Quality Gateways (Gateways 1 through 5) between major scRNA-seq stages."""
from pathlib import Path
from zlib import error as GzipError
from typing import Any, Dict, List, Optional
import numpy as np
import pandas as pd
from pipeline.cellranger import read_cellranger_input
from pipeline.validation import ValidationResult, validate_fastq_directory


def evaluate_gateway_1_upstream(
    config: Dict[str, Any],
    thresholds: Dict[str, Any],
    upstream_summary: Optional[Dict[str, Any]] = None,
) -> ValidationResult:
    """Gateway 1: Upstream QC & Cell Ranger Readiness Gate.

    Verifies either:
      (a) Raw FASTQ integrity, pairing, and reference availability when upstream tools are enabled, OR
      (b) Precomputed count matrix availability and minimum dimension sanity when starting downstream.
    """
    res = ValidationResult(status="PASS", stage="gateway_1_upstream")
    up_cfg = config.get("upstream", {})
    g1_thresh = thresholds.get("gateway_1_upstream", {})

    for tool in ("fastqc", "multiqc", "cellranger"):
        if up_cfg.get(f"enable_{tool}", False):
            status = (upstream_summary or {}).get(f"{tool}_status", "NOT_RUN")
            res.metrics[f"{tool}_status"] = status
            if status != "COMPLETED":
                res.errors.append(f"{tool} is enabled but its execution status is {status}.")
    if upstream_summary:
        res.warnings.extend(upstream_summary.get("warnings", []))
        res.errors.extend(upstream_summary.get("errors", []))
    if res.errors:
        res.status = "FAIL"
        return res

    if up_cfg.get("enable_cellranger", False):
        try:
            counts, _, metadata = read_cellranger_input(config, upstream_summary)
        except (ValueError, OSError, EOFError, GzipError) as exc:
            res.status = "FAIL"
            res.errors.append(f"Cell Ranger matrix validation failed: {exc}")
            return res
        n_cells, n_genes = counts.shape
        matrix_source = upstream_summary["cellranger_matrix_dir"]
        res.metrics["sample_id"] = metadata["sample_id"].iloc[0]
        res.metrics["input_source"] = "cellranger"
    else:
        if up_cfg.get("enable_fastqc", False):
            fq_res = validate_fastq_directory(
                fastq_dir=up_cfg.get("fastq_dir", "data/raw/fastqs"),
                min_size_bytes=g1_thresh.get("min_fastq_file_size_bytes", 100),
            )
            res.messages.extend(fq_res.messages)
            res.warnings.extend(fq_res.warnings)
            res.errors.extend(fq_res.errors)
            res.metrics.update(fq_res.metrics)
            if fq_res.status == "FAIL":
                res.status = "FAIL"
                return res

        elif not up_cfg.get("enable_multiqc", False):
            res.warnings.append(
                "Upstream FASTQ/Cell Ranger execution is disabled (precomputed matrix route active). "
                "Skipping raw FASTQ checks and verifying downstream expression matrix input."
            )

        counts_path = Path(config.get("paths", {}).get("counts_matrix_path", ""))
        if not counts_path.exists():
            res.status = "FAIL"
            res.errors.append(f"Required expression matrix not found at '{counts_path}'.")
            return res

        df = pd.read_csv(counts_path, index_col=0)
        n_cells, n_genes = df.shape
        matrix_source = str(counts_path)
    min_c = g1_thresh.get("min_matrix_cells", 10)
    min_g = g1_thresh.get("min_matrix_genes", 15)

    res.metrics["matrix_path"] = matrix_source
    res.metrics["matrix_cells"] = int(n_cells)
    res.metrics["matrix_genes"] = int(n_genes)

    if n_cells < min_c or n_genes < min_g:
        res.status = "FAIL"
        res.errors.append(
            f"Matrix dimensions ({n_cells} x {n_genes}) are below Gateway 1 minimums "
            f"({min_c} cells, {min_g} genes)."
        )
        return res

    res.messages.append(
        f"Gateway 1 validated {n_cells} cells x {n_genes} genes from {matrix_source}."
    )
    if res.status == "PASS" and res.warnings:
        res.status = "WARNING"
    return res


def evaluate_gateway_2_scanpy_qc(
    qc_summary: Dict[str, Any],
    thresholds: Dict[str, Any],
) -> ValidationResult:
    """Gateway 2: Scanpy Preprocessing, Filtering, and Embedding Quality Gate."""
    res = ValidationResult(status="PASS", stage="gateway_2_scanpy_qc")
    g2 = thresholds.get("gateway_2_scanpy_qc", {})

    retained_cells = int(qc_summary.get("retained_cells", 0))
    retained_genes = int(qc_summary.get("retained_genes", 0))
    initial_cells = int(qc_summary.get("initial_cells", 0))
    is_finite = bool(qc_summary.get("matrix_is_finite", False))
    has_pca = bool(qc_summary.get("has_pca", False))
    has_embedding = bool(qc_summary.get("has_embedding", False))
    has_clusters = bool(qc_summary.get("has_clusters", False))

    res.metrics.update(qc_summary)

    if not is_finite:
        res.status = "FAIL"
        res.errors.append("Normalized expression matrix contains NaN or infinite values.")
        return res

    min_c_pass = g2.get("min_retained_cells_pass", 30)
    min_c_warn = g2.get("min_retained_cells_warn", 50)
    min_g_pass = g2.get("min_retained_genes_pass", 15)

    if retained_cells < min_c_pass:
        res.status = "FAIL"
        res.errors.append(
            f"Only {retained_cells} cells survived QC filtering (minimum required: {min_c_pass}). "
            "Relax filtering thresholds in configs/thresholds.yaml or inspect sample quality."
        )
        return res

    if retained_genes < min_g_pass:
        res.status = "FAIL"
        res.errors.append(
            f"Only {retained_genes} genes survived QC filtering (minimum required: {min_g_pass})."
        )
        return res

    if retained_cells < min_c_warn:
        res.warnings.append(
            f"Retained cell count ({retained_cells}) is between the PASS minimum ({min_c_pass}) "
            f"and recommended warning threshold ({min_c_warn}). Statistical power may be limited."
        )

    if initial_cells > 0:
        drop_pct = 100.0 * (initial_cells - retained_cells) / initial_cells
        res.metrics["dropped_cells_pct"] = round(drop_pct, 2)
        if drop_pct > 50.0:
            res.warnings.append(
                f"Over 50% of initial cells ({drop_pct:.1f}%) were removed during QC filtering. "
                "Verify mitochondrial and minimum gene thresholds."
            )

    if not (has_pca and has_embedding and has_clusters):
        res.status = "FAIL"
        res.errors.append(
            f"Missing required downstream embeddings or cluster assignments "
            f"(PCA={has_pca}, 2D_Embedding={has_embedding}, Clusters={has_clusters})."
        )
        return res

    res.messages.append(
        f"Gateway 2 passed: {retained_cells}/{initial_cells} cells and {retained_genes} genes retained "
        f"with valid PCA, 2D coordinates, and cluster labels."
    )
    if res.status == "PASS" and res.warnings:
        res.status = "WARNING"
    return res


def evaluate_gateway_3_de(
    de_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    config: Dict[str, Any],
    thresholds: Dict[str, Any],
) -> ValidationResult:
    """Gateway 3: Differential Expression & Pseudoreplication Safeguard Gate."""
    res = ValidationResult(status="PASS", stage="gateway_3_differential_expression")
    de_cfg = config.get("differential_expression", {})
    g3 = thresholds.get("gateway_3_differential_expression", {})

    group_col = de_cfg.get("group_column", "condition")
    rep_col = de_cfg.get("replicate_column", "sample_id")
    ref_grp = de_cfg.get("reference_group", "Control")
    trt_grp = de_cfg.get("treatment_group", "Stimulated")

    if group_col not in meta_df.columns:
        res.status = "FAIL"
        res.errors.append(f"Group column '{group_col}' not found in metadata.")
        return res

    grp_counts = meta_df[group_col].value_counts().to_dict()
    n_ref_cells = int(grp_counts.get(ref_grp, 0))
    n_trt_cells = int(grp_counts.get(trt_grp, 0))
    min_cells = g3.get("min_cells_per_group", 10)

    if n_ref_cells < min_cells or n_trt_cells < min_cells:
        res.status = "FAIL"
        res.errors.append(
            f"Insufficient cells per group for comparison '{trt_grp}' vs '{ref_grp}' "
            f"({trt_grp}={n_trt_cells}, {ref_grp}={n_ref_cells}; minimum={min_cells})."
        )
        return res

    # Check biological replicates per condition to prevent pseudoreplication
    if rep_col in meta_df.columns:
        reps_per_cond = meta_df.groupby(group_col)[rep_col].nunique().to_dict()
        n_ref_reps = int(reps_per_cond.get(ref_grp, 0))
        n_trt_reps = int(reps_per_cond.get(trt_grp, 0))
        min_reps = g3.get("min_biological_replicates_per_condition", 2)
        warn_reps = g3.get("warn_biological_replicates_per_condition", 3)

        res.metrics["replicates_reference"] = n_ref_reps
        res.metrics["replicates_treatment"] = n_trt_reps

        if n_ref_reps < min_reps or n_trt_reps < min_reps:
            res.status = "FAIL"
            res.errors.append(
                f"Pseudoreplication error: Condition comparison requires at least {min_reps} "
                f"independent biological replicates per group ({ref_grp}={n_ref_reps}, "
                f"{trt_grp}={n_trt_reps}). Treating cells from a single sample as independent "
                "replicates inflates false-positive rates."
            )
            return res
        elif n_ref_reps < warn_reps or n_trt_reps < warn_reps:
            res.warnings.append(
                f"Comparison uses {n_ref_reps} vs {n_trt_reps} biological replicates. "
                f"While sufficient for exploratory analysis (>={min_reps}), >={warn_reps} "
                "replicates per group are recommended for publication-grade statistical power."
            )

    required_cols = {"gene", "log2fc", "pval", "padj"}
    if de_df is None or de_df.empty or not required_cols.issubset(set(de_df.columns)):
        res.status = "FAIL"
        res.errors.append(
            f"Differential expression table is empty or missing required columns {required_cols}."
        )
        return res

    nan_pct = 100.0 * de_df["padj"].isna().mean()
    if nan_pct > g3.get("max_allowed_nan_pvalues_pct", 25.0):
        res.status = "FAIL"
        res.errors.append(f"Too many NaN adjusted p-values ({nan_pct:.1f}%) in DE table.")
        return res

    sig_genes = int(
        ((de_df["padj"] <= g3.get("fdr_significance_cutoff", 0.05)) &
         (de_df["log2fc"].abs() >= g3.get("abs_log2fc_cutoff", 0.5))).sum()
    )
    res.metrics["significant_de_genes"] = sig_genes
    res.metrics["total_tested_genes"] = int(len(de_df))

    if sig_genes == 0:
        res.warnings.append(
            "Zero genes passed the strict FDR and |log2FC| significance threshold; "
            "ORA has no significant query; preranked GSEA can still use eligible statistics."
        )

    res.messages.append(
        f"Gateway 3 passed: Tested {len(de_df)} genes with Benjamini-Hochberg FDR correction "
        f"({sig_genes} significant DE genes identified)."
    )
    if res.status == "PASS" and res.warnings:
        res.status = "WARNING"
    return res


def evaluate_gateway_4_pyscenic(
    grn_summary: Dict[str, Any],
    thresholds: Dict[str, Any],
) -> ValidationResult:
    """Gate actual computation evidence, not the external-mode config flag."""
    res = ValidationResult(status="PASS", stage="gateway_4_pyscenic")
    g4 = thresholds.get("gateway_4_pyscenic", {})
    res.metrics.update(grn_summary)
    mode = grn_summary.get("execution_mode")
    n_tfs = grn_summary.get("n_tfs_evaluated", 0)
    n_regulons = grn_summary.get("n_regulons_scored", 0)
    shape = grn_summary.get("auc_matrix_shape", [])
    sizes = grn_summary.get("regulon_sizes", {})
    if grn_summary.get("status") != "COMPLETED":
        res.errors.append("Module E has no completed run.")
    if (not isinstance(n_tfs, int) or n_tfs < g4.get("min_expressed_tfs", 2)
            or not isinstance(n_regulons, int) or n_regulons < 1
            or not isinstance(shape, (list, tuple)) or len(shape) != 2
            or not isinstance(shape[0], int) or shape[0] < 1 or shape[1] != n_regulons):
        res.errors.append("Insufficient TFs, regulons, or inconsistent AUCell matrix dimensions.")
    if (not isinstance(sizes, dict) or len(sizes) != n_regulons or not sizes
            or any(not isinstance(v, int) or v < g4.get("min_regulon_size", 3) for v in sizes.values())):
        res.errors.append("Missing regulon size evidence or regulons below min_regulon_size.")
    if mode == "external_pyscenic_cli":
        steps = grn_summary.get("external_steps", [])
        expected = ["preflight", "grn", "ctx", "regulons", "aucell"]
        if (not isinstance(steps, list) or any(not isinstance(x, dict) for x in steps)
                or [x.get("stage") for x in steps] != expected
                or any(x.get("exit_code") != 0 for x in steps)
                or grn_summary.get("pyscenic_version") != "0.12.1"
                or not grn_summary.get("n_motif_records", 0)):
            res.errors.append("Missing successful external pySCENIC command/motif evidence.")
        if g4.get("require_external_dbs_for_cli", True) and grn_summary.get("references_validated") is not True:
            res.errors.append("External reference database validation is required.")
    elif mode == "coexpression_aucell_demo":
        if grn_summary.get("external_requested") or not g4.get("allow_coexpression_regulon_fallback", True):
            res.errors.append("Co-expression demo is not permitted for this run.")
        else:
            res.warnings.append("cisTarget motif pruning and actual AUCell were not executed; demo co-expression/rank scores only.")
    else:
        res.errors.append("Unknown or failed GRN execution mode.")
    if res.errors:
        res.status = "FAIL"
    else:
        res.status = "WARNING" if res.warnings else "PASS"
        res.messages.append(f"Gateway 4 {res.status}: {mode}; {n_regulons} regulons across {shape[0]} cells.")
    return res


def evaluate_gateway_5_pathway(
    pathway_df: pd.DataFrame,
    pathway_summary: Dict[str, Any],
    thresholds: Dict[str, Any],
) -> ValidationResult:
    """Validate execution evidence and numerical results, not biological significance."""
    res = ValidationResult(status="PASS", stage="gateway_5_pathway")
    g5 = thresholds.get("gateway_5_pathway", {})
    res.metrics.update(pathway_summary)
    try:
        n_bg = int(pathway_summary.get("n_background_genes", 0))
        n_query = int(pathway_summary.get("n_query_genes", -1))
        n_up = int(pathway_summary.get("n_up_query", -1))
        n_down = int(pathway_summary.get("n_down_query", -1))
        shape = pathway_summary.get("activity_shape", [])
        n_gsea = int(pathway_summary.get("n_gsea_pathways", 0))
        gsea_status = pathway_summary.get("gsea_status")
        required = {"pathway", "direction", "overlap_count", "pathway_size", "query_size", "pval", "padj", "odds_ratio"}
        if pathway_summary.get("status") != "COMPLETED":
            raise ValueError("No completed Module F execution manifest.")
        if (pathway_summary.get("ora_method") != "directional_fisher_bh_across_directions"
                or pathway_summary.get("activity_method") not in {"decoupler_zscore", "decoupler_ulm"}
                or not pathway_summary.get("decoupler_version") or not pathway_summary.get("gseapy_version")
                or not pathway_summary.get("resource", {}).get("sha256")):
            raise ValueError("Missing executed method or pathway resource provenance.")
        if (n_bg < g5.get("min_overlap_with_background", 3) or min(n_up,n_down)<0 or n_query != n_up+n_down
                or n_query>n_bg or pathway_summary.get("n_ranked_genes") != n_bg):
            raise ValueError("Invalid eligible background, ranking, or query counts.")
        if (len(shape)!=2 or min(shape)<=0 or shape != [pathway_summary.get("n_cells"), pathway_summary.get("n_activity_pathways")]):
            raise ValueError("Invalid activity matrix dimensions.")
        if (gsea_status not in {"COMPLETED","NOT_TESTABLE","DISABLED"}
                or (gsea_status=="COMPLETED" and (n_gsea<=0 or pathway_summary.get("gsea_method")!="gseapy_prerank_permutation"))
                or (gsea_status!="COMPLETED" and (n_gsea!=0 or pathway_summary.get("gsea_method") is not None))):
            raise ValueError("Invalid GSEA execution status.")
        if pathway_df is None or not required.issubset(pathway_df.columns) or len(pathway_df)!=pathway_summary.get("n_pathways_tested"):
            raise ValueError("Missing or inconsistent directional ORA table.")
        if not pathway_df.empty:
            numeric = pathway_df[["overlap_count","pathway_size","query_size","pval","padj","odds_ratio"]].to_numpy(dtype=float)
            if (not np.isfinite(numeric).all() or not np.equal(numeric[:,:3], np.floor(numeric[:,:3])).all()
                    or (numeric[:,:3]<0).any() or (numeric[:,3:5]<0).any() or (numeric[:,3:5]>1).any()
                    or (numeric[:,5]<=0).any() or (pathway_df.overlap_count>pathway_df.pathway_size).any()
                    or (pathway_df.overlap_count>pathway_df.query_size).any()
                    or ((pathway_df.pathway_size+pathway_df.query_size-pathway_df.overlap_count)>n_bg).any()
                    or not pathway_df.pathway_size.between(g5.get("min_pathway_size",3),g5.get("max_pathway_size",500)).all()
                    or not pathway_df.direction.isin(["up","down"]).all()
                    or not (pathway_df.query_size == pathway_df.direction.map({"up":n_up,"down":n_down})).all()
                    or pathway_df.duplicated(["pathway","direction"]).any()):
                raise ValueError("Invalid ORA counts, sizes, probabilities, or duplicate rows.")
        cutoff = float(g5.get("fdr_cutoff",.1))
        if not 0 < cutoff <= 1:
            raise ValueError("Invalid Gateway 5 FDR cutoff.")
        sig = int((pathway_df.padj<=cutoff).sum())
        res.metrics["significant_pathways"] = sig
        res.warnings.extend(pathway_summary.get("warnings", []))
        if n_query < g5.get("min_input_genes",3):
            res.warnings.append("Few or no significant query genes; ORA is limited or not testable, not a software failure.")
        if sig==0:
            res.warnings.append("No ORA tests reached Gateway 5 FDR cutoff.")
        if cutoff != pathway_summary.get("pathway_fdr"):
            res.warnings.append("Gateway FDR cutoff differs from Module F reporting cutoff.")
        res.status = "WARNING" if res.warnings else "PASS"
        res.messages.append(f"Gateway 5 {res.status}: {len(pathway_df)} ORA tests; GSEA {gsea_status}; {shape[1]} activity pathways across {shape[0]} cells.")
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        res.status = "FAIL"
        res.errors.append(str(exc))
    return res
