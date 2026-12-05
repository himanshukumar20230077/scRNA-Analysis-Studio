#!/usr/bin/env python3
"""End-to-End Command-Line Orchestrator for the scRNA-seq Analysis Framework.

Runs:
  1. Module A: Data Intake & Metadata Validation
  2. Module B + Gateway 1: Upstream QC & Input Readiness Gate
  3. Module C + Gateway 2: Scanpy Single-Cell QC, Normalization, HVG, PCA, 2D Embedding, Clustering & Markers
  4. Module D + Gateway 3: Pseudobulk + Wilcoxon Differential Gene Expression & Replication Gate
  5. Module E + Gateway 4: Gene Regulatory Network & AUCell Regulon Activity Scoring
  6. Module F + Gateway 5: Pathway Over-Representation Analysis & Activity Scoring
  7. Final Markdown & JSON Reproducibility Report Generation
"""
import argparse
import sys
from pathlib import Path

# Ensure project root is on sys.path when invoked as `python3 scripts/run_pipeline_cli.py`
PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from pipeline.execution import (
    run_module_b_upstream_qc,
    run_module_c_scanpy_analysis,
    run_module_d_differential_expression,
    run_module_e_grn_pyscenic,
    run_module_f_pathway_analysis,
)
from pipeline.gateways import (
    evaluate_gateway_1_upstream,
    evaluate_gateway_2_scanpy_qc,
    evaluate_gateway_3_de,
    evaluate_gateway_4_pyscenic,
    evaluate_gateway_5_pathway,
)
from pipeline.logging_config import setup_logger
from pipeline.reporting import generate_pipeline_report
from pipeline.validation import load_yaml_config, validate_expression_and_metadata
from scripts.generate_demo_dataset import build_demo_dataset


def run_complete_workflow(
    config_path: str = "configs/default.yaml",
    thresholds_path: str = "configs/thresholds.yaml",
    auto_generate_demo_if_missing: bool = True,
) -> int:
    config = load_yaml_config(config_path)
    thresholds = load_yaml_config(thresholds_path)
    logs_dir = config.get("paths", {}).get("logs_dir", "logs")
    logger = setup_logger("pipeline_cli", logs_dir=logs_dir)

    gate_results = {}
    raw_input = config.get("upstream", {}).get("enable_cellranger", False)

    # Stage 1: Module A Data Intake Validation
    logger.info("=== Stage 1: Module A Data Intake Validation ===")
    if raw_input:
        logger.info("Selected Cell Ranger FASTQ input. Module B will validate FASTQs and the reference.")
    else:
        counts_path = config["paths"]["counts_matrix_path"]
        meta_path = config["paths"]["metadata_path"]
        demo_paths = (Path("data/processed/demo_synthetic_counts.csv"), Path("data/processed/demo_metadata.csv"))
        selected_paths = (Path(counts_path), Path(meta_path))
        if (auto_generate_demo_if_missing
                and tuple(path.resolve() for path in selected_paths) == tuple(path.resolve() for path in demo_paths)
                and any(not path.is_file() for path in selected_paths)):
            logger.info("Demo dataset not found on disk; generating synthetic PBMC dataset first...")
            build_demo_dataset(counts_path, meta_path, seed=int(config["project"]["random_seed"]))
        intake_res = validate_expression_and_metadata(
            counts_path=counts_path,
            metadata_path=meta_path,
            expected_species=config["project"]["species"],
        )
        gate_results["module_a_intake"] = intake_res.to_dict()
        if intake_res.status == "FAIL":
            logger.error("Module A failed: %s", intake_res.errors)
            return 1

    # Stage 2: Module B Upstream QC & Gateway 1
    logger.info("=== Stage 2: Module B Upstream QC & Gateway 1 ===")
    upstream_summary = run_module_b_upstream_qc(config, logs_dir=logs_dir, thresholds=thresholds)
    g1_res = evaluate_gateway_1_upstream(config, thresholds, upstream_summary)
    gate_results["gateway_1_upstream"] = g1_res.to_dict()
    if g1_res.status == "FAIL":
        logger.error(f"Gateway 1 failed: {g1_res.errors}")
        return 1

    # Stage 3: Module C Scanpy Analysis & Gateway 2
    logger.info("=== Stage 3: Module C Scanpy Analysis & Gateway 2 ===")
    qc_summary, log1p_df, filtered_meta, markers_df = run_module_c_scanpy_analysis(
        config, thresholds, logs_dir=logs_dir, upstream_summary=upstream_summary
    )
    g2_res = evaluate_gateway_2_scanpy_qc(qc_summary, thresholds)
    gate_results["gateway_2_scanpy_qc"] = g2_res.to_dict()
    if g2_res.status == "FAIL":
        logger.error(f"Gateway 2 failed: {g2_res.errors}")
        return 1

    # Stage 4: Module D Differential Expression & Gateway 3
    logger.info("=== Stage 4: Module D Differential Expression & Gateway 3 ===")
    de_df = run_module_d_differential_expression(log1p_df, filtered_meta, config, logs_dir=logs_dir)
    g3_res = evaluate_gateway_3_de(de_df, filtered_meta, config, thresholds)
    gate_results["gateway_3_differential_expression"] = g3_res.to_dict()
    if g3_res.status == "FAIL":
        logger.error(f"Gateway 3 failed: {g3_res.errors}")
        return 1

    # Stage 5: Module E GRN / Regulon Scoring & Gateway 4
    logger.info("=== Stage 5: Module E GRN / Regulon Analysis & Gateway 4 ===")
    try:
        grn_summary, adj_df, auc_df = run_module_e_grn_pyscenic(
            log1p_df, filtered_meta, config, logs_dir=logs_dir
        )
    except Exception:
        logger.exception("Module E failed; stopping workflow without a new success report.")
        return 1
    g4_res = evaluate_gateway_4_pyscenic(grn_summary, thresholds)
    gate_results["gateway_4_pyscenic"] = g4_res.to_dict()
    if g4_res.status == "FAIL":
        logger.error(f"Gateway 4 failed: {g4_res.errors}")
        return 1

    # Stage 6: Module F Pathway Enrichment & Gateway 5
    logger.info("=== Stage 6: Module F Pathway Enrichment & Gateway 5 ===")
    try:
        pw_summary, pathway_df, pw_act_df = run_module_f_pathway_analysis(
            de_df, log1p_df, filtered_meta, config, logs_dir=logs_dir
        )
    except Exception:
        logger.exception("Module F failed; stopping workflow without a new success report.")
        return 1
    g5_res = evaluate_gateway_5_pathway(pathway_df, pw_summary, thresholds)
    gate_results["gateway_5_pathway"] = g5_res.to_dict()
    if g5_res.status == "FAIL":
        logger.error(f"Gateway 5 failed: {g5_res.errors}")
        return 1

    # Stage 7: Final Report Generation
    logger.info("=== Stage 7: Generating Reproducibility Manifest & Markdown Report ===")
    json_p, md_p = generate_pipeline_report(
        config=config,
        thresholds=thresholds,
        gate_results=gate_results,
        qc_summary=qc_summary,
        de_df=de_df,
        grn_summary=grn_summary,
        pathway_df=pathway_df,
        reports_dir=config["paths"]["results_reports_dir"],
    )
    logger.info(f"Pipeline completed! Summary Markdown: {md_p} | JSON Manifest: {json_p}")
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the complete scRNA-seq analysis workflow.")
    parser.add_argument("--config", default="configs/default.yaml", help="Path to default.yaml")
    parser.add_argument("--thresholds", default="configs/thresholds.yaml", help="Path to thresholds.yaml")
    args = parser.parse_args()
    sys.exit(run_complete_workflow(args.config, args.thresholds))


if __name__ == "__main__":
    main()
