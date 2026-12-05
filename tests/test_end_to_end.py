"""End-to-end integration test verifying dataset generation, CLI execution, plots, tables, and reports."""
import unittest
import importlib.util
from pathlib import Path
import pandas as pd
from pipeline.logging_config import classify_error
from scripts.generate_demo_dataset import build_demo_dataset
from scripts.run_pipeline_cli import run_complete_workflow


class TestEndToEndPipeline(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("gseapy") and importlib.util.find_spec("decoupler"), "Actual Module F dependencies are not installed")
    def test_full_pipeline_execution_and_outputs(self) -> None:
        build_demo_dataset()
        from tempfile import TemporaryDirectory
        import yaml

        cfg = yaml.safe_load(
            Path("configs/default.yaml").read_text()
        )

        # Keep synthetic regression testing independent
        # of the production pySCENIC configuration.
        cfg["grn_pyscenic"]["enable_external_pyscenic"] = False

        with TemporaryDirectory() as temp_dir:
            test_config = Path(temp_dir) / "demo_test.yaml"
            test_config.write_text(yaml.safe_dump(cfg))

            exit_code = run_complete_workflow(
                config_path=str(test_config),
                thresholds_path="configs/thresholds.yaml",
            )
        self.assertEqual(exit_code, 0)

        # Verify all 8 plots exist and are non-empty
        expected_plots = [
            "01_qc_metrics_violin.png",
            "02_qc_counts_vs_genes_scatter.png",
            "03_highly_variable_genes.png",
            "04_umap_clusters_and_annotations.png",
            "05_cluster_markers_heatmap.png",
            "06_differential_expression_volcano.png",
            "07_regulon_activity_heatmap.png",
            "08_pathway_enrichment_barplot.png",
            "09_pathway_activity_heatmap.png",
            "10_pathway_gsea_nes.png",
        ]
        for plot_name in expected_plots:
            p = Path("results/plots") / plot_name
            self.assertTrue(p.exists(), f"Missing plot: {p}")
            self.assertGreater(p.stat().st_size, 1000, f"Plot file too small: {p}")

        # Verify key output tables
        de_df = pd.read_csv("results/tables/differential_expression_results.csv")
        self.assertGreater(len(de_df), 50)
        self.assertIn("pseudobulk_t_statistic", de_df)
        for name in ("pathway_enrichment_gsea.csv", "pathway_activity_scores.csv", "pathway_run_summary.json"):
            self.assertTrue((Path("results/tables") / name).is_file())
        raw = pd.read_csv("data/processed/demo_synthetic_counts.csv", index_col=0)
        meta = pd.read_csv("data/processed/processed_cell_metadata.csv", index_col=0)
        actual = pd.read_csv("results/tables/pseudobulk_raw_counts.csv", index_col=0)
        expected = raw.loc[meta.index, actual.columns].groupby(meta["sample_id"]).sum()
        pd.testing.assert_frame_equal(actual.sort_index(), expected.sort_index(), check_names=False)
        cpm = pd.read_csv("results/tables/pseudobulk_cpm.csv", index_col=0)
        self.assertTrue(((cpm.sum(axis=1) - 1e6).abs() < 1e-5).all())
        self.assertTrue((de_df.pval == de_df.pseudobulk_pval).all())
        self.assertEqual(set(de_df.de_method), {"exploratory_pseudobulk_log2cpm_welch"})
        # Verify interferon genes are top upregulated in Stimulated vs Control
        top_genes = set(de_df.head(12)["gene"].tolist())
        self.assertTrue(len(top_genes & {"ISG15", "IFI6", "IFIT1", "STAT1", "IRF7"}) >= 3)

        # Verify reports and logs
        self.assertTrue(Path("results/reports/pipeline_summary_report.md").exists())
        self.assertTrue(Path("results/reports/pipeline_run_summary.json").exists())
        self.assertTrue(Path("logs/pipeline_execution.log").exists())
        self.assertTrue(Path("logs/audit_trail.jsonl").exists())

    def test_error_classifier(self) -> None:
        info = classify_error(FileNotFoundError("Missing file xyz.csv"))
        self.assertEqual(info["category"], "MISSING_INPUT_FILE")


if __name__ == "__main__":
    unittest.main()
