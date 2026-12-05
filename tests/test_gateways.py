"""Unit tests for Automated Quality Gateways 1 through 5."""
import unittest
import pandas as pd
from pipeline.gateways import (
    evaluate_gateway_2_scanpy_qc,
    evaluate_gateway_3_de,
    evaluate_gateway_4_pyscenic,
    evaluate_gateway_5_pathway,
)
from pipeline.validation import load_yaml_config


class TestQualityGateways(unittest.TestCase):
    def setUp(self) -> None:
        self.config = load_yaml_config("configs/default.yaml")
        self.thresholds = load_yaml_config("configs/thresholds.yaml")

    def test_gateway_2_blocks_low_cell_retention(self) -> None:
        bad_qc = {
            "initial_cells": 100,
            "retained_cells": 8,  # Below min_retained_cells_pass (30)
            "retained_genes": 40,
            "matrix_is_finite": True,
            "has_pca": True,
            "has_embedding": True,
            "has_clusters": True,
        }
        res = evaluate_gateway_2_scanpy_qc(bad_qc, self.thresholds)
        self.assertEqual(res.status, "FAIL")

    def test_gateway_3_blocks_pseudoreplication_single_replicate(self) -> None:
        # Only 1 biological sample per condition -> must FAIL pseudoreplication gate
        meta_single_rep = pd.DataFrame({
            "sample_id": ["S1"] * 15 + ["S2"] * 15,
            "condition": ["Control"] * 15 + ["Stimulated"] * 15,
        })
        de_dummy = pd.DataFrame({
            "gene": ["ISG15", "STAT1"],
            "log2fc": [2.5, 1.8],
            "pval": [0.001, 0.002],
            "padj": [0.002, 0.004],
        })
        res = evaluate_gateway_3_de(de_dummy, meta_single_rep, self.config, self.thresholds)
        self.assertEqual(res.status, "FAIL")
        self.assertTrue(any("Pseudoreplication" in e for e in res.errors))

    def test_gateway_4_warns_when_using_coexpression_fallback(self) -> None:
        grn_sum = {
            "execution_mode": "coexpression_aucell_demo",
            "status": "COMPLETED",
            "regulon_sizes": {f"R{i}": 4 for i in range(6)},
            "n_tfs_evaluated": 6,
            "n_regulons_scored": 6,
            "auc_matrix_shape": [114, 6],
        }
        res = evaluate_gateway_4_pyscenic(grn_sum, self.thresholds)
        self.assertEqual(res.status, "WARNING")
        self.assertTrue(any("cisTarget" in w for w in res.warnings))

    def test_gateway_5_validates_pathway_results(self) -> None:
        pw_df = pd.DataFrame({
            "pathway": ["Interferon_Alpha_Beta_Signaling"],
            "direction": ["up"],
            "query_size": [10],
            "overlap_count": [8],
            "pathway_size": [11],
            "odds_ratio": [45.0],
            "pval": [1e-6],
            "padj": [6e-6],
        })
        pw_sum = {"status":"COMPLETED", "n_query_genes":10, "n_up_query":10, "n_down_query":0,
                  "n_background_genes":66, "n_ranked_genes":66, "n_pathways_tested":1,
                  "ora_method":"directional_fisher_bh_across_directions", "gsea_status":"COMPLETED",
                  "gsea_method":"gseapy_prerank_permutation", "n_gsea_pathways":1,
                  "activity_method":"decoupler_zscore", "activity_shape":[114,1], "n_cells":114,
                  "n_activity_pathways":1, "resource":{"sha256":"example"}, "gseapy_version":"1.3.2",
                  "decoupler_version":"2.2.0", "pathway_fdr":0.1}
        res = evaluate_gateway_5_pathway(pw_df, pw_sum, self.thresholds)
        self.assertEqual(res.status, "PASS")


if __name__ == "__main__":
    unittest.main()
