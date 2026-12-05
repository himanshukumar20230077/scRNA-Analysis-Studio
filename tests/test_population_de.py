import unittest
import numpy as np
import pandas as pd
from scipy import sparse
from pipeline.execution import run_population_de, benjamini_hochberg_fdr

class TestPopulationDE(unittest.TestCase):
    def setUp(self):
        self.meta = pd.DataFrame({"sample_id": list("ABCDEF")*2,
            "condition": ["Control"]*3+["Stimulated"]*3+["Control"]*3+["Stimulated"]*3,
            "cluster": ["0"]*6+["1"]*6}, index=[f"c{i}" for i in range(12)])
        self.raw = sparse.csr_matrix([[1,9],[2,8],[3,7],[8,2],[9,1],[7,3]]*2)
        self.cfg = {"population_column":"cluster", "min_cells_per_sample_population":1,
                    "min_samples_per_condition_population":3}
    def test_population_effects_and_global_fdr(self):
        results,status = run_population_de(self.raw,self.meta,["a","b"],self.cfg)
        self.assertEqual(len(results),4)
        self.assertTrue((results.loc[results.gene.eq("a"),"log2fc"] > 0).all())
        self.assertTrue((status.status == "TESTED").all())
        np.testing.assert_allclose(results.padj_global,benjamini_hochberg_fdr(results.pval.to_numpy()))
    def test_skips_missing_replicate(self):
        results,status = run_population_de(self.raw[:-1],self.meta.iloc[:-1],["a","b"],self.cfg)
        self.assertEqual(set(results.population),{"0"})
        self.assertEqual(status.set_index("population").loc["1","status"],"SKIPPED_INSUFFICIENT_SAMPLES")
    def test_all_populations_skipped(self):
        cfg = dict(self.cfg,min_cells_per_sample_population=2)
        results,status = run_population_de(self.raw,self.meta,["a","b"],cfg)
        self.assertTrue(results.empty)
        self.assertTrue((status.status == "SKIPPED_INSUFFICIENT_SAMPLES").all())
    def test_missing_population_labels_rejected(self):
        meta = self.meta.copy(); meta.loc["c0","cluster"] = None
        with self.assertRaisesRegex(ValueError,"Population labels"):
            run_population_de(self.raw,meta,["a","b"],self.cfg)
