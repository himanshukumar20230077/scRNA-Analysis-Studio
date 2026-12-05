import unittest
import numpy as np
import pandas as pd
from scipy import sparse, stats
from pipeline.execution import (donor_sample_map, paired_samples, aggregate_pseudobulk_counts,
                                exploratory_pvalue, run_population_de)

class TestPairedDE(unittest.TestCase):
    def setUp(self):
        self.meta = pd.DataFrame({"sample_id":list("ABCDEF"), "condition":["Control"]*3+["Stimulated"]*3,
                                  "donor_id":["d3","d1","d2","d2","d3","d1"], "cluster":["0"]*6})
        self.raw = sparse.csr_matrix([[10,90],[20,80],[30,70],[60,40],[25,75],[45,55]])
        self.cfg = {"experimental_design":"paired", "min_cells_per_sample_population":1,
                    "min_samples_per_condition_population":3}
    def test_explicit_donor_alignment(self):
        _,sm = aggregate_pseudobulk_counts(self.raw,self.meta,"condition","sample_id","Control","Stimulated")
        r,t,_,n = paired_samples(sm,donor_sample_map(self.meta,self.cfg),self.cfg,3)
        self.assertEqual((r,t,n),(["B","C","A"],["F","D","E"],3))
    def test_matches_scipy_paired(self):
        a,b = np.array([45,60,25]),np.array([20,30,10])
        self.assertAlmostEqual(exploratory_pvalue(a,b,True),stats.ttest_rel(np.log2(a+1),np.log2(b+1)).pvalue)
    def test_rejects_missing_or_duplicate_donor(self):
        with self.assertRaisesRegex(ValueError,"donor"):
            donor_sample_map(self.meta.drop(columns="donor_id"),self.cfg)
        m=self.meta.copy();m.loc[0,"donor_id"]="d1"
        with self.assertRaisesRegex(ValueError,"Multiple samples"):
            donor_sample_map(m,self.cfg)
    def test_rejects_incomplete_overall_pairs(self):
        m=self.meta.iloc[:-1]; _,sm=aggregate_pseudobulk_counts(self.raw[:-1],m,"condition","sample_id","Control","Stimulated")
        with self.assertRaisesRegex(ValueError,"incomplete pairs"):
            paired_samples(sm,donor_sample_map(m,self.cfg),self.cfg,3)
    def test_population_drops_incomplete_pairs(self):
        m=self.meta.copy();m.loc[5,"cluster"]="1"
        cfg=dict(self.cfg,min_samples_per_condition_population=2)
        result,status=run_population_de(self.raw,m,["a","b"],cfg)
        self.assertEqual(set(result.population),{"0"})
        s=status.set_index("population").loc["0"]
        self.assertEqual((s.n_donor_pairs,s.n_cells_used,s.n_cells_excluded),(2,4,1))
        self.assertTrue(result.de_method.str.endswith("paired_t").all())
