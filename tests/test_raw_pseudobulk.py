import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from pipeline.execution import aggregate_pseudobulk_counts, save_filtered_raw_counts, load_filtered_raw_counts


class TestRawPseudobulk(unittest.TestCase):
    def setUp(self):
        self.meta = pd.DataFrame({"sample_id": ["A", "A", "B", "C", "D"],
                                  "condition": ["Control", "Control", "Control", "Stimulated", "Stimulated"]},
                                 index=list("abcde"))
        self.raw = sparse.csr_matrix([[1, 4], [2, 3], [4, 6], [5, 5], [8, 2]])

    def aggregate(self, raw=None, meta=None):
        return aggregate_pseudobulk_counts(self.raw if raw is None else raw,
            self.meta if meta is None else meta, "condition", "sample_id", "Control", "Stimulated")

    def test_exact_sample_sums(self):
        counts, meta = self.aggregate()
        np.testing.assert_array_equal(counts, [[3, 7], [4, 6], [5, 5], [8, 2]])
        np.testing.assert_array_equal(meta.n_cells, [2, 1, 1, 1])
        self.assertEqual(int(counts.sum()), int(self.raw.sum()))

    def test_rejects_fractional_counts(self):
        with self.assertRaisesRegex(ValueError, "integer"):
            self.aggregate(raw=self.raw.astype(float) * 0.5)

    def test_rejects_conflicting_sample_labels(self):
        meta = self.meta.copy()
        meta.loc["b", "condition"] = "Stimulated"
        with self.assertRaisesRegex(ValueError, "exactly one condition"):
            self.aggregate(meta=meta)

    def test_rejects_insufficient_replicates(self):
        meta = self.meta.copy()
        meta.loc["e", "sample_id"] = "C"
        with self.assertRaisesRegex(ValueError, "at least two"):
            self.aggregate(meta=meta)

    def test_raw_artifact_alignment_and_consistency(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "raw.npz"
            values = self.raw.toarray()
            log = pd.DataFrame(np.log1p(values / values.sum(axis=1)[:, None] * 10000),
                               index=self.meta.index, columns=["g1", "g2"])
            save_filtered_raw_counts(path, self.raw, log.index, log.columns)
            np.testing.assert_array_equal(load_filtered_raw_counts(path, log, 10000).toarray(), values)
            with self.assertRaisesRegex(ValueError, "identifiers"):
                load_filtered_raw_counts(path, log.iloc[::-1], 10000)
            with self.assertRaisesRegex(ValueError, "do not agree"):
                load_filtered_raw_counts(path, log + 1, 10000)
