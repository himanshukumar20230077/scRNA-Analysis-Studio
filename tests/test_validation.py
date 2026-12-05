"""Unit tests for Module A configuration loading, FASTQ pairing, and matrix/metadata validation."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from pipeline.validation import (
    load_yaml_config,
    validate_expression_and_metadata,
    validate_fastq_directory,
)


class TestValidationModule(unittest.TestCase):
    def test_load_yaml_config_valid_and_missing(self) -> None:
        cfg = load_yaml_config("configs/default.yaml")
        self.assertIn("project", cfg)
        self.assertIn("scanpy_analysis", cfg)
        with self.assertRaises(FileNotFoundError):
            load_yaml_config("configs/nonexistent_file.yaml")

    def test_fastq_validation_paired_and_unpaired(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir)
            r1 = p / "PBMC_S1_L001_R1_001.fastq.gz"
            r2 = p / "PBMC_S1_L001_R2_001.fastq.gz"
            r1.write_bytes(b"A" * 250)
            r2.write_bytes(b"T" * 250)

            res_ok = validate_fastq_directory(tmpdir, min_size_bytes=100)
            self.assertEqual(res_ok.status, "PASS")
            self.assertEqual(res_ok.metrics["paired_lanes"], 1)

            # Remove R2 to trigger unpaired FAIL
            r2.unlink()
            res_fail = validate_fastq_directory(tmpdir, min_size_bytes=100)
            self.assertEqual(res_fail.status, "FAIL")
            self.assertTrue(any("Missing R2" in e for e in res_fail.errors))

    def test_expression_and_metadata_validation_checks(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir)
            counts_p = p / "counts.csv"
            meta_p = p / "meta.csv"

            df_counts = pd.DataFrame(
                {"CD3D": [5, 0, 12], "MT-CO1": [1, 2, 1]},
                index=["C1", "C2", "C3"],
            )
            df_meta = pd.DataFrame({
                "cell_id": ["C1", "C2", "C3"],
                "sample_id": ["S1", "S1", "S2"],
                "condition": ["Control", "Control", "Stimulated"],
            })
            df_counts.to_csv(counts_p)
            df_meta.to_csv(meta_p, index=False)

            res = validate_expression_and_metadata(str(counts_p), str(meta_p), expected_species="Homo sapiens")
            self.assertEqual(res.status, "PASS")
            self.assertEqual(res.metrics["n_cells"], 3)

            # Test negative count rejection
            df_neg = df_counts.copy()
            df_neg.iloc[0, 0] = -5
            df_neg.to_csv(counts_p)
            res_neg = validate_expression_and_metadata(str(counts_p), str(meta_p))
            self.assertEqual(res_neg.status, "FAIL")
            self.assertTrue(any("negative" in e.lower() for e in res_neg.errors))

            # Test missing metadata column rejection
            df_counts.to_csv(counts_p)
            df_bad_meta = pd.DataFrame({"cell_id": ["C1", "C2", "C3"], "sample_id": ["S1", "S1", "S2"]})
            df_bad_meta.to_csv(meta_p, index=False)
            res_meta = validate_expression_and_metadata(str(counts_p), str(meta_p))
            self.assertEqual(res_meta.status, "FAIL")
            self.assertTrue(any("condition" in e for e in res_meta.errors))


if __name__ == "__main__":
    unittest.main()
