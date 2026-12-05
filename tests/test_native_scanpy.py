"""Exercise Module C through the actual Scanpy backend and check its AnnData output."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from pipeline.execution import run_module_c_scanpy_analysis
from pipeline.validation import load_yaml_config
from scripts.generate_demo_dataset import build_demo_dataset


@unittest.skipUnless(importlib.util.find_spec("scanpy"), "Scanpy is not installed")
class TestNativeScanpy(unittest.TestCase):
    def test_module_c_native_pipeline_preserves_filtered_umi_counts(self):
        import scanpy

        root = Path(__file__).resolve().parents[1]
        config = load_yaml_config(str(root / "configs" / "default.yaml"))
        limits = load_yaml_config(str(root / "configs" / "thresholds.yaml"))
        config["project"]["execution_backend"] = "native_scanpy"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            counts_path = tmp_dir / "counts.csv"
            metadata_path = tmp_dir / "metadata.csv"
            build_demo_dataset(str(counts_path), str(metadata_path))
            config["paths"].update({
                "counts_matrix_path": str(counts_path),
                "metadata_path": str(metadata_path),
                "data_processed_dir": str(tmp_dir / "processed"),
                "results_plots_dir": str(tmp_dir / "plots"),
                "results_tables_dir": str(tmp_dir / "tables"),
            })
            summary, log_counts, metadata, markers = run_module_c_scanpy_analysis(
                config, limits, logs_dir=str(tmp_dir / "logs")
            )
            self.assertEqual(summary["execution_backend"], "native_scanpy")
            self.assertTrue(summary["scanpy_version"])
            self.assertEqual(log_counts.shape, (114, 66))
            self.assertEqual(list(metadata.index), list(log_counts.index))
            self.assertTrue(np.isfinite(metadata[["UMAP1", "UMAP2"]].to_numpy()).all())
            self.assertGreater(metadata["cluster"].nunique(), 1)
            self.assertFalse(markers.empty)

            result = scanpy.read_h5ad(tmp_dir / "processed" / "scanpy_processed.h5ad")
            raw = pd.read_csv(counts_path, index_col=0)
            expected = raw.loc[result.obs_names, result.var_names].to_numpy()
            np.testing.assert_array_equal(result.layers["counts"], expected)
            np.testing.assert_allclose(np.expm1(result.X).sum(axis=1), 10000, rtol=1e-6)
            self.assertIn("connectivities", result.obsp)
            self.assertIn("X_pca", result.obsm)
            self.assertIn("X_umap", result.obsm)
