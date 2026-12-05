"""Validate Cell Ranger preflight and rejection of a demo CSV fallback."""
import gzip
import json
import tempfile
import unittest
from itertools import islice, product
from pathlib import Path
from unittest.mock import patch
from subprocess import CompletedProcess

import numpy as np
from scipy.io import mmwrite
from scipy.sparse import coo_matrix

from pipeline.cellranger import cellranger_input_identity, read_cellranger_input, validate_cellranger_inputs
from pipeline.execution import run_module_b_upstream_qc, run_module_c_scanpy_analysis
from pipeline.gateways import evaluate_gateway_1_upstream


class TestCellRanger(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.fastq = self.root / "fastqs"
        self.ref = self.root / "ref"
        self.config = {
            "project": {"species": "Homo sapiens"},
            "paths": {"results_qc_dir": str(self.root / "qc")},
            "upstream": {
                "enable_cellranger": True,
                "library_type": "10x_3prime_v3",
                "sample_id": "Sample",
                "fastq_dir": str(self.fastq),
                "transcriptome_ref": str(self.ref),
            },
        }

    def test_missing_inputs_stop_before_count_invocation(self):
        with (patch("pipeline.cellranger.shutil.which", return_value="/cellranger"),
              patch("pipeline.cellranger.subprocess") as command):
            command.run.return_value = CompletedProcess(
                ["cellranger", "--version"], 0, "cellranger 10.1.0", ""
            )
            summary = run_module_b_upstream_qc(self.config, logs_dir=str(self.root / "logs"))
        command.run.assert_called_once()
        self.assertEqual(summary["cellranger_status"], "FAILED")
        self.assertIn("upstream.fastq_dir", summary["errors"][0])
        self.assertIn("upstream.transcriptome_ref", summary["errors"][0])
        self.assertEqual(evaluate_gateway_1_upstream(self.config, {}, summary).status, "FAIL")

    def test_preflight_checks_sample_and_mates_including_laneless_names(self):
        self.fastq.mkdir()
        self.ref.mkdir()
        (self.ref / "reference.json").write_text(json.dumps({"genomes": ["GRCh38"]}))
        for filename in ("fasta/genome.fa", "genes/genes.gtf", "star/Genome"):
            path = self.ref / filename
            path.parent.mkdir(exist_ok=True)
            path.write_text("fixture")
        def write_fastq(name):
            with gzip.open(self.fastq / name, "wt") as handle:
                handle.write("@read\nACGT\n+\nIIII\n")
        write_fastq("Sample_S1_R1_001.fastq.gz")
        write_fastq("Other_S1_R2_001.fastq.gz")
        with self.assertRaisesRegex(ValueError, "Unpaired"):
            validate_cellranger_inputs(self.config, 1)
        write_fastq("Sample_S1_R2_001.fastq.gz")
        _, _, selected, warning = validate_cellranger_inputs(self.config, 1)
        self.assertEqual(len(selected), 2)
        self.assertIsNone(warning)

    def test_raw_mode_cannot_fall_back_to_precomputed_csv(self):
        recorded = {"cellranger_status": "COMPLETED"}
        result = evaluate_gateway_1_upstream(self.config, {}, recorded)
        self.assertEqual(result.status, "FAIL")
        self.assertIn("filtered-feature matrix", result.errors[0])
        with self.assertRaisesRegex(ValueError, "verified Cell Ranger"):
            run_module_c_scanpy_analysis(self.config, {})

    def make_matrix_fixture(self):
        matrix = self.root / "filtered_feature_bc_matrix"
        matrix.mkdir()
        metadata = self.root / "samples.csv"
        metadata.write_text("sample_id,condition,batch\nOther,Control,B\nSample,Stimulated,A\n")
        self.config["paths"].update({
            "metadata_path": str(metadata),
            "counts_matrix_path": str(self.root / "must-not-load.csv"),
            "data_processed_dir": str(self.root / "processed"),
            "results_plots_dir": str(self.root / "plots"),
            "results_tables_dir": str(self.root / "tables"),
        })
        barcodes = ["".join(bases) + "-1" for bases in islice(product("ACGT", repeat=16), 12)]
        features = [(f"ENSG{i + 1:011d}", f"GENE{i + 1}", "Gene Expression")
                    for i in range(6)]
        features.append(("ADT1", "Protein", "Antibody Capture"))
        values = np.random.default_rng(42).integers(1, 30, size=(7, 12), dtype=np.int64)
        values[0, 0] = 16_777_217
        for name, lines in (
            ("barcodes.tsv.gz", barcodes),
            ("features.tsv.gz", ["\t".join(row) for row in features]),
        ):
            with gzip.open(matrix / name, "wt") as handle:
                handle.write("\n".join(lines) + "\n")
        with gzip.open(matrix / "matrix.mtx.gz", "wb") as handle:
            mmwrite(handle, coo_matrix(values), field="integer")
        summary = {
            "cellranger_status": "COMPLETED",
            "cellranger_matrix_dir": str(matrix),
            "cellranger_input": cellranger_input_identity(self.config),
        }
        return summary, values, barcodes

    def test_reads_exact_counts_and_hands_matrix_to_module_c(self):
        summary, values, barcodes = self.make_matrix_fixture()
        counts, features, meta = read_cellranger_input(self.config, summary)
        np.testing.assert_array_equal(counts.toarray(), values[:6, :].T)
        self.assertEqual(list(meta.index), barcodes)
        self.assertEqual(features.iloc[0]["feature_id"], "ENSG00000000001")
        self.assertTrue(meta["sample_id"].eq("Sample").all())
        self.assertTrue(meta["condition"].eq("Stimulated").all())

        limits = {
            "gateway_1_upstream": {"min_matrix_cells": 1, "min_matrix_genes": 1},
            "gateway_2_scanpy_qc": {"min_counts_per_cell": 1, "min_cells_per_gene": 1},
        }
        gate = evaluate_gateway_1_upstream(self.config, limits, summary)
        self.assertEqual(gate.status, "PASS", gate.errors)
        qc, _, filtered_meta, _ = run_module_c_scanpy_analysis(
            self.config, limits, logs_dir=str(self.root / "logs"), upstream_summary=summary
        )
        self.assertEqual(qc["input_source"], "cellranger")
        self.assertEqual(qc["initial_cells"], 12)
        self.assertEqual(qc["initial_genes"], 6)
        self.assertEqual(filtered_meta.loc[barcodes[0], "total_counts"], int(values[:6, 0].sum()))

    def test_rejects_stale_run_and_transposed_mex(self):
        summary, values, _ = self.make_matrix_fixture()
        summary["cellranger_input"]["sample_id"] = "Different"
        with self.assertRaisesRegex(ValueError, "does not match"):
            read_cellranger_input(self.config, summary)
        summary["cellranger_input"] = cellranger_input_identity(self.config)
        matrix = Path(summary["cellranger_matrix_dir"]) / "matrix.mtx.gz"
        with gzip.open(matrix, "wb") as handle:
            mmwrite(handle, coo_matrix(values.T), field="integer")
        with self.assertRaisesRegex(ValueError, "matrix shape"):
            read_cellranger_input(self.config, summary)
