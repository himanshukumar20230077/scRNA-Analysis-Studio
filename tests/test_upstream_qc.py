"""Check Gateway 1 failure handling and the FastQC to MultiQC handoff."""
import random
import shutil
import tempfile
import unittest
from pathlib import Path

from pipeline.execution import run_module_b_upstream_qc
from pipeline.gateways import evaluate_gateway_1_upstream


class TestUpstreamQC(unittest.TestCase):
    def test_gateway_rejects_enabled_upstream_failures(self):
        config = {"upstream": {"enable_fastqc": True, "enable_multiqc": True}}
        summary = {
            "fastqc_status": "FAILED",
            "multiqc_status": "FAILED",
            "errors": ["No FASTQ files found."],
        }

        result = evaluate_gateway_1_upstream(config, {}, summary)

        self.assertEqual(result.status, "FAIL")
        self.assertIn("No FASTQ files found.", result.errors)

    @unittest.skipUnless(shutil.which("fastqc") and shutil.which("multiqc"),
                         "FastQC and MultiQC executables are required")
    def test_fastqc_multiqc_real_reports_and_gateway(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fastq_dir = root / "fastqs"
            fastq_dir.mkdir()
            qc_dir = root / "qc"
            log_dir = str(root / "logs")
            counts = root / "counts.csv"
            counts.write_text("cell,gene\ncell1,1\n", encoding="utf-8")
            rng = random.Random(42)
            for mate in (1, 2):
                path = fastq_dir / f"sample_S1_L001_R{mate}_001.fastq"
                with path.open("w", encoding="ascii") as handle:
                    for index in range(100):
                        bases = "".join(rng.choices("ACGT", k=75))
                        handle.write(f"@read_{index}\n{bases}\n+\n{'I' * 75}\n")

            config = {
                "paths": {"results_qc_dir": str(qc_dir), "counts_matrix_path": str(counts)},
                "upstream": {
                    "enable_fastqc": True,
                    "enable_multiqc": True,
                    "fastq_dir": str(fastq_dir),
                    "localcores": 1,
                },
            }
            limits = {"gateway_1_upstream": {"min_matrix_cells": 1, "min_matrix_genes": 1}}
            summary = run_module_b_upstream_qc(config, logs_dir=log_dir, thresholds=limits)

            self.assertEqual(summary["errors"], [])
            self.assertEqual(summary["fastqc_status"], "COMPLETED")
            self.assertEqual(summary["multiqc_status"], "COMPLETED")
            self.assertTrue(summary["tool_versions"]["fastqc"])
            self.assertTrue(summary["tool_versions"]["multiqc"])
            self.assertEqual(len(summary["outputs"]["fastqc"]), 4)
            self.assertEqual(len(summary["outputs"]["multiqc"]), 2)
            for output in summary["outputs"]["fastqc"] + summary["outputs"]["multiqc"]:
                self.assertGreater(Path(output).stat().st_size, 0)

            gate = evaluate_gateway_1_upstream(config, limits, summary)
            self.assertIn(gate.status, {"PASS", "WARNING"})

            config["upstream"]["enable_fastqc"] = False
            config["upstream"]["fastq_dir"] = str(root / "not-provided")
            report_only = run_module_b_upstream_qc(config, logs_dir=log_dir, thresholds=limits)
            self.assertEqual(report_only["multiqc_status"], "COMPLETED", report_only["errors"])
            self.assertIn(evaluate_gateway_1_upstream(config, limits, report_only).status,
                          {"PASS", "WARNING"})
