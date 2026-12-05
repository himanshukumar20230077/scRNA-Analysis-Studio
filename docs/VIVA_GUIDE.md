# University Final-Year Project Viva & Demonstration Guide

## Suggested 10-Minute Supervisor Demonstration Sequence

1. **Architecture & Problem Statement (2 mins)**: Open `README.md` and `configs/thresholds.yaml`. Explain how unvalidated single-cell pipelines suffer from low-quality droplets, ambient RNA, and pseudoreplication, and how your 5-Gateway architecture prevents invalid downstream inference.
2. **Automated Testing Verification (2 mins)**: Run `python3 -m unittest discover -s tests -p "test_*.py" -v` live in the terminal to prove that all input validators, quality gates, statistical corrections, and report generators pass automated unit and integration tests.
3. **End-to-End Pipeline Execution (3 mins)**: Run `python3 scripts/run_pipeline_cli.py` and show the real-time structured log output as each stage (Module A through Module F) and Quality Gate (Gateway 1 through Gateway 5) executes.
4. **Interactive Dashboard & Scientific Outputs (3 mins)**: Open `results/reports/pipeline_summary_report.md` and the 8 diagnostic figures in `results/plots/` (or walk through `streamlit run app/dashboard.py`), highlighting how the 6 high-mitochondrial apoptotic cells were automatically filtered out at Gateway 2, how CD4 T, NK, B, and Monocyte clusters separated cleanly, and how Interferon-Alpha/Beta signaling (`ISG15`, `IFIT1`, `STAT1`, `IRF7`) was recovered in both pseudobulk DE and ORA pathway enrichment.
