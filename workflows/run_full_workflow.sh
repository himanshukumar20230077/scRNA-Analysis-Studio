#!/usr/bin/env bash
# ==============================================================================
# Reproducible Batch Execution Wrapper (workflows/run_full_workflow.sh)
# ==============================================================================
set -euo pipefail

echo "[1/4] Inspecting system environment..."
bash scripts/check_system.sh

echo "[2/4] Preparing synthetic PBMC demonstration dataset..."
python3 scripts/generate_demo_dataset.py

echo "[3/4] Running automated unit & integration test suite..."
if python3 -c "import pytest" >/dev/null 2>&1; then
    python3 -m pytest -v tests/
else
    python3 -m unittest discover -s tests -p "test_*.py" -v
fi

echo "[4/4] Running complete end-to-end scRNA-seq pipeline..."
python3 scripts/run_pipeline_cli.py --config configs/default.yaml --thresholds configs/thresholds.yaml

echo "======================================================================"
echo " WORKFLOW COMPLETE!"
echo " - Plots saved in:   results/plots/"
echo " - Tables saved in:  results/tables/"
echo " - Reports saved in: results/reports/"
echo " - Logs saved in:    logs/pipeline_execution.log"
echo "======================================================================"
