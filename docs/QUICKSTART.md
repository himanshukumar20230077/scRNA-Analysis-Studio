# Concise Launch & Verification Guide

Follow these 8 steps in order to extract, configure, test, and run the project:

1. **Extract the Archive**:
   ```bash
   unzip scrna-framework-complete.zip
   cd scrna-framework
   ```
2. **Inspect Your System Hardware**:
   ```bash
   bash scripts/check_system.sh
   ```
3. **Create and Activate the Main Conda Environment**:
   ```bash
   conda env create -f environments/env_main.yml
   conda activate scrna_main
   ```
4. **Generate the Offline Beginner Demonstration Dataset**:
   ```bash
   python3 scripts/generate_demo_dataset.py
   ```
5. **Run the Automated Test Suite**:
   ```bash
   pytest -v tests/
   # Or using built-in Python unittest:
   python3 -m unittest discover -s tests -p "test_*.py" -v
   ```
6. **Execute the End-to-End Command-Line Workflow**:
   ```bash
   python3 scripts/run_pipeline_cli.py
   ```
7. **Launch the Interactive Streamlit Dashboard**:
   ```bash
   streamlit run app/dashboard.py
   ```
8. **Inspect Generated Outputs**:
   - **Plots (`.png`)**: `results/plots/` (`01_qc_metrics_violin.png` through `08_pathway_enrichment_barplot.png`)
   - **Tables (`.csv`)**: `results/tables/` (HVGs, cluster markers, DE table, GRN adjacencies, AUCell scores, pathway ORA)
   - **Reports (`.md` & `.json`)**: `results/reports/pipeline_summary_report.md` and `pipeline_run_summary.json`
   - **Logs**: `logs/pipeline_execution.log` and `logs/audit_trail.jsonl`
