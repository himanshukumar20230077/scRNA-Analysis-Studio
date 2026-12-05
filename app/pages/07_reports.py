"""Page 07: Reproducibility Manifest & Final Summary Report Viewer."""
from pathlib import Path
import streamlit as st
from app.components.troubleshooting import render_log_viewer

st.title("07 — Final Reports & Reproducibility Audit Trail")

md_report = Path("results/reports/pipeline_summary_report.md")
json_report = Path("results/reports/pipeline_run_summary.json")

if md_report.exists():
    text = md_report.read_text(encoding="utf-8")
    st.markdown(text)
    st.download_button(
        "Download Markdown Report (`pipeline_summary_report.md`)",
        data=text.encode("utf-8"),
        file_name="pipeline_summary_report.md",
        mime="text/markdown",
    )
else:
    st.info("Run the complete pipeline (`python3 scripts/run_pipeline_cli.py`) to generate the final summary report.")

if json_report.exists():
    j_text = json_report.read_text(encoding="utf-8")
    with st.expander("View Machine-Readable Reproducibility Manifest (`pipeline_run_summary.json`)"):
        st.code(j_text, language="json")
    st.download_button(
        "Download JSON Run Manifest (`pipeline_run_summary.json`)",
        data=j_text.encode("utf-8"),
        file_name="pipeline_run_summary.json",
        mime="application/json",
    )

render_log_viewer()
