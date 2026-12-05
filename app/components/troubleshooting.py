"""Interactive troubleshooting and log inspection widget for Streamlit pages."""
from pathlib import Path
import streamlit as st
from pipeline.logging_config import classify_error


def render_exception_help(exc: Exception) -> None:
    """Formats an exception into beginner-friendly cause and remedy boxes."""
    info = classify_error(exc)
    st.error(f"**{info['category']} ({info['error_type']})**: {info['message']}")
    st.info(f"**Suggested Fix**: {info['suggested_remedy']}")


def render_log_viewer(log_path: str = "logs/pipeline_execution.log", tail_lines: int = 40) -> None:
    """Displays the most recent lines from the pipeline execution log."""
    p = Path(log_path)
    with st.expander("View Recent Pipeline Execution Logs (`logs/pipeline_execution.log`)"):
        if p.exists():
            lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
            st.code("\n".join(lines[-tail_lines:]) or "Log file is empty.", language="text")
        else:
            st.write("No log file created yet.")
