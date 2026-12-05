"""Renders PASS / WARNING / FAIL quality-gate status cards in Streamlit."""
from typing import Any, Dict
import streamlit as st


def render_gate_badge(gate_result: Dict[str, Any]) -> None:
    """Displays a colored status indicator and detailed messages for a Quality Gate."""
    if not gate_result:
        st.info("Quality gate has not been evaluated in this session yet.")
        return

    status = gate_result.get("status", "UNKNOWN").upper()
    stage = gate_result.get("stage", "gateway")
    messages = gate_result.get("messages", [])
    warnings = gate_result.get("warnings", [])
    errors = gate_result.get("errors", [])
    metrics = gate_result.get("metrics", {})

    if status == "PASS":
        st.success(f"**[{status}] Quality Gate `{stage}` Passed**")
    elif status == "WARNING":
        st.warning(f"**[{status}] Quality Gate `{stage}` Passed with Warnings**")
    elif status == "FAIL":
        st.error(f"**[{status}] Quality Gate `{stage}` Failed — Downstream Execution Blocked**")
    else:
        st.info(f"**[{status}] Quality Gate `{stage}`**")

    for m in messages:
        st.write(f"- **Check**: {m}")
    for w in warnings:
        st.warning(f"Warning: {w}")
    for e in errors:
        st.error(f"Critical Error: {e}")

    if metrics:
        with st.expander("View Gate Metrics & Diagnostic Numbers"):
            st.json(metrics)
