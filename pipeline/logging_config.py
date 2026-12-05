"""Centralized logging configuration and structured execution audit trails."""
import json
import logging
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional


def setup_logger(
    module_name: str,
    logs_dir: str = "logs",
    log_filename: str = "pipeline_execution.log",
    level: int = logging.INFO,
) -> logging.Logger:
    """Creates and configures a logger that writes to both console and a log file.

    Args:
        module_name: Name of the pipeline module requesting logging.
        logs_dir: Directory where log files are stored.
        log_filename: Name of the rotating/appending log file.
        level: Logging verbosity level (default: logging.INFO).

    Returns:
        Configured logging.Logger instance.
    """
    Path(logs_dir).mkdir(parents=True, exist_ok=True)
    log_path = Path(logs_dir) / log_filename

    logger = logging.getLogger(module_name)
    logger.setLevel(level)

    # Avoid adding duplicate handlers if called multiple times in one session
    if not logger.handlers:
        formatter = logging.Formatter(
            fmt="%(asctime)s | %(levelname)-8s | %(name)-24s | %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )

        file_handler = logging.FileHandler(log_path, mode="a", encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)

        stream_handler = logging.StreamHandler(sys.stdout)
        stream_handler.setLevel(level)
        stream_handler.setFormatter(formatter)
        logger.addHandler(stream_handler)

    return logger


def record_audit_event(
    stage: str,
    status: str,
    details: Dict[str, Any],
    logs_dir: str = "logs",
    audit_filename: str = "audit_trail.jsonl",
) -> Path:
    """Appends a structured JSON-Lines audit record for reproducibility tracking.

    Args:
        stage: Pipeline stage identifier (e.g., 'module_a_intake', 'gateway_2').
        status: Outcome string ('PASS', 'WARNING', 'FAIL', 'COMPLETED', 'ERROR').
        details: Dictionary of parameters, metrics, file paths, or error messages.
        logs_dir: Directory where audit logs are saved.
        audit_filename: JSONL filename.

    Returns:
        Path to the updated audit trail file.
    """
    Path(logs_dir).mkdir(parents=True, exist_ok=True)
    audit_path = Path(logs_dir) / audit_filename

    event = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "stage": stage,
        "status": status,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "details": details,
    }
    with open(audit_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(event, default=str) + "\n")
    return audit_path


def classify_error(exc: Exception) -> Dict[str, str]:
    """Categorizes an exception into dependency, input, or biological/statistical cause."""
    if isinstance(exc, (ImportError, ModuleNotFoundError)):
        category = "MISSING_DEPENDENCY"
        remedy = (
            "Activate the correct Conda environment (`conda activate scrna_main`) "
            "or install missing packages via `pip install -r requirements.txt`."
        )
    elif isinstance(exc, FileNotFoundError):
        category = "MISSING_INPUT_FILE"
        remedy = (
            "Verify that the file path in `configs/default.yaml` is accurate and "
            "run `python3 scripts/generate_demo_dataset.py` if testing locally."
        )
    elif isinstance(exc, PermissionError):
        category = "FILE_PERMISSION_ERROR"
        remedy = "Check directory read/write permissions using `ls -la` and `chmod u+rw`."
    elif isinstance(exc, ValueError):
        category = "INVALID_DATA_OR_PARAMETER"
        remedy = (
            "Inspect input matrix formatting, metadata columns, or threshold "
            "parameters in `configs/thresholds.yaml`."
        )
    else:
        category = "RUNTIME_EXECUTION_ERROR"
        remedy = "Inspect `logs/pipeline_execution.log` for the full stack trace."

    return {
        "error_type": type(exc).__name__,
        "category": category,
        "message": str(exc),
        "suggested_remedy": remedy,
    }
