"""Module A: Data intake, file format, FASTQ pairing, and metadata validation."""
import gzip
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
import yaml


@dataclass
class ValidationResult:
    """Structured container for validation checks."""
    status: str  # "PASS", "WARNING", or "FAIL"
    stage: str
    messages: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    metrics: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "status": self.status,
            "stage": self.stage,
            "messages": self.messages,
            "warnings": self.warnings,
            "errors": self.errors,
            "metrics": self.metrics,
        }


def load_yaml_config(config_path: str) -> Dict[str, Any]:
    """Safely loads and validates a YAML configuration file."""
    p = Path(config_path)
    if not p.exists():
        raise FileNotFoundError(f"Configuration file not found: {config_path}")
    if p.stat().st_size == 0:
        raise ValueError(f"Configuration file is empty: {config_path}")
    with open(p, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        raise ValueError(f"Configuration file must parse to a YAML dictionary: {config_path}")
    return data


def validate_fastq_directory(
    fastq_dir: str,
    min_size_bytes: int = 100,
) -> ValidationResult:
    """Validates 10x Genomics FASTQ naming conventions and R1/R2 read pairing.

    10x Cell Ranger expects: <SampleName>_S<SampleNumber>_L00<Lane>_<R1|R2>_001.fastq.gz
    """
    res = ValidationResult(status="PASS", stage="fastq_validation")
    p = Path(fastq_dir)
    if not p.exists() or not p.is_dir():
        res.status = "FAIL"
        res.errors.append(f"FASTQ directory does not exist: {fastq_dir}")
        return res

    fastq_files = sorted(
        [f for f in p.iterdir() if f.is_file() and f.name.endswith((".fastq", ".fastq.gz", ".fq.gz"))]
    )
    if not fastq_files:
        res.status = "FAIL"
        res.errors.append(f"No FASTQ files (.fastq, .fastq.gz, .fq.gz) found in {fastq_dir}")
        return res

    pattern = re.compile(r"^(.+)_S(\d+)_L(\d{3})_(R1|R2|I1|I2)_001\.f(?:ast)?q(?:\.gz)?$")
    r1_keys = set()
    r2_keys = set()

    for fq in fastq_files:
        sz = fq.stat().st_size
        if sz < min_size_bytes:
            res.status = "FAIL"
            res.errors.append(
                f"FASTQ file {fq.name} is empty or smaller than {min_size_bytes} bytes ({sz} B)."
            )
        m = pattern.match(fq.name)
        if not m:
            res.warnings.append(
                f"File '{fq.name}' does not match strict 10x Cell Ranger naming "
                "(<Sample>_S1_L001_R1_001.fastq.gz). FastQC can still run, but Cell Ranger will reject it."
            )
        else:
            sample, s_num, lane, read_type = m.groups()
            key = f"{sample}_S{s_num}_L{lane}"
            if read_type == "R1":
                r1_keys.add(key)
            elif read_type == "R2":
                r2_keys.add(key)

    if r1_keys or r2_keys:
        missing_r2 = r1_keys - r2_keys
        missing_r1 = r2_keys - r1_keys
        if missing_r2 or missing_r1:
            res.status = "FAIL"
            if missing_r2:
                res.errors.append(f"Missing R2 mate files for lane keys: {sorted(missing_r2)}")
            if missing_r1:
                res.errors.append(f"Missing R1 mate files for lane keys: {sorted(missing_r1)}")
        else:
            res.messages.append(f"Verified {len(r1_keys)} matched R1/R2 10x FASTQ read pair(s).")

    if res.status == "PASS" and res.warnings:
        res.status = "WARNING"

    res.metrics["total_fastq_files"] = len(fastq_files)
    res.metrics["paired_lanes"] = len(r1_keys & r2_keys)
    return res


def validate_expression_and_metadata(
    counts_path: str,
    metadata_path: str,
    expected_species: str = "Homo sapiens",
    required_meta_cols: Tuple[str, ...] = ("cell_id", "sample_id", "condition"),
) -> ValidationResult:
    """Validates gene-by-cell or cell-by-gene expression matrix and cell metadata table."""
    res = ValidationResult(status="PASS", stage="module_a_data_intake")

    c_path = Path(counts_path)
    m_path = Path(metadata_path)

    if not c_path.exists():
        res.status = "FAIL"
        res.errors.append(
            f"Expression matrix file not found at '{counts_path}'. "
            "Run `python3 scripts/generate_demo_dataset.py` or update `configs/default.yaml`."
        )
        return res

    if not m_path.exists():
        res.status = "FAIL"
        res.errors.append(
            f"Metadata file not found at '{metadata_path}'. "
            "Every scRNA-seq study requires a metadata table linking cells to samples and conditions."
        )
        return res

    if c_path.stat().st_size == 0:
        res.status = "FAIL"
        res.errors.append(f"Expression matrix file is empty (0 bytes): {counts_path}")
        return res

    if m_path.stat().st_size == 0:
        res.status = "FAIL"
        res.errors.append(f"Metadata file is empty (0 bytes): {metadata_path}")
        return res

    supported_exts = (".csv", ".tsv", ".txt", ".h5ad", ".mtx", ".gz")
    if not any( str(c_path).endswith(ext) for ext in supported_exts ):
        res.status = "FAIL"
        res.errors.append(
            f"Unsupported expression file format '{c_path.suffix}'. Supported: {supported_exts}"
        )
        return res

    try:
        sep = "\t" if str(c_path).endswith(".tsv") else ","
        counts_df = pd.read_csv(c_path, sep=sep, index_col=0, dtype={0:str})
    except Exception as exc:
        res.status = "FAIL"
        res.errors.append(f"Failed to parse expression matrix '{counts_path}': {exc}")
        return res

    try:
        m_sep = "\t" if str(m_path).endswith(".tsv") else ","
        meta_df = pd.read_csv(m_path, sep=m_sep, dtype={"cell_id":str,"sample_id":str,"condition":str,"donor_id":str})
    except Exception as exc:
        res.status = "FAIL"
        res.errors.append(f"Failed to parse metadata table '{metadata_path}': {exc}")
        return res

    # Verify required metadata columns
    missing_cols = [c for c in required_meta_cols if c not in meta_df.columns]
    if missing_cols:
        res.status = "FAIL"
        res.errors.append(
            f"Metadata table is missing required columns: {missing_cols}. "
            f"Found columns: {list(meta_df.columns)}"
        )
        return res

    # Check for duplicate cell IDs in metadata
    if meta_df["cell_id"].duplicated().any():
        res.status = "FAIL"
        res.errors.append("Metadata table contains duplicate 'cell_id' entries.")
        return res

    meta_df = meta_df.set_index("cell_id")

    # Determine orientation (cells x genes vs genes x cells)
    if set(counts_df.index) == set(meta_df.index):
        orientation = "cells_by_genes"
    elif set(counts_df.columns) == set(meta_df.index):
        orientation = "genes_by_cells"
        counts_df = counts_df.T
        res.messages.append("Detected genes-by-cells matrix orientation; transposed to cells-by-genes.")
    else:
        overlap_rows = len(set(counts_df.index) & set(meta_df.index))
        overlap_cols = len(set(counts_df.columns) & set(meta_df.index))
        res.status = "FAIL"
        res.errors.append(
            f"Cell IDs in expression matrix do not match metadata 'cell_id'. "
            f"(Row overlap={overlap_rows}, Column overlap={overlap_cols}, Metadata cells={len(meta_df)})."
        )
        return res

    # Numeric & finiteness checks
    numeric_vals = counts_df.to_numpy(dtype=float, na_value=np.nan)
    if np.isnan(numeric_vals).any() or np.isinf(numeric_vals).any():
        res.status = "FAIL"
        res.errors.append("Expression matrix contains NaN or infinite values.")
        return res

    if (numeric_vals < 0).any():
        res.status = "FAIL"
        res.errors.append("Raw count matrix contains negative numbers; counts must be non-negative.")
        return res

    # Check species vs mitochondrial gene naming convention
    genes = [str(g) for g in counts_df.columns]
    has_human_mt = any(g.startswith("MT-") for g in genes)
    has_mouse_mt = any(g.startswith("mt-") for g in genes)

    if expected_species.lower() in ("homo sapiens", "human") and has_mouse_mt and not has_human_mt:
        res.warnings.append(
            "Species is set to 'Homo sapiens', but lowercase 'mt-' mitochondrial genes were detected "
            "(typical of Mus musculus). Verify species configuration."
        )
    elif expected_species.lower() in ("mus musculus", "mouse") and has_human_mt and not has_mouse_mt:
        res.warnings.append(
            "Species is set to 'Mus musculus', but uppercase 'MT-' mitochondrial genes were detected "
            "(typical of Homo sapiens). Verify species configuration."
        )

    n_cells, n_genes = counts_df.shape
    n_samples = meta_df["sample_id"].nunique()
    n_conditions = meta_df["condition"].nunique()

    res.metrics.update({
        "orientation_detected": orientation,
        "n_cells": int(n_cells),
        "n_genes": int(n_genes),
        "n_samples": int(n_samples),
        "n_conditions": int(n_conditions),
        "conditions": sorted(meta_df["condition"].unique().tolist()),
        "samples": sorted(meta_df["sample_id"].unique().tolist()),
        "has_human_mt_genes": has_human_mt,
        "has_mouse_mt_genes": has_mouse_mt,
    })
    res.messages.append(
        f"Validated {n_cells} cells x {n_genes} genes across {n_samples} biological samples "
        f"and {n_conditions} condition(s)."
    )

    if res.status == "PASS" and res.warnings:
        res.status = "WARNING"

    return res
