#!/usr/bin/env python3
"""Generates a biologically structured synthetic PBMC single-cell count matrix and metadata table.

Why this script exists:
- Allows immediate offline verification of every pipeline module, statistical test,
  quality gate, and visualization on any computer (even with 4 GB RAM and no internet).
- Models 120 single cells across 6 independent biological samples (3 Control donors,
  3 Interferon-Stimulated donors) and 4 canonical immune lineages (CD4 T, NK/CD8 T,
  B cells, and CD14+ Monocytes), plus 4 intentional low-quality/high-MT cells to verify
  that Module C and Gateway 2 accurately detect and filter out compromised droplets.
"""
from pathlib import Path
import numpy as np
import pandas as pd


def build_demo_dataset(
    out_counts_path: str = "data/processed/demo_synthetic_counts.csv",
    out_meta_path: str = "data/processed/demo_metadata.csv",
    seed: int = 42,
) -> None:
    rng = np.random.default_rng(seed)

    genes = [
        # T cell markers & TFs
        "CD3D", "CD3E", "CD3G", "CD2", "IL7R", "CCR7", "LCK", "ZAP70", "TCF7", "LEF1",
        # Cytotoxic NK / CD8 markers & TFs
        "GNLY", "NKG7", "GZMB", "GZMA", "PRF1", "KLRD1", "FGFBP2", "CST7", "IFNG", "TBX21",
        # B cell markers & TFs
        "MS4A1", "CD79A", "CD79B", "CD19", "HLA-DRA", "HLA-DRB1", "CD74", "BANK1", "PAX5", "SPIB",
        # Myeloid / Monocyte markers & TFs
        "LYZ", "S100A8", "S100A9", "CD14", "LGALS3", "FCGR3A", "MS4A7", "CST3", "SPI1", "CEBPB",
        # Interferon-stimulated response genes (upregulated in Stimulated condition)
        "ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF7", "IRF1", "CXCL10", "RSAD2",
        # Housekeeping & Ribosomal genes
        "ACTB", "GAPDH", "B2M", "EEF1A1", "RPS12", "RPL13", "RPS18", "RPLP0", "RPS6",
        # Mitochondrial genes (for QC filtering)
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ND1", "MT-ND2",
    ]

    samples = [
        ("CTRL_Donor1", "Control", "Batch1"),
        ("CTRL_Donor2", "Control", "Batch1"),
        ("CTRL_Donor3", "Control", "Batch2"),
        ("STIM_Donor1", "Stimulated", "Batch1"),
        ("STIM_Donor2", "Stimulated", "Batch1"),
        ("STIM_Donor3", "Stimulated", "Batch2"),
    ]
    lineages = ["CD4_T_Cell", "NK_Cytotoxic", "B_Cell", "CD14_Monocyte"]

    cell_records = []
    count_rows = []
    cell_counter = 1

    # Generate 116 high-quality biological cells + 4 low-quality high-MT cells = 120 cells
    for sample_id, condition, batch in samples:
        # Sample-specific random biological effect for realistic replicate variance
        donor_ifn_multiplier = rng.uniform(0.85, 1.20)
        for lin_idx, lineage in enumerate(lineages):
            n_cells_grp = 5 if lin_idx < 3 else 4  # 19 healthy cells per donor (114 total)
            for _ in range(n_cells_grp):
                cid = f"CELL_{cell_counter:03d}"
                cell_counter += 1
                base_lambdas = np.full(len(genes), 0.35, dtype=float)

                # Lineage-specific marker expression
                if lineage == "CD4_T_Cell":
                    base_lambdas[0:10] = rng.uniform(8.0, 16.0, size=10)
                elif lineage == "NK_Cytotoxic":
                    base_lambdas[10:20] = rng.uniform(8.0, 16.0, size=10)
                elif lineage == "B_Cell":
                    base_lambdas[20:30] = rng.uniform(8.0, 16.0, size=10)
                elif lineage == "CD14_Monocyte":
                    base_lambdas[30:40] = rng.uniform(8.0, 16.0, size=10)

                # Interferon stimulation effect across all 3 stimulated biological replicates
                if condition == "Stimulated":
                    base_lambdas[40:51] = rng.uniform(9.0, 18.0, size=11) * donor_ifn_multiplier
                else:
                    base_lambdas[40:51] = rng.uniform(0.4, 1.2, size=11)

                # Housekeeping expression
                base_lambdas[51:60] = rng.uniform(6.0, 12.0, size=9)
                # Healthy low mitochondrial counts (< 5%)
                base_lambdas[60:66] = rng.uniform(0.5, 1.8, size=6)

                counts = rng.poisson(base_lambdas)
                count_rows.append(counts)
                cell_records.append({
                    "cell_id": cid,
                    "sample_id": sample_id,
                    "condition": condition,
                    "batch": batch,
                    "cell_type_truth": lineage,
                })

    # Add 6 intentional compromised/dying droplets (1 per donor) with >35% mitochondrial reads
    for sample_id, condition, batch in samples:
        cid = f"CELL_{cell_counter:03d}"
        cell_counter += 1
        dying_lambdas = np.full(len(genes), 0.2, dtype=float)
        dying_lambdas[51:55] = 2.0
        dying_lambdas[60:66] = rng.uniform(18.0, 30.0, size=6)  # High MT%
        counts = rng.poisson(dying_lambdas)
        count_rows.append(counts)
        cell_records.append({
            "cell_id": cid,
            "sample_id": sample_id,
            "condition": condition,
            "batch": batch,
            "cell_type_truth": "Low_Quality_Apoptotic",
        })

    meta_df = pd.DataFrame(cell_records)
    counts_df = pd.DataFrame(count_rows, index=meta_df["cell_id"], columns=genes)

    Path(out_counts_path).parent.mkdir(parents=True, exist_ok=True)
    counts_df.to_csv(out_counts_path)
    meta_df.to_csv(out_meta_path, index=False)
    print(f"Generated synthetic PBMC dataset: {counts_df.shape[0]} cells x {counts_df.shape[1]} genes")
    print(f"  Counts saved to:   {out_counts_path}")
    print(f"  Metadata saved to: {out_meta_path}")


if __name__ == "__main__":
    build_demo_dataset()
