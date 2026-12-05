# Precomputed synthetic experiment
Artificial counts only. This example was computed on the workstation with the Studio pipeline; it is not a biological experiment.

## Recorded stage outcomes
### Input: PASS
Validated 120 cells x 66 genes across 6 biological samples and 2 condition(s).

### Upstream: WARNING
Gateway 1 validated 120 cells x 66 genes from <isolated synthetic run>/engine/runs/synthetic-demo/processed/demo_counts.csv.; Upstream FASTQ/Cell Ranger execution is disabled (precomputed matrix route active). Skipping raw FASTQ checks and verifying downstream expression matrix input.

### Scanpy: PASS
Gateway 2 passed: 114/120 cells and 66 genes retained with valid PCA, 2D coordinates, and cluster labels.

### DE: PASS
Gateway 3 passed: Tested 66 genes with Benjamini-Hochberg FDR correction (47 significant DE genes identified).

### GRN: WARNING
Gateway 4 WARNING: coexpression_aucell_demo; 10 regulons across 114 cells.; cisTarget motif pruning and actual AUCell were not executed; demo co-expression/rank scores only.

### Pathways: WARNING
Gateway 5 WARNING: 12 ORA tests; GSEA COMPLETED; 6 activity pathways across 114 cells.; Zero permutation p/q values are finite-resolution estimates, not exact zero probabilities.; Six built-in demonstration gene sets: not a comprehensive pathway database.
