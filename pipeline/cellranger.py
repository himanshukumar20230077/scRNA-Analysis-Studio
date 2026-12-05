"""Validate and run Cell Ranger count for the workflow's 10x gene expression input."""
import csv
import gzip
import json
import os
import re
import shutil
import shlex
import subprocess
from pathlib import Path
from tempfile import mkdtemp
from zlib import error as GzipError

import pandas as pd
from scipy.io import mmread
from scipy.sparse import issparse


def validate_cellranger_inputs(config, min_fastq_size):
    upstream = config["upstream"]
    sample = upstream.get("sample_id", "")
    if not isinstance(sample, str) or not re.fullmatch(r"[a-zA-Z0-9_-]+", sample):
        raise ValueError("upstream.sample_id must match the FASTQ sample prefix and use A–Z, 0–9, _ or -.")
    if not re.fullmatch(r"10x_(?:3prime_v[234]|5prime(?:_v[123])?)", str(upstream.get("library_type", ""))):
        raise ValueError("Set upstream.library_type to a supported 10x 3′ or 5′ gene expression library.")
    missing = []
    for key in ("fastq_dir", "transcriptome_ref"):
        path = upstream.get(key)
        if not isinstance(path, str) or not path.strip() or not Path(path).is_dir():
            missing.append(f"upstream.{key}={path!r}")
    if missing:
        raise ValueError("Missing required Cell Ranger directories: " + ", ".join(missing))
    fastqs = Path(upstream["fastq_dir"]).resolve()
    reference = Path(upstream["transcriptome_ref"]).resolve()
    required_reference = [reference / item for item in ("reference.json", "fasta/genome.fa", "star/Genome")]
    gtf = reference / "genes" / "genes.gtf"
    if not gtf.is_file():
        gtf = gtf.with_suffix(".gtf.gz")
    required_reference.append(gtf)
    missing_files = [str(path) for path in required_reference
                     if not path.is_file() or path.stat().st_size == 0]
    if missing_files:
        raise ValueError("Missing or empty Cell Ranger reference files: " + ", ".join(missing_files))

    species = str(config.get("project", {}).get("species", "")).strip().lower()
    aliases = {"human": "human", "homo sapiens": "human", "mouse": "mouse", "mus musculus": "mouse"}
    if species not in aliases:
        raise ValueError("Set project.species to Homo sapiens or Mus musculus for this workflow.")
    with required_reference[0].open(encoding="utf-8") as handle:
        metadata = json.load(handle)
    if not isinstance(metadata, dict):
        raise ValueError("Cell Ranger reference.json must contain a JSON object.")
    genomes = " ".join(str(metadata.get(key, "")) for key in ("genome", "genomes")).lower()
    human = re.search(r"grch\d+|hg\d+|homo sapiens", genomes)
    mouse = re.search(r"grcm\d+|mm\d+|mus musculus", genomes)
    if (aliases[species] == "human" and mouse) or (aliases[species] == "mouse" and human):
        raise ValueError(f"Reference genomes {genomes.strip()!r} conflict with project.species {species!r}.")
    reference_warning = None
    if not human and not mouse:
        reference_warning = "Reference species could not be inferred from reference.json. Verify reference provenance."

    name = re.compile(
        rf"^{re.escape(sample)}_S(?P<index>\d+)(?:_L(?P<lane>\d{{3}}))?"
        r"_(?P<read>R[12]|I[12])_(?P<chunk>\d{3})\.fastq\.gz$"
    )
    pairs = {}
    selected = []
    for path in sorted(fastqs.rglob("*.fastq.gz")):
        match = name.fullmatch(path.name)
        if not path.is_file() or match is None or not match["read"].startswith("R"):
            continue
        if path.stat().st_size < min_fastq_size:
            raise ValueError(f"FASTQ file is smaller than {min_fastq_size} bytes: {path}")
        with gzip.open(path, "rb") as handle:
            header, sequence, plus, quality = [handle.readline().rstrip(b"\r\n") for _ in range(4)]
        if not (header.startswith(b"@") and plus.startswith(b"+") and sequence
                and len(sequence) == len(quality)):
            raise ValueError(f"Invalid first FASTQ record: {path}")
        key = (path.parent, match["index"], match["lane"], match["chunk"])
        pairs.setdefault(key, set()).add(match["read"])
        selected.append(path)
    if not pairs:
        raise ValueError(f"No Cell Ranger R1/R2 FASTQs for sample {sample!r} in {fastqs}.")
    missing_pairs = [f"{folder}, S{index}, lane={lane or 'none'}, chunk={chunk}"
                     for (folder, index, lane, chunk), reads in pairs.items()
                     if reads != {"R1", "R2"}]
    if missing_pairs:
        raise ValueError("Unpaired Cell Ranger FASTQs: " + "; ".join(missing_pairs))
    return fastqs, reference, selected, reference_warning


def run_cellranger_count(config, min_fastq_size, summary, logger):
    binary = shutil.which("cellranger")
    if binary is None:
        summary["cellranger_status"] = "MISSING_BINARY"
        summary["errors"].append("Cell Ranger is enabled but the executable is missing from PATH.")
        return
    try:
        version_cmd = [binary, "--version"]
        summary["executed_commands"].append(shlex.join(version_cmd))
        version_result = subprocess.run(version_cmd, capture_output=True, text=True, check=False)
        version = version_result.stdout.strip()
        if version_result.returncode != 0 or not version:
            raise ValueError(f"Cannot read Cell Ranger version: {version_result.stderr.strip()}")
        summary["tool_versions"]["cellranger"] = version
        fastqs, reference, selected, warning = validate_cellranger_inputs(config, min_fastq_size)
        read_cellranger_metadata(config)
        if warning:
            summary["warnings"].append(warning)
            logger.warning("%s", warning)

        upstream = config["upstream"]
        cores, mem = upstream.get("localcores", 4), upstream.get("localmem_gb", 16)
        if type(cores) is not int or type(mem) is not int or cores < 1 or mem < 1:
            raise ValueError("Cell Ranger localcores and localmem_gb must be positive integers.")
        host_cores = len(os.sched_getaffinity(0))
        with Path("/proc/meminfo").open() as info:
            mem_fields = {line.split(":")[0]: int(line.split()[1]) * 1024 for line in info
                          if line.startswith(("MemTotal:", "MemAvailable:"))}
        if host_cores < 8 or mem_fields["MemTotal"] < 64_000_000_000:
            raise ValueError("Cell Ranger requires a Linux host with at least 8 available CPU threads and 64 GB RAM.")
        if cores > host_cores or mem * 1_000_000_000 > mem_fields["MemAvailable"]:
            raise ValueError(f"Cell Ranger resource request ({cores} cores, {mem} GB) exceeds available CPUs or RAM.")

        output_root = Path(config.get("paths", {}).get("data_processed_dir", "data/processed"))
        output_root = output_root.resolve() / "cellranger"
        output_root.mkdir(parents=True, exist_ok=True)
        free = shutil.disk_usage(output_root).free
        logger.info("Cell Ranger %s input: %d FASTQs. Available output disk: %.2f TB.",
                    version, len(selected), free / 1e12)
        from pipeline.storage_policy import minimum_free_bytes
        min_disk = minimum_free_bytes(upstream["sample_id"], fastqs)
        if free < min_disk:
            raise ValueError(f"Required free disk space: {min_disk / 1e12:.2f} TB. {output_root} has {free / 1e12:.2f} TB.")

        sample = upstream["sample_id"]
        work = Path(mkdtemp(prefix=f"{sample}-", dir=output_root))
        run_dir = work / "run"
        log = work / "cellranger_count.log"
        command = [
            binary, "count", f"--id={sample}", f"--sample={sample}",
            f"--transcriptome={reference}", f"--fastqs={fastqs}",
            f"--localcores={cores}", f"--localmem={mem}", "--create-bam=false",
            f"--output-dir={run_dir}",
        ]
        summary["executed_commands"].append(shlex.join(command))
        summary["cellranger_log"] = str(log)
        logger.info("Running %s. Log: %s", shlex.join(command), log)
        with log.open("w", encoding="utf-8") as handle:
            proc = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=False, cwd=work)
        if proc.returncode != 0:
            raise ValueError(f"cellranger count exited with code {proc.returncode}. See {log}.")
        matrix = run_dir / "outs" / "filtered_feature_bc_matrix"
        required = [matrix / name for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")]
        missing = [str(path) for path in required if not path.is_file() or not path.stat().st_size]
        if missing:
            raise ValueError("Cell Ranger exited successfully but matrix files are missing or empty: " +
                             ", ".join(missing))
        summary["outputs"]["cellranger"] = [str(path) for path in required]
        summary["cellranger_matrix_dir"] = str(matrix)
        summary["cellranger_input"] = cellranger_input_identity(config)
        summary["cellranger_status"] = "COMPLETED"
    except (OSError, ValueError, EOFError, GzipError) as exc:
        summary["cellranger_status"] = "FAILED"
        summary["errors"].append(f"Cell Ranger: {exc}")
        logger.error("Cell Ranger: %s", exc)


def cellranger_input_identity(config):
    upstream = config["upstream"]
    return {
        "sample_id": upstream.get("sample_id"),
        "fastq_dir": str(Path(upstream.get("fastq_dir") or ".").resolve()),
        "transcriptome_ref": str(Path(upstream.get("transcriptome_ref") or ".").resolve()),
        "library_type": upstream.get("library_type"),
        "species": config.get("project", {}).get("species"),
    }


def read_cellranger_metadata(config):
    """Read run metadata. A sample-level row can be expanded to called cell barcodes."""
    metadata_path = config.get("paths", {}).get("metadata_path")
    if not isinstance(metadata_path, str) or not metadata_path.strip():
        raise ValueError("Set paths.metadata_path to the Cell Ranger sample's metadata table.")
    path = Path(metadata_path)
    if path.resolve() == Path("data/processed/demo_metadata.csv").resolve():
        raise ValueError("Cell Ranger requires real sample metadata in paths.metadata_path.")
    if not path.is_file():
        raise ValueError(f"Cell Ranger metadata file not found: {path}")
    meta = pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",",
                       dtype=str, keep_default_na=False)
    required = {"sample_id", "condition"}
    if not required.issubset(meta.columns):
        raise ValueError("Cell Ranger metadata must include sample_id and condition.")
    sample = config["upstream"]["sample_id"]
    meta = meta.loc[meta["sample_id"].eq(sample)].copy()
    if meta.empty or meta["condition"].str.strip().eq("").any() or meta["condition"].nunique() != 1:
        raise ValueError(f"Provide one consistent condition for Cell Ranger sample {sample!r}.")
    if "cell_id" in meta:
        if meta["cell_id"].str.strip().eq("").any() or meta["cell_id"].duplicated().any():
            raise ValueError("Cell Ranger cell_id values must be nonempty and unique within the sample.")
    elif len(meta) != 1:
        raise ValueError(f"Provide exactly one metadata row without cell_id for sample {sample!r}.")
    return meta


def read_cellranger_input(config, summary):
    """Load the verified run's MEX files as exact integer cells-by-genes counts."""
    if not summary or summary.get("cellranger_status") != "COMPLETED":
        raise ValueError("Module C requires a verified Cell Ranger count run.")
    matrix_path = summary.get("cellranger_matrix_dir")
    if not matrix_path:
        raise ValueError("Verified Cell Ranger output has no filtered-feature matrix directory.")
    if summary.get("cellranger_input") != cellranger_input_identity(config):
        raise ValueError("Cell Ranger output does not match the configured sample, FASTQs and reference.")

    root = Path(matrix_path)
    expected = ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")
    for name in expected:
        if not (root / name).is_file() or not (root / name).stat().st_size:
            raise ValueError(f"Missing or empty Cell Ranger MEX file: {root / name}")
    with gzip.open(root / "barcodes.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        barcode_rows = list(csv.reader(handle, delimiter="\t"))
    if not barcode_rows or any(len(row) != 1 or not row[0].strip() for row in barcode_rows):
        raise ValueError("Cell Ranger barcodes.tsv.gz must have one nonempty barcode per row.")
    barcodes = pd.Index([row[0] for row in barcode_rows], name="cell_id")
    if not barcodes.is_unique:
        raise ValueError("Cell Ranger cell barcodes must be unique.")

    with gzip.open(root / "features.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows or any(len(row) < 3 or not all(value.strip() for value in row[:3]) for row in rows):
        raise ValueError("Cell Ranger features.tsv.gz requires feature ID, symbol and type per row.")
    gex_positions = [i for i, row in enumerate(rows) if row[2] == "Gene Expression"]
    if not gex_positions:
        raise ValueError("Cell Ranger matrix contains no Gene Expression features.")
    features = pd.DataFrame([rows[i][:2] for i in gex_positions], columns=["feature_id", "gene_symbol"])
    if features["feature_id"].duplicated().any():
        raise ValueError("Cell Ranger gene expression feature IDs must be unique.")
    duplicated_symbols = features["gene_symbol"].duplicated(keep=False)
    features["gene"] = features["gene_symbol"].where(
        ~duplicated_symbols, features["gene_symbol"] + "|" + features["feature_id"]
    )
    if features["gene"].duplicated().any():
        raise ValueError("Cell Ranger feature labels are ambiguous after adding feature IDs.")
    features = features.set_index("gene")

    with gzip.open(root / "matrix.mtx.gz", "rb") as handle:
        matrix = mmread(handle)
    expected_shape = (len(rows), len(barcodes))
    if not issparse(matrix) or matrix.shape != expected_shape:
        raise ValueError(f"Cell Ranger matrix shape {matrix.shape} does not match "
                         f"{expected_shape[0]} features × {expected_shape[1]} barcodes.")
    if matrix.dtype.kind not in "iu" or (matrix.data < 0).any():
        raise ValueError("Cell Ranger matrix must contain nonnegative integer UMI counts.")
    counts = matrix.tocsr()[gex_positions].transpose().tocsr()
    counts.eliminate_zeros()

    metadata = read_cellranger_metadata(config)
    if "cell_id" in metadata:
        metadata = metadata.set_index("cell_id")
        missing = barcodes.difference(metadata.index)
        extra = metadata.index.difference(barcodes)
        if len(missing) or len(extra):
            raise ValueError(f"Cell Ranger barcodes and metadata differ: {len(missing)} missing, {len(extra)} extra.")
        metadata = metadata.reindex(barcodes)
    else:
        metadata = pd.DataFrame(
            {column: metadata[column].iloc[0] for column in metadata.columns}, index=barcodes
        )
    return counts, features, metadata
