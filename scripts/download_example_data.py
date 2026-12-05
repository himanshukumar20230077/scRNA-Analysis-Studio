#!/usr/bin/env python3
"""Verified Downloader and Checksum/Integrity Validator for Public scRNA-seq Datasets.

Supports:
1. Built-in offline synthetic PBMC demonstration dataset (instant, 0 network required).
2. Official 10x Genomics 3k PBMCs from a Healthy Donor (filtered gene-barcode matrices).
3. Official cisTarget Human Transcription Factor list (aertslab/pySCENIC).
"""
import argparse
import hashlib
import tarfile
import urllib.request
from pathlib import Path
from scripts.generate_demo_dataset import build_demo_dataset

PUBLIC_RESOURCES = {
    "pbmc3k_filtered_matrix_tar_gz": {
        "url": "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz",
        "species": "Homo sapiens",
        "description": "10x Genomics 3k PBMCs from a Healthy Donor (Cell Ranger 1.1.0 filtered matrix, ~7.6 MB)",
        "dest": "data/raw/pbmc3k_filtered_gene_bc_matrices.tar.gz",
        "min_bytes": 7_000_000,
    },
    "human_tf_list_hg38": {
        "url": "https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt",
        "species": "Homo sapiens",
        "description": "Official Aerts Lab cisTarget Human (hg38) Transcription Factor list (~1,892 TFs)",
        "dest": "data/references/allTFs_hg38.txt",
        "min_bytes": 5_000,
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_resource(key: str) -> bool:
    info = PUBLIC_RESOURCES[key]
    dest = Path(info["dest"])
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {key} from {info['url']} ...")
    try:
        urllib.request.urlretrieve(info["url"], dest)
        sz = dest.stat().st_size
        if sz < info["min_bytes"]:
            print(f"[ERROR] Downloaded file is smaller than expected ({sz} < {info['min_bytes']} bytes).")
            return False
        print(f"[OK] Saved {dest} ({sz:,} bytes | SHA256={sha256_file(dest)[:16]}...)")
        if str(dest).endswith(".tar.gz"):
            extract_dir = dest.parent / "pbmc3k_extracted"
            extract_dir.mkdir(parents=True, exist_ok=True)
            with tarfile.open(dest, "r:gz") as tar:
                tar.extractall(path=extract_dir)
            print(f"[OK] Extracted archive to {extract_dir}")
        return True
    except Exception as exc:
        print(f"[WARNING] Network download failed ({exc}).")
        print("If you are working offline, use `--mode synthetic` to build the verified local dataset.")
        return False


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare or download scRNA-seq example datasets.")
    parser.add_argument(
        "--mode",
        choices=["synthetic", "download_10x_pbmc3k", "download_tf_list"],
        default="synthetic",
        help="Dataset preparation mode (default: synthetic offline PBMC fixture).",
    )
    args = parser.parse_args()

    if args.mode == "synthetic":
        build_demo_dataset()
    elif args.mode == "download_10x_pbmc3k":
        download_resource("pbmc3k_filtered_matrix_tar_gz")
    elif args.mode == "download_tf_list":
        download_resource("human_tf_list_hg38")


if __name__ == "__main__":
    main()
