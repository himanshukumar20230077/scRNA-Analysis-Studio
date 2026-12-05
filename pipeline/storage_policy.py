from pathlib import Path

def minimum_free_bytes(sample, directory):
    default = 1_500_000_000_000
    if sample != "pbmc_1k_v3" or not directory:
        return default
    try:
        folder = Path(directory)
        if not folder.is_dir():
            return default
        size = sum(p.stat().st_size for p in folder.rglob("*.fastq.gz") if p.is_file())
        if 0 < size <= 6_000_000_000:
            return 500_000_000_000
    except OSError:
        pass
    return default
