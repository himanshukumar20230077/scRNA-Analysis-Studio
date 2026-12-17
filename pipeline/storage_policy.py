"""Dataset-dependent disk space estimation."""

from pathlib import Path


def minimum_free_bytes(sample, directory):
    """
    Estimate required free disk space from FASTQ input size.

    This is a planning estimate, not a guarantee of
    Cell Ranger's actual disk requirements.
    """

    if not directory:
        return 0

    root = Path(directory).expanduser()

    if not root.exists():
        return 0

    total = 0

    if root.is_file():
        total = root.stat().st_size
    else:
        for path in root.rglob("*"):
            if path.is_file() and path.name.lower().endswith(
                (".fastq.gz", ".fq.gz", ".fastq", ".fq")
            ):
                total += path.stat().st_size

    # Estimated working space plus output allowance.
    return total * 10 + 10 * 1024**3
