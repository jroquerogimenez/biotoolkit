import gzip
import re
import sys
from pathlib import Path
from typing import Optional, TextIO, Tuple


def get_paired_filename(file_path: Path) -> Optional[Path]:
    """
    Determine the paired FASTQ filename by swapping _1 and _2 in the filename.

    Args:
        file_path (Path): The path to the original FASTQ file.

    Returns:
        Path: The path to the paired FASTQ file.
    """
    file_path = file_path.resolve()
    file_stem = file_path.stem
    if file_path.suffix == ".gz":
        file_stem = Path(file_stem).stem
    swapped_stem = re.sub(
        r"(_[12])", lambda x: "_2" if x.group(1) == "_1" else "_1", file_stem
    )
    swapped_filename = file_path.with_name(
        swapped_stem + (".fastq.gz" if file_path.suffix == ".gz" else ".fastq")
    )

    if str(file_path) == str(swapped_filename):
        return None
    else:
        return swapped_filename


def check_fastq_format(fastq_file: Path) -> bool:
    """
    Check if the FASTQ file has the correct format and extension.

    Args:
        fastq_file (Path): Path to the FASTQ file.

    Returns:
        bool: True if the file format is correct, False otherwise.
    """
    if not fastq_file.name.endswith((".fastq", ".fastq.gz")):
        print(
            f"Error: File {fastq_file} does not have a .fastq or .fastq.gz extension.",
            file=sys.stderr,
        )
        return False

    try:
        if fastq_file.suffix == ".gz":
            with gzip.open(fastq_file, "rt") as f:
                first_line = f.readline()
            if not first_line.startswith("@"):
                print(
                    f"Error: FASTQ file {fastq_file} does not start with '@'.",
                    file=sys.stderr,
                )
                return False
        else:
            with open(fastq_file, "rt", encoding="utf-8") as f:
                first_line = f.readline()
            if not first_line.startswith("@"):
                print(
                    f"Error: FASTQ file {fastq_file} does not start with '@'.",
                    file=sys.stderr,
                )
                return False
    except Exception as e:  # pylint: disable=W0718
        print(f"Error reading {fastq_file}: {e}", file=sys.stderr)
        return False
    return True


def find_fastq_pairs(pattern_fastq: str) -> list[Tuple[Path, Path]]:
    """
    Find pairs of FASTQ files matching a glob pattern without repetitions.

    Args:
        pattern (str): The glob pattern to match FASTQ files.

    Returns:
        List[Tuple[Path, Path]]: A list of tuples,
        each containing the paths to a pair of FASTQ files.
    """
    root_path = Path(pattern_fastq).parent
    file_pattern = Path(pattern_fastq).name
    seen = set()
    pairs_fastq = []
    for file_path in root_path.glob(file_pattern):
        if file_path not in seen:
            pair_path = get_paired_filename(file_path)
            if (
                pair_path is not None
                and pair_path.exists()
                and pair_path not in seen
                and check_fastq_format(file_path)
                and check_fastq_format(pair_path)
            ):
                seen.add(file_path)
                seen.add(pair_path)
                pairs_fastq.append((file_path, pair_path))
    return pairs_fastq


def detect_delimiter(file_path: Path, file_obj: TextIO) -> str:
    """
    Detects the delimiter for a CSV/TSV/TXT file.

    :param file_path: Path to the file.
    :param file_obj: File object.
    :return: Detected delimiter as a string.
    """
    if file_path.suffix == ".csv":
        return ","
    elif file_path.suffix == ".tsv":
        return "\t"
    else:
        # Read the first line to detect delimiter in a TXT file
        sample_line = file_obj.readline()
        file_obj.seek(0)  # Reset file pointer to start
        if "," in sample_line:
            return ","
        elif "\t" in sample_line:
            return "\t"
        else:
            return " "


def check_integrity_fastq_files(fastq_paths: list[Path]) -> None:
    """
    Simple fastq file integrity check.
    """
    # Check if fastq_paths list is empty
    if not fastq_paths:
        raise ValueError("No FASTQ file paths found in the input.")

    # Verify that each path points to an existing file and ends with .fastq or .fastq.gz
    for path in fastq_paths:
        if not (path.is_file() and ((path.suffix == ".fastq") or (path.suffix == ".gz"))):
            raise FileNotFoundError(
                f"The file '{path}' does not exist or is not a FASTQ file."
            )
