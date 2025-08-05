# compare_fastq_pairs.py


import gzip
import logging
import sys
from io import TextIOWrapper
from pathlib import Path
from typing import TextIO

from Tools.analysis_tools import create_or_load_logger
from Tools.fastq_processing.fastq_tools import find_fastq_pairs

sys.path.append("/home/ubuntu/Genomics")


def _aux_open_file(file: Path) -> TextIO | TextIOWrapper:
    if file.suffix == ".gz":
        return gzip.open(file, "rt")
    else:
        return open(file, "rt", encoding="utf-8")


def compare_odd_rows(file1: Path, file2: Path, logger: logging.Logger) -> bool:
    """
    Compare the odd rows of two FASTQ files to ensure they are the same.

    Args:
        file1 (Path): Path to the first FASTQ file.
        file2 (Path): Path to the second FASTQ file.

    Returns:
        bool: True if odd rows match, False otherwise.
    """
    try:
        with _aux_open_file(file1) as f1, _aux_open_file(file2) as f2:
            line_number = 1
            while True:
                line1, line2 = f1.readline(), f2.readline()
                if not line1 or not line2:  # End of file
                    assert not line1 and not line2
                    break
                if line_number % 2 == 1 and line1 != line2:
                    return False
                line_number += 1

    except Exception as e:  # pylint: disable=broad-exception-caught
        logger.error(f"Error comparing files {file1} and {file2}: {e}")
        return False

    return True


if __name__ == "__main__":

    base_logger = create_or_load_logger(name="BaseLogger", log_level=10)

    if len(sys.argv) != 2:
        base_logger.info("Usage: python compare_fastq_pairs.py '<glob_pattern>'")
        sys.exit(1)

    pairs = find_fastq_pairs(sys.argv[1])

    for file_1, file_2 in pairs:
        if compare_odd_rows(file_1, file_2, base_logger):
            base_logger.info(f"Success: Odd rows match between {file_1} and {file_2}")
        else:
            base_logger.error(
                f"Error: Odd rows between {file_1} and {file_2} do not match.",
            )
