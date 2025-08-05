import csv
import gzip
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import List, Tuple

# Initialize logger (assuming base_logger is configured elsewhere)
logger = logging.getLogger("base_logger")

# Either execute this python snippet, or this bash snippet.


# #!/bin/bash

# # Output CSV file
# output_csv="fastq_line_counts.csv"

# # Write CSV header
# echo "file_path,line_count" > "$output_csv"

# # Export output CSV file to be used in parallel
# export output_csv

# # Function to count lines in a single file
# count_lines() {
#     file="$1"
#     line_count=$(zcat "$file" | wc -l)
#     echo "$file,$line_count" >> "$output_csv"
# }

# export -f count_lines

# # Find all .fastq.gz files and count lines in parallel
# find . -type f -name "*.fastq.gz" | parallel count_lines


# Then run this in the notebook where the sramanager is created.

# out = pd.read_csv("/data/fastq_line_counts.csv")
# out["sample"] = out["file_path"].str.split("/").apply(lambda u: u[1])
# out["read"] = out["file_path"].apply(
#     lambda u: re.match(r".*_([12]).fastq.gz", u).groups()[0]
# )
# out = out.pivot(index="sample", columns="read", values="line_count")
# out.join(sramanager.sra_metadata["run_total_spots"].astype(int) * 4)
# out[~out.apply(lambda u: len(set(u.values)) == 1, axis=1)]


def count_lines_in_file(file_path: Path) -> Tuple[str, int]:
    """
    Counts the number of lines in a .fastq.gz file.

    Args:
        file_path (Path): The path to the .fastq.gz file.

    Returns:
        Tuple[str, int]: The file path and the number of lines in the file.
    """
    line_count = 0
    try:
        with gzip.open(file_path, "rt") as f:
            for _ in f:
                line_count += 1
        logger.info(f"Counted {line_count} lines in {file_path}")
    except Exception as e:
        logger.error(f"Error counting lines in {file_path}: {e}")
        return str(file_path), -1  # Return -1 for failed counts
    return str(file_path), line_count


def process_files_in_parallel(files: List[Path], output_csv: Path) -> None:
    """
    Processes files in parallel to count lines and writes results to a CSV file.

    Args:
        files (List[Path]): List of paths to .fastq.gz files.
        output_csv (Path): Path to the output CSV file.
    """
    with open(output_csv, format="utf-8", mode="w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["file_path", "line_count"])  # Write header

        with ProcessPoolExecutor() as executor:
            future_to_file = {
                executor.submit(count_lines_in_file, file): file for file in files
            }
            for future in as_completed(future_to_file):
                file_path, line_count = future.result()
                writer.writerow([file_path, line_count])
                logger.info(f"Recorded {file_path} with {line_count} lines to CSV")


def main() -> None:
    """
    Main function to find .fastq.gz files, count lines, and output results to CSV.
    """
    search_directory = Path(".")  # Current directory; modify as needed
    output_csv = Path("fastq_line_counts.csv")

    # Find all .fastq.gz files
    files = list(search_directory.rglob("*.fastq.gz"))
    logger.info(f"Found {len(files)} .fastq.gz files to process")

    # Count lines in parallel and save to CSV
    process_files_in_parallel(files, output_csv)
    logger.info(f"Line counts saved to {output_csv}")


if __name__ == "__main__":
    main()
