"""
Python toolkit for filtering FASTQ files.

"""

import csv
import gzip
import logging
import pathlib
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import partial
from pathlib import Path
from typing import List, Union

import pandas as pd
from attrs import define, field

from Tools.analysis_tools import (
    TOOLS_PATH,
    create_or_load_logger,
    ensure_list,
    execute_shell_script,
    write_to_temp_file,
)
from Tools.fastq_processing.fastq_tools import (
    check_integrity_fastq_files,
    detect_delimiter,
    get_paired_filename,
)


@define(kw_only=True)
class FilterFASTQ:
    """
    Class for general FASTQ file filtering procedures.
    """

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.shell_log_level
        )
        self.shell_logger = create_or_load_logger(
            name="ShellLogger", log_level=self.base_log_level
        )

    def filter_fastq(
        self,
        nucleotide_sequences: Union[str, List[str], Path],
        fastq_input: Union[str, Path],
        fastq_output: Union[str, Path],
        n_process: int = 4,
        max_lines_split: int = 1000000,
        checks: bool = False,
    ) -> None:

        fastq_path_list = self._process_fastq_input_file(Path(fastq_input))

        output_df = pd.DataFrame(columns=["srr_accession", "fastq"])

        if len(fastq_path_list) == 0:
            self.base_logger.error("Empty list of FASTQ paths.")

        self._aux_filter_fastq(
            nucleotide_sequences=nucleotide_sequences,
            fastq_path_list=fastq_path_list,
            n_process=n_process,
            max_lines_split=max_lines_split,
        )

        for fastq_path in fastq_path_list:
            self._concatenate_fastq_files(
                fastq_path.name.removesuffix(".fastq.gz"), fastq_path.parent
            )

            for filtered_split_file in fastq_path.parent.glob(
                f"{fastq_path.name.removesuffix('.fastq.gz')}_*.split.filtered.fastq.gz"
            ):
                self.base_logger.info(f"Deleting file {filtered_split_file}")
                filtered_split_file.unlink()

            output_df = pd.concat(
                [
                    output_df,
                    pd.DataFrame(
                        data=[
                            [
                                fastq_path.name.removesuffix(".fastq.gz"),
                                fastq_path.name,
                            ]
                        ],
                        columns=["srr_accession", "fastq"],
                    ),
                ]
            )

        output_df.to_csv(fastq_output, sep="\t", header=False, index=False)

        if checks:
            parent_folder = fastq_path_list[0].parent
            execute_shell_script(
                self.shell_logger,
                f"/home/ubuntu/Genomics/Tools/data_processing/check_corrupted_compression.sh \
                {parent_folder.resolve()}",
            )

    def _aux_filter_fastq(
        self,
        nucleotide_sequences: Union[str, List[str], Path],
        fastq_path_list: list[Path],
        n_process: int = 4,
        max_lines_split: int = 20000000,
    ) -> None:

        temp_sequences_path = self._process_nucleotide_input_file(nucleotide_sequences)

        filtering_script = (
            f"{TOOLS_PATH}/fastq_processing/filtering_scripts/filter_fastq_by_sequence.sh"
        )

        with ThreadPoolExecutor(max_workers=n_process) as executor:
            future_to_file = {
                executor.submit(
                    partial(execute_shell_script, self.shell_logger),
                    f"gzip -cd {fastq_path} | \
                    split \
                    -l {int(max_lines_split)} \
                    --numeric-suffixes=0 \
                    --additional-suffix=.split.fastq \
                    - \
                    {str(fastq_path).removesuffix('.fastq.gz')}_",
                ): Path(str(fastq_path).removesuffix(".fastq.gz"))
                for fastq_path in fastq_path_list
            }

            for future in as_completed(future_to_file):
                fastq_path = future_to_file[future]
                self.base_logger.info(f"Completed splitting for sample {fastq_path}")
                try:
                    split_fastq_paths_list = fastq_path.parent.glob(
                        f"{fastq_path.name}_*.split.fastq"
                    )

                    executor.map(
                        partial(execute_shell_script, self.shell_logger),
                        [
                            f"{filtering_script} \
                            {temp_sequences_path.resolve()} \
                            {split_fastq_path.resolve()} \
                            && gzip {str(split_fastq_path).removesuffix('.fastq')}.filtered.fastq \
                            && rm {split_fastq_path.resolve()}"
                            for split_fastq_path in split_fastq_paths_list
                        ],
                    )

                except Exception as e:  # pylint: disable=W0718
                    self.base_logger.error(f"Processing failed for {fastq_path}: {e}")

    def _concatenate_fastq_files(self, base_filename: str, folder: Path) -> None:
        """
        Concatenates files matching the pattern base_filename_XX.filtered.fastq.gz
        into a single file named base_filename.filtered.fastq.gz, ordered by XX.

        Args:
            base_filename (str): The base name of the files to concatenate.
            folder (Path): The directory where the files are located.
        """
        # Find all files matching the pattern
        files_to_concatenate: List[Path] = sorted(
            folder.glob(f"{base_filename}_*.split.filtered.fastq.gz"),
            key=lambda x: int(
                str(x).removesuffix(".split.filtered.fastq.gz").split("_")[-1]
            ),  # Sort by the digits in the filename
        )
        # Define the output file path
        output_file = folder / f"{base_filename}.filtered.fastq.gz"

        self.base_logger.info(
            f"Concatenating split files derived from {base_filename} into {output_file}\n"
            f"Files to concatenate: {files_to_concatenate}"
        )

        # Concatenate the files
        with gzip.open(output_file, "wb") as output_handle:
            for file_path in files_to_concatenate:
                with gzip.open(file_path, "rb") as input_handle:
                    output_handle.write(input_handle.read())

        self.base_logger.info(f"Files concatenated into: {output_file}")

    def match_filtering_paired(
        self,
        fastq_input: Union[str, Path],
        fastq_output: Union[str, Path],
        n_process: int = 4,
        checks: bool = False,
        dry_run: bool = False,
    ) -> None:

        self.base_logger.info("Filtering paired file.")

        fastq_path_list = self._process_fastq_input_file(Path(fastq_input))

        output_df = pd.DataFrame(columns=["fastq_1", "fastq_2"])
        paired_files_to_filter = []
        for file_path in [
            Path(
                f"{str(fastq_path.resolve()).removesuffix('.fastq.gz')}.filtered.fastq.gz"
            )
            for fastq_path in fastq_path_list
        ]:
            # Regular expression to extract sample name and pair number
            pattern = re.compile(r"(.+?)_(\d+)\.filtered\.fastq\.gz$")
            match = pattern.search(file_path.name)
            self.base_logger.info(f"Checking presence of file: {file_path}")

            if match:
                sample_name, pair_number = match.groups()
                related_file_name = (
                    f"{sample_name}_{'2' if str(pair_number) == '1' else '1'}"
                )
                related_file_path = file_path.parent / f"{related_file_name}.fastq.gz"
                self.base_logger.info(
                    f"Found filtered file for: {sample_name} with pair number {pair_number}\n"
                    f"Looking for paired file: {related_file_path}"
                )

                if related_file_path.exists():
                    self.base_logger.info(f"Found paired file {related_file_path}")
                    if (
                        file_path.parent / f"{related_file_name}.filtered.fastq.gz"
                    ).exists():
                        self.base_logger.info(
                            f"Found filetered file for paired file {related_file_path}."
                        )
                        continue
                    paired_files_to_filter.append((file_path, related_file_path))
                    output_df = pd.concat(
                        [
                            output_df,
                            pd.DataFrame(
                                data=[
                                    [
                                        file_path,
                                        file_path.parent
                                        / f"{related_file_name}.filtered.fastq.gz",
                                    ]
                                ],
                                columns=["fastq_1", "fastq_2"],
                            ),
                        ]
                    )
                else:
                    self.base_logger.warning(
                        f"Couldn't find paired file {related_file_path} associated to {file_path}."
                    )

        if dry_run:
            self.base_logger.info(
                f"Dry run: found {len(output_df)} matched pairs to filter."
            )
            self.base_logger.debug(f"Paired files to filter:\n {output_df.values}")
            output_df.to_csv(
                Path(fastq_output).with_suffix(".dryrun"),
                sep="\t",
                header=False,
                index=False,
            )
            return

        output_df.to_csv(fastq_output, sep="\t", header=False, index=False)

        with ThreadPoolExecutor(max_workers=n_process) as executor:
            future_to_file = {
                executor.submit(
                    partial(execute_shell_script, self.shell_logger),
                    f"/home/ubuntu/Genomics/Tools/fastq_processing/filtering_scripts/filter_match_paired_fastq.sh \
                        {file_path} \
                        {related_file_path}",
                ): Path(str(file_path).removesuffix(".fastq.gz"))
                for (file_path, related_file_path) in paired_files_to_filter
            }

            for future in as_completed(future_to_file):
                self.base_logger.info(
                    f"Completed splitting for sample {future_to_file[future]}"
                )

        if checks:
            parent_folder = fastq_path_list[0].parent
            execute_shell_script(
                self.shell_logger,
                f"/home/ubuntu/Genomics/Tools/data_processing/check_corrupted_compression.sh \
                    {parent_folder.resolve()}",
            )
            execute_shell_script(
                self.shell_logger,
                f"python /home/ubuntu/Genomics/Tools/fastq_processing/filtering_scripts/compare_fastq_pairs.py \
                    {parent_folder.resolve()}",
            )

    def _process_nucleotide_input_file(
        self, nucleotide_sequences: Union[str, List[str], Path]
    ) -> Path:
        # Check if nucleotide_sequences is a path to an existing file
        if (
            isinstance(nucleotide_sequences, (str, pathlib.PosixPath))
            and Path(nucleotide_sequences).is_file()
        ):
            # Read the contents of the file into the list 'sequences'
            with open(nucleotide_sequences, "r", encoding="utf-8") as file:
                sequences = [line.strip() for line in file]
        else:
            # Convert a single string to a list
            sequences = ensure_list(nucleotide_sequences)

        # Create a temporary file to store the nucleotide sequences
        temp_sequences_path = write_to_temp_file(sequences, suffix=".txt")

        self.base_logger.info(
            f"Processing {'single' if len(sequences) == 1 else 'multiple'} sequence(s).\n"
            f"{sequences[0] if len(sequences) == 1 else ''}\n"
            f"Nucleotide sequences stored in {temp_sequences_path}"
        )
        return temp_sequences_path

    def _process_fastq_input_file(self, fastq_input: Path) -> list[Path]:
        """
        Processes a file to extract FASTQ file paths.

        If the file is a single FASTQ file (ending in .fastq or .fastq.gz),
        returns a list with this file.
        Otherwise, assumes the file is a CSV/TSV/TXT file with lines containing
        FASTQ file paths, detects the delimiter, and identifies the correct field
        based on the format of FASTQ file paths.

        :param file_path: Path to the FASTQ file or a CSV/TSV/TXT file.
        :return: List of FASTQ file paths.
        """

        if fastq_input.is_file():
            self.base_logger.info("FASTQ input is a file.")

            # Check if the file path is a direct path to a FASTQ file
            if fastq_input.suffix in (".fastq", ".fastq.gz"):
                fastq_paths = [fastq_input]
            else:
                # Process as a CSV/TSV/TXT file
                with open(fastq_input, "r", encoding="utf-8") as file:
                    # Detect delimiter based on file extension or file content
                    delimiter = detect_delimiter(fastq_input, file)
                    reader = csv.reader(file, delimiter=delimiter)
                    fastq_paths = []
                    fastq_pattern = re.compile(
                        r"^(?:\/|\.\/|\.\.\/)?(?:[\w-]+\/)*(?:[\w-]+\.)?fastq(\.gz)?$"
                    )

                    for row in reader:
                        # Find the field that matches the FASTQ file path pattern
                        for field_val in row:
                            if fastq_pattern.match(field_val):
                                fastq_paths.append(Path(field_val).resolve())
                                break

        elif fastq_input.is_dir():
            fastq_paths = sorted(fastq_input.glob("*.fastq*"))
            self.base_logger.info("FASTQ input is a directory.")
        else:
            raise ValueError("Invalid fastq_input. Must be a file or directory path.")

        check_integrity_fastq_files(fastq_paths)

        if (
            len(
                {str(path) for path in fastq_paths}.intersection(
                    {str(get_paired_filename(path)) for path in fastq_paths}
                )
            )
        ) > 0:
            self.base_logger.error(
                "Invalid set of input FASTQs: some samples have BOTH pairs in the list."
                "Should only have one file for paired-end files: bash script takes care of other."
            )
            raise ValueError

        self.base_logger.info(f"Number of FASTQ files to process: {len(fastq_paths)}")
        if len(fastq_paths) == 1:
            self.base_logger.info(f"FASTQ File: {fastq_paths[0]}")

        return fastq_paths
