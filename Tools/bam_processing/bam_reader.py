import logging
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, Iterator, List

import pandas as pd
from Bio.Seq import Seq
from pysam import AlignedSegment, AlignmentFile  # pylint: disable=no-name-in-module

# Assuming base_logger is already defined
base_logger = logging.getLogger(__name__)


def dict_of_dfs_to_df_with_key_column(
    data: Dict[str, pd.DataFrame], key_column_name: str
) -> pd.DataFrame:
    """
    Converts a dictionary of pandas DataFrames into a single DataFrame, adding a column with the dictionary keys.

    Args:
        data: A dictionary where keys are strings and values are pandas DataFrames.
        key_column_name: The name of the new column to be added to the resulting DataFrame,
                         which will contain the dictionary keys.

    Returns:
        A pandas DataFrame containing the data from all DataFrames in the input dictionary,
        with an additional column named `key_column_name` containing the original keys.
    """
    # Initialize an empty list to store DataFrames with the new column
    dfs_with_key = []

    # Iterate through each key-value pair in the dictionary
    for key, df in data.items():
        # Make a copy of the DataFrame to avoid modifying the original
        df_copy = df.copy()
        # Add the new column with the key
        df_copy[key_column_name] = key
        # Append the modified DataFrame to the list
        dfs_with_key.append(df_copy)

    # Concatenate all DataFrames in the list into a single DataFrame
    result_df = pd.concat(dfs_with_key, ignore_index=True)

    return result_df


class BAMReader:
    def __init__(self, bam_path: Path):
        """
        Initialize the BAMReader with the path to a BAM file.

        Args:
            bam_path (Path): Path to the BAM file.
        """
        self.bam_path = bam_path

    def find_reads_with_sequence(self, sequence: str) -> Iterator[AlignedSegment]:
        """
        Yield reads from the BAM file that contain a given nucleotide sequence.

        Args:
            sequence (str): Nucleotide sequence to search for in reads.

        Returns:
            Iterator[AlignedSegment]: An iterator over reads containing the sequence.
        """
        rev_comp_sequence = str(Seq(sequence).reverse_complement())
        try:
            base_logger.info(f"Searching for sequence in BAM file: {sequence}")
            with AlignmentFile(str(self.bam_path), "rb") as bam_file:
                for read in bam_file:
                    if (
                        sequence in read.query_sequence
                        or rev_comp_sequence in read.query_sequence
                    ):
                        yield read
        except FileNotFoundError:
            base_logger.error(f"BAM file not found: {self.bam_path}")
            raise
        except Exception as e:
            base_logger.error(f"Error processing BAM file: {e}")
            raise

    def reads_to_dataframe(self, reads: Iterator[AlignedSegment]) -> pd.DataFrame:
        """
        Convert an iterator of AlignedSegment objects into a pandas DataFrame.

        Args:
            reads (Iterator[AlignedSegment]): Iterator over reads.

        Returns:
            pd.DataFrame: DataFrame containing 'read_name', 'flag', 'chromosome',
                          'start', 'cigar' and 'query_sequence'.
        """
        data = [
            (
                read.query_name,
                read.flag,
                read.reference_name,
                read.reference_start,
                read.cigarstring,
                read.query_sequence,
            )
            for read in reads
        ]

        return pd.DataFrame(
            data,
            columns=[
                "read_name",
                "flag",
                "chromosome",
                "start",
                "cigar",
                "query_sequence",
            ],
        )

    def sequence_to_dataframe(self, sequence: str) -> pd.DataFrame:
        """Wrapper around previous functions."""
        return self.reads_to_dataframe(self.find_reads_with_sequence(sequence=sequence))

    def process_sequences_parallel(self, sequences: List[str]) -> pd.DataFrame:
        """
        Process multiple nucleotide sequences in parallel, returning a dictionary where
        each key is a sequence and its value is the corresponding dataframe of reads.

        Args:
            sequences (List[str]): List of nucleotide sequences to process.

        Returns:
            Dict[str, pd.DataFrame]: A dictionary with sequences as keys and dataframes as values.
        """
        results = {}
        with ProcessPoolExecutor() as executor:
            future_to_sequence = {
                executor.submit(
                    self.sequence_to_dataframe,
                    seq,
                ): seq
                for seq in sequences
            }
            for future in as_completed(future_to_sequence):
                sequence = future_to_sequence[future]
                try:
                    results[sequence] = future.result()
                except Exception as exc:  # pylint: disable=broad-exception-caught
                    base_logger.error(
                        f"Sequence processing generated an exception: {exc}"
                    )
        out = dict_of_dfs_to_df_with_key_column(results, "anchor")
        return out

    def post_process_sequences(self, sequence_anchor_df: pd.DataFrame) -> pd.DataFrame:
        pass
