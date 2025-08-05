"""
Module for analyzing sequence reads containing a specific anchor across multiple
samples simultaneously.
"""

import logging
import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Optional

import pandas as pd
from attrs import define, field

from Tools.analysis_tools import create_or_load_logger
from Tools.splash_tools.splash_analysis.read_sequence_map import ReadAnchorMapper

DNA_NUC = "ACGTN"
COLOR_SCHEME = {
    "A": "darkgreen",
    "C": "blue",
    "G": "darkorange",
    "T": "red",
    "N": "black",
}


@define(kw_only=True)
class AnchorSequencesAnalysis:
    """
    Main class that combines ReadSequenceMapper outputs across multiple samples.

    Args:
        fastq_path_series (pd.Series): pd.Series containing FASTQ paths. Index corresponds
            to SRR accession value.
        anchor_list (list[str]): List of anchors of interest.
        base_log_level (int): Default=40. Logger level.
    """

    fastq_path_series: pd.Series = field()

    anchor_to_sample_to_readseq_counter: dict[str, dict[str, Counter[str]]] = field(
        init=False, factory=dict
    )

    base_log_level: int = field(default=40)
    base_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.base_log_level
        )

    @staticmethod
    def _aux_sequence_mapper(
        fastq_path: Path, anchor_list: list[str]
    ) -> ReadAnchorMapper:
        """
        Auxiliary function to extract from a FASTQ file a mapping anchor -> read sequence
        using attribute seq_to_readseq_mapping from an instance of ReadSequenceMapper.

        Args:
            fastq_path (Path): Path to FASTQ file
            anchor_list (list[str]): List of anchors to extract

        Returns:
            read_anchor_mapper (ReadAnchorMapper): ReadAnchorMapper for the given fastq file
                and anchor list. From there obtain dictionary where keys are anchors
                from anchor_list, and values are lists of read sequences from the FASTQ file
                that have been selected as containing the anchor.

        """
        read_anchor_mapper = ReadAnchorMapper(fastq_path=fastq_path)
        read_anchor_mapper.map_reads_to_anchors(anchor_list)

        return read_anchor_mapper

    def create_readseq_counter(
        self,
        anchor_list: list[str],
        n_process: int = 8,
    ) -> dict[str, float]:
        """
        Adds key,values to the main dict. key=anchors.
        Function executed when instantiating the AnchorSequencesAnalysis class that generates
        a mapping anchor -> dict[sample, list read_sequence]. This method stores
        a nested dict where keys are anchors, like in seq_to_readseq_mapping attribute
        from ReadSequenceMapper, but values, instead of being directly lists of read sequences,
        are dicts where keys are samples and then values are those lists of read sequences.
        """

        sample_to_anchor_to_readseq_dict: dict[str, dict[str, list[str]]] = {}
        out = {}

        with ProcessPoolExecutor(max_workers=n_process) as executor:
            # Extract seq_to_readseq_mapping attributes for each sample in parallel.
            futures = {
                executor.submit(
                    self._aux_sequence_mapper,
                    fastq_path=fastq_path,
                    anchor_list=anchor_list,
                ): srr_accession
                for (srr_accession, fastq_path) in self.fastq_path_series.items()
            }
            # Store output in dict[sample_id, dict[anchor, list[read sequence]]]
            for future in as_completed(futures):
                try:
                    sample_to_anchor_to_readseq_dict[futures[future]] = (
                        result := future.result()
                    ).anchor_to_readseq_dict  # Retrieve the result or re-raise exception

                    num = len(list(result.read_occurrences_per_anchor(anchor_list).index))
                    den = len(result.read_to_anchor_dict.keys()) + len(
                        result.reads_without_anchor
                    )
                    out[futures[future]] = num / den
                    self.base_logger.info(
                        f"Mapping reads->anchors for sample {futures[future]}\n"
                        f"Unique reads mapped to some anchor in list: {num}/{den} = {num/den}"
                    )
                except subprocess.CalledProcessError as e:
                    self.base_logger.error(
                        f"Command execution failed with return code {e.returncode}: {e.stderr}"
                    )
                except OSError as e:
                    self.base_logger.error(f"OS error: {e.strerror}")
                except (
                    Exception  # pylint: disable=W0718
                ) as e:  # A fallback for unexpected exceptions; use sparingly
                    self.base_logger.error(f"Unexpected error: {str(e)}")

        found_anchors = set(
            anchor
            for anchor_to_readseq_dict in sample_to_anchor_to_readseq_dict.values()
            for anchor in anchor_to_readseq_dict.keys()
        )
        if not found_anchors.issubset(set(anchor_list)):
            self.base_logger.error(
                "The set of found anchors contains anchors not requested.\n"
                f"Unexpected anchors: {found_anchors.difference(set(anchor_list))}"
            )
            raise ValueError
        if len(missing_anchors := set(anchor_list).difference(found_anchors)) > 0:
            self.base_logger.warning(
                "Some requested anchors were not found in any sample.\n"
                f"Missing anchors: {missing_anchors}"
            )

        # Flip the nested structure of the dictionary and store in seq_to_sample_to_readseq_dict.
        for anchor in anchor_list:
            self.anchor_to_sample_to_readseq_counter[anchor] = {
                srr_accession: Counter(anchor_to_readseq_dict[anchor])
                for (
                    srr_accession,
                    anchor_to_readseq_dict,
                ) in sample_to_anchor_to_readseq_dict.items()
            }

        return out

    def get_merged_encoding_from_anchor(
        self,
        anchor: str,
        selected_srr_accession: Optional[list[str]] = None,
        character_base: str = DNA_NUC,
    ) -> pd.DataFrame:
        """
        Wrapper function around get_sample_to_counter_dict_from_anchor and then
        merge_encode sequence_list.

        Args:
            anchor (str): Same as get_sample_to_counter_dict_from_anchor.
            selected_srr_accession (Optional[list[str]]): Same as
            get_sample_to_counter_dict_from_anchor.
            character_base (str): String containing all possible characters in read sequences.

        Returns:
            merged_encoded_df (pd.DataFrame): Columns are characters from character_base, index
                are integer positions where anchor starts at 0. Values are occurrences of characters
                at each position across all reads in the counter (with multiplicity from counter).
        """

        # Check validity of sample list input.
        if selected_srr_accession is not None:
            if not set(selected_srr_accession).issubset(
                set(self.fastq_path_series.index)
            ):
                self.base_logger.error(
                    "Requested SRR accessions not in originally provided fastq path list: "
                    f"{set(selected_srr_accession).difference(set(self.fastq_path_series.index))}"
                )
                raise ValueError
        else:
            selected_srr_accession = list(self.fastq_path_series.index)

        # Check validity anchor input.
        if anchor not in self.anchor_to_sample_to_readseq_counter.keys():
            self.base_logger.error(
                f"Requested anchor {anchor} has not been used to generate a readseq counter."
            )
            raise ValueError

        # Sum counters across all samples in provided list.
        aggregated_counter: Counter[str] = sum(
            [
                self.anchor_to_sample_to_readseq_counter[anchor][srr_accession]
                for srr_accession in selected_srr_accession
            ],
            Counter(),
        )

        out = merge_encode_sequence_list(
            aggregated_counter, anchor, self.base_logger, character_base
        )

        return out

    def _aux_flattened_encoding(
        self,
        sample_counter: Counter[str],
        srr_accession: str,
        anchor: str,
        character_base: str,
    ) -> pd.DataFrame:
        if sample_counter.total() > 0:
            # Build flattened encoding matrix and add srr_accession as top level in index.
            sample_flattened_encoding_matrix = build_flattened_encoding_matrix(
                sample_counter,
                anchor,
                character_base,
            )
            sample_flattened_encoding_matrix.index = pd.MultiIndex.from_product(
                [[srr_accession], sample_flattened_encoding_matrix.index],
                names=["srr_accession"] + sample_flattened_encoding_matrix.index.names,
            )
            return sample_flattened_encoding_matrix

        return pd.DataFrame()

    def get_sample_flattened_encoding_matrix(
        self,
        anchor: str,
        selected_srr_accession: Optional[list[str]] = None,
        character_base: str = DNA_NUC,
        n_process: int = 8,
    ) -> pd.DataFrame:
        """
        Wrapper function around get_sample_to_counter_dict_from_anchor and then
        merge_encode sequence_list.

        Args:
            anchor (str): Same as get_sample_to_counter_dict_from_anchor.
            selected_srr_accession (Optional[list[str]]): Same as
            get_sample_to_counter_dict_from_anchor.
            character_base (str): String containing all possible characters in read sequences.

        Returns:
            sample_flattened_encoding_matrix (pd.DataFrame): Index has 2 levels: srr_accession
                and read index (standard range). Columns have 2 levels: position (range derived
                from encode_sequence index and nucleotide from encode_sequence columns). Values
                are int, encoding counter value.
        """

        # Check validity of sample list input.
        if selected_srr_accession is not None:
            if not set(selected_srr_accession).issubset(
                set(self.fastq_path_series.index)
            ):
                self.base_logger.error(
                    "Requested SRR accessions not in originally provided fastq path list: "
                    f"{set(selected_srr_accession).difference(set(self.fastq_path_series.index))}"
                )
                raise ValueError
        else:
            selected_srr_accession = list(self.fastq_path_series.index)

        # Check validity anchor input.
        if anchor not in self.anchor_to_sample_to_readseq_counter.keys():
            self.base_logger.error(
                f"Requested anchor {anchor} has not been used to generate a readseq counter."
            )
            raise ValueError

        out_list = []

        with ProcessPoolExecutor(max_workers=n_process) as executor:
            # Extract seq_to_readseq_mapping attributes for each sample in parallel.
            futures = [
                executor.submit(
                    self._aux_flattened_encoding,
                    sample_counter=self.anchor_to_sample_to_readseq_counter[anchor][
                        srr_accession
                    ],
                    srr_accession=srr_accession,
                    anchor=anchor,
                    character_base=character_base,
                )
                for srr_accession in selected_srr_accession
            ]
            # Store output in dict[sample_id, dict[anchor, list[read sequence]]]
            for future in as_completed(futures):
                try:
                    out_list.append(
                        future.result()
                    )  # Retrieve the result or re-raise exception
                except subprocess.CalledProcessError as e:
                    self.base_logger.error(
                        f"Command execution failed with return code {e.returncode}: {e.stderr}"
                    )
                except OSError as e:
                    self.base_logger.error(f"OS error: {e.strerror}")
                except (
                    Exception  # pylint: disable=W0718
                ) as e:  # A fallback for unexpected exceptions; use sparingly
                    self.base_logger.error(f"Unexpected error: {str(e)}")

        return pd.concat(out_list).fillna(0).sort_index(axis=1)


def build_flattened_encoding_matrix(
    combined_counter: Counter[str],
    anchor: str,
    character_base: str,
) -> pd.DataFrame:
    """
    Convert counters from get_sample_to_counter_dict_from_anchor into a flattened
    multidimensional array.

    Args:
        combined_counter (Counter[str]): Counter of reads (potentially aggregated across
            samples). Current use: output of get_sample_to_counter_dict_from_anchor.
        anchor (str): Anchor of interest. Required for encode_sequence centering.
        character_base (str): String containing all possible characters in read sequences.
    Returns:
        flattened_encoding_df (pd.DataFrame): Index is standard range across reads in counter.
            Columns is multi-index with position derived from encode_sequence and nucleotide.
            Values are int (one non-zero per top level column index indicating position), with
            multiplicity equal to the counter value.
    """

    return (
        pd.concat(
            [
                (
                    encode_sequence(read_sequence, anchor, character_base)
                    .melt(ignore_index=False)
                    .reset_index(drop=False)
                    .set_index(["index", "variable"])
                ).T
                * counter
                for read_sequence, counter in combined_counter.items()
            ]
        )
        .reset_index(drop=True)
        .sort_index(axis=1)
        .fillna(0)
    )


def encode_sequence(
    sequence: str,
    anchor: Optional[str] = None,
    character_base: str = DNA_NUC,
) -> pd.DataFrame:
    """
    Given a sequence representing a read, convert it to a binary dataframe where
    each column corresponds to a possible character in the string and rows correspond
    to the position.
    Eg. columns = ['A', 'C', 'G', 'T'], rows = [0,1,2,..., 34,35]

    Additionally, if anchor is provided, then dataframe is reindexed so that 0 corresponds
    to the start of the anchor: rows = [-10,-9,...,0,1,2,...,24,25] where anchor starts at 0.

    Args:
        sequence (str): Read sequence to encode.
        anchor (str): Anchor sequence in sequence. Align indexing so that the anchor starts at 0.
        character_base (str): String containing all possible characters in read sequences.
            Defines columns of the output dataframe.

    Returns:
        encoded_df (pd.DataFrame): Encoded dataframe. Contains only binary values. sum(axis=1)==1.
    """

    sequence = str(sequence).upper()

    if not (sequence_nuc := set(sequence)).issubset(set(character_base)):
        raise ValueError(
            (
                f"Sequence contains nucleotides {sequence_nuc.difference(set(character_base))}"
                f"not included in the nucleotide list {set(character_base)}."
            )
        )

    if anchor and (anchor not in sequence):
        raise ValueError(
            f"Provided anchor {anchor} is not contained in sequence {sequence}."
        )

    encoded_sequence = pd.DataFrame(
        data=0, index=range(len(sequence)), columns=list(set(character_base))
    )
    for i, nucleotide in enumerate(sequence):
        encoded_sequence.at[i, nucleotide] += 1

    if anchor:
        encoded_sequence.index = encoded_sequence.index - sequence.index(anchor)

    return encoded_sequence


def merge_encode_sequence_list(
    sequence_list: list[str] | Counter[str],
    anchor: str,
    logger: logging.Logger,
    character_base: str = DNA_NUC,
) -> pd.DataFrame:
    """
    Aggregate (by summing) encoded dataframes from multiple sequences into single dataframe.
    Sequences can be provided either as a list of sequences or a counter object.

    Args:
        sequence_list (list[str] | Counter): Read sequences (provided as a raw list or
            a Counter) to encode in dataframe.
        anchor (str): Anchor of interest.
        logger (logging.Logger): Logger
        character_base (str): String containing all possible characters in read sequences.
            Defines columns of the output dataframe.

    Returns:
        encoded_df (pd.DataFrame): Encoded combined Counter. Columns=character_base,
            index=integer positions (relative to anchor start). Values are integers,
            combined counts across counter items.
    """

    if sum(Counter(sequence_list).values()) == 0:
        logger.error("Counter is empty.")
        raise ValueError

    out = pd.DataFrame()

    for sequence, counter in Counter(sequence_list).items():
        if counter == 0:
            continue
        out = out.add(
            encode_sequence(sequence, anchor, character_base) * counter, fill_value=0
        )

    if (out.sum(axis=1) < 1).any():
        logger.error("Positions (ie. rows) in merged encoding contain 0 counts.")
        raise ValueError

    if out.loc[range(len(anchor))].melt()["value"].nunique() != 2:
        logger.error(
            "Encoding of anchor portion of reads does not contain only anchor sequences"
        )

    return out
