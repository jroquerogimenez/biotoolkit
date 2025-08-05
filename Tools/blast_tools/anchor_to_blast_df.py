import logging
import pickle as pkl
import sys
import tempfile
import warnings
from typing import cast

import numpy as np
import pandas as pd

from Tools.splash_tools.splash_analysis.anchor_read_combination import (
    AnchorSequencesAnalysis,
)
from Tools.splash_tools.splash_target.analysis_target import extract_most_common_sequence

warnings.simplefilter(action="ignore", category=FutureWarning)
sys.path.append("/home/ubuntu/Genomics/")


def build_anchor_to_blast_df(
    anchor: str,
    sample_metadata_df: pd.DataFrame,
    list_tsc_target: list[str],
    list_top_target: list[str],
) -> pd.DataFrame:
    """
    Script that extracts from FASTQ files the most common sequences containing a given
    anchor and a target chosen from either the top most represented targets or the TSC
    specific ones. Computes the flattened encoded matrix and extracts most common sequence.
    """

    if len(list_top_target) == 0 or len(list_tsc_target) == 0:
        raise ValueError

    anchor_sequence_analysis = AnchorSequencesAnalysis(
        fastq_path_series=sample_metadata_df["fastq_1_filepath"],
    )

    anchor_sequence_analysis.create_readseq_counter(anchor_list=[anchor], n_process=1)

    per_sample_flattened_encoding_matrix = (
        anchor_sequence_analysis.get_sample_flattened_encoding_matrix(anchor)
    )

    blast_by_anchor_df = pd.DataFrame(
        columns=["anchor", "target", "target_in_TSC", "sequence"]
    )

    for target in set(list_tsc_target).union(set(list_top_target)):

        sequence_to_extract = anchor + target

        _, most_common_seq = extract_most_common_sequence(
            per_sample_flattened_encoding_matrix.loc[
                per_sample_flattened_encoding_matrix[
                    list(zip(np.arange(len(sequence_to_extract)), sequence_to_extract))
                ].min(axis=1)
                > 0
            ],
            n_mismatches=2,
        )
        most_common_seq = most_common_seq.loc[
            most_common_seq > most_common_seq.max() // 10
        ]

        blast_by_anchor_df.loc[f"{anchor}_{target}"] = pd.Series(
            data=[
                anchor,
                target,
                target in list_tsc_target,
                "".join(most_common_seq.index.get_level_values(1)),
                most_common_seq.max(),
            ],
            index=["anchor", "target", "target_in_TSC", "sequence", "count"],
        )

    return blast_by_anchor_df


if __name__ == "__main__":

    logger = logging.getLogger()

    if len(sys.argv) != 2:
        logger.error("Invalid number of arguments. Expected 1 argument.")
        sys.exit(1)

    input_arg = sys.argv[1]  # Parse the input argument as a string

    try:

        with open(input_arg, "rb") as f:
            input_dict = pkl.load(f)

        anchor_to_blast_df = build_anchor_to_blast_df(
            anchor=(anchor_to_blast := cast(str, input_dict["anchor"])),
            sample_metadata_df=cast(pd.DataFrame, input_dict["sample_metadata_df"]),
            list_tsc_target=cast(list[str], input_dict["list_tsc_target"]),
            list_top_target=cast(list[str], input_dict["list_top_target"]),
        )

        with tempfile.NamedTemporaryFile(
            mode="w+", delete=False, suffix=f"__output_df_anchor_{anchor_to_blast}"
        ) as temp_df_file:
            anchor_to_blast_df.to_pickle(temp_df_file.name)

        print(temp_df_file.name)  # Output the result as a string

    except Exception as e:  # pylint: disable=W0718
        logger.error(f"Error executing function: {e}")
        sys.exit(1)
