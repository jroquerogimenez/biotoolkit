import logging
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
from enum import Enum
from pathlib import Path

import pandas as pd
import seaborn as sns
from attrs import define, field
from matplotlib import pyplot as plt

from Tools.analysis_tools import create_or_load_logger
from Tools.splash_tools.splash_analysis.read_sequence_map import ReadAnchorMapper
from Tools.splash_tools.splash_analysis.splash_analysis_tools import (
    calculate_similarity_scores,
)


class FilteringModality(Enum):
    """Enum with currently implemented Splash stages."""

    COOCCURRENCE = "cooccurrence"
    SIMILARITY = "similarity"


@define(kw_only=True)
class AnchorFiltering:
    """ """

    fastq_path_series: pd.Series = field()
    full_anchor_list: list[str] = field()

    read_anchor_mapper_dict: dict[str, ReadAnchorMapper] = field(init=False, factory=dict)

    n_process: int = field(default=8)

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        read_anchor_mapper_dict_tmp: dict[str, ReadAnchorMapper] = {}

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.base_log_level
        )
        self.shell_logger = create_or_load_logger(
            name="ShellLogger", log_level=self.shell_log_level
        )

        with ProcessPoolExecutor(max_workers=self.n_process) as executor:
            # Extract seq_to_readseq_mapping attributes for each sample in parallel.
            futures = {
                executor.submit(
                    self._aux_instantiate_parallel,
                    srr_accession=srr_accession,
                ): srr_accession
                for srr_accession in self.fastq_path_series.index
            }
            # Store output
            for future in as_completed(futures):
                try:
                    self.base_logger.info(
                        f"Completed instantiation of sample {futures[future]}"
                    )
                    read_anchor_mapper_dict_tmp[futures[future]] = future.result()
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

        self.read_anchor_mapper_dict = read_anchor_mapper_dict_tmp

    def _aux_instantiate_parallel(self, srr_accession: str) -> ReadAnchorMapper:
        out = ReadAnchorMapper(Path(self.fastq_path_series.loc[srr_accession].values[0]))
        out.map_reads_to_anchors(anchor_list=self.full_anchor_list)
        return out

    def filter_anchors(
        self,
        srr_accession: str,
        modality: FilteringModality,
        anchor_to_filter_list: list[str],
        clustering_param: float = 1.0,
        plot_dendrogram: bool = False,
    ) -> list[str]:

        read_sequence_mapper = self.read_anchor_mapper_dict[srr_accession]

        if modality == FilteringModality.COOCCURRENCE:
            filtered_anchors = (
                read_sequence_mapper.select_representative_anchors_by_cooccurrence(
                    anchor_list=anchor_to_filter_list,
                    clustering_param=clustering_param,
                    plot_dendrogram=plot_dendrogram,
                )
            )

        if modality == FilteringModality.SIMILARITY:
            filtered_anchors = (
                read_sequence_mapper.select_representative_anchors_by_similarity(
                    anchor_list=anchor_to_filter_list,
                    clustering_param=clustering_param,
                    plot_dendrogram=plot_dendrogram,
                )
            )

        if self.base_log_level < 20:
            self.log_fractions_filter(
                srr_accession=srr_accession,
                anchor_to_filter_list=anchor_to_filter_list,
                filtered_anchors=filtered_anchors,
            )

        return filtered_anchors

    def log_fractions_filter(
        self,
        srr_accession: str,
        anchor_to_filter_list: list[str],
        filtered_anchors: list[str],
    ) -> None:

        if srr_accession not in self.read_anchor_mapper_dict.keys():
            self.base_logger.error(
                f"Sample {srr_accession} does not belong to the initial set of processed samples."
            )
            raise ValueError

        if not set(filtered_anchors).issubset(set(anchor_to_filter_list)):
            self.base_logger.error(
                "filtered_anchors must be a subset of anchor_to_filter_list."
                f"{set(filtered_anchors).difference(set(anchor_to_filter_list))}"
            )

        read_sequence_mapper = self.read_anchor_mapper_dict[srr_accession]

        seen_reads = read_sequence_mapper.read_occurrences_per_anchor(
            filtered_anchors
        ).index
        all_reads = read_sequence_mapper.read_to_anchor_dict.keys()
        all_anchors = read_sequence_mapper.anchor_to_read_dict.keys()

        print(
            f"Filtered sequences are {len(filtered_anchors)}/{len(anchor_to_filter_list)} = "
            f"{len(filtered_anchors) / len(anchor_to_filter_list):.3f}"
            " initial list of anchors to filter.\n"
            f"Filtered sequences are {len(filtered_anchors)}/{len(all_anchors)} = "
            f"{len(filtered_anchors) / len(all_anchors):.3f}"
            " all anchors available in mapper after instantiation.\n"
            f"Filtered reads are {len(seen_reads)}/{len(all_reads)} = "
            f"{len(seen_reads) / len(all_reads):.3f} total reads in the fastq file."
        )

        _ = sns.heatmap(calculate_similarity_scores(filtered_anchors))
        plt.show()
