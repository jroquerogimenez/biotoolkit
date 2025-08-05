import logging
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import pysam
from attrs import define, field
from matplotlib import pyplot as plt
from mlxtend.preprocessing import TransactionEncoder
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage
from scipy.spatial.distance import pdist, squareform

from Tools.analysis_tools import create_or_load_logger
from Tools.splash_tools.splash_analysis.splash_analysis_tools import (
    calculate_similarity_scores,
)
from Tools.splash_tools.splash_execute.splash_aux import str_to_path


@define
class ReadAnchorMapper:
    """
    A class to map reads to sequences and vice versa from a FASTQ file.
    """

    fastq_path: Path = field(converter=str_to_path)

    # From reads to anchors
    read_to_anchor_dict: Dict[str, List[str]] = field(factory=lambda: defaultdict(list))
    # From anchors to reads
    anchor_to_read_dict: Dict[str, List[str]] = field(factory=lambda: defaultdict(list))
    # From anchors to read sequences
    anchor_to_readseq_dict: Dict[str, List[str]] = field(
        factory=lambda: defaultdict(list)
    )
    # List reads without any anchor
    reads_without_anchor: list[str] = field(factory=list)

    base_log_level: int = field(default=40)
    base_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.base_log_level
        )

    def map_reads_to_anchors(self, anchor_list: list[str]) -> None:
        """
        Maps each read in a FASTQ file to provided anchors, building reverse mappings as well.

        Args:
            anchor_list (List[str]): The anchors to search within the reads.
        """
        with pysam.FastxFile(str(self.fastq_path)) as fastq_file:  # pylint: disable=E1101
            for entry in fastq_file:
                if ((read_sequence := entry.sequence) is None) or (
                    (read_name := entry.name) is None
                ):
                    self.base_logger.warning(
                        "Missing read sequence or read name for current entry."
                    )
                    continue

                if found_strings := [s for s in anchor_list if s in read_sequence]:
                    self.read_to_anchor_dict[read_name] = found_strings
                    for s in found_strings:
                        self.anchor_to_read_dict[s].append(read_name)
                        self.anchor_to_readseq_dict[s].append(read_sequence)
                else:
                    self.base_logger.warning(
                        f"Read {read_name} did not contain any sequence from the provided list."
                    )
                    self.reads_without_anchor.append(read_name)

        if (
            len(
                anchors_without_read := set(anchor_list).difference(
                    set(self.anchor_to_read_dict.keys())
                )
            )
            > 0
        ):
            self.base_logger.warning(
                f"Some anchors provided never show up in any read:\n {anchors_without_read}"
            )

    def generate_cooccurrence_matrix(self, anchor_list: list[str]) -> pd.DataFrame:
        """
        Build symmetric integer matrix that contains in cell (i,j) the number of times
        anchors i and j occur simultaneously.
        """

        anchor_cooccurrence_counts_mat = pd.DataFrame(
            data=0,
            columns=anchor_list,
            index=anchor_list,
        )

        for anchor in anchor_list:

            try:
                cooccurring_anchor_mapping = {
                    read: list(
                        set(self.read_to_anchor_dict[read]).intersection(set(anchor_list))
                    )
                    for read in self.anchor_to_read_dict[anchor]
                }
            except KeyError:
                self.base_logger.info(
                    f"Anchor {anchor} is not present in any reads of the FASTQ file."
                )
                continue

            te = TransactionEncoder()

            cooccurring_anchor_series = pd.DataFrame(
                data=te.fit_transform(list(cooccurring_anchor_mapping.values())),
                columns=te.columns_,
            ).sum()

            anchor_cooccurrence_counts_mat.loc[
                anchor, cooccurring_anchor_series.index
            ] = cooccurring_anchor_series

        try:
            assert anchor_cooccurrence_counts_mat.transpose().equals(
                anchor_cooccurrence_counts_mat
            )
        except AssertionError as e:
            self.base_logger.error(
                "Error while building the cooccurrence matrix: not symmetric.\n"
                f"Matrix shape: {anchor_cooccurrence_counts_mat.shape}\n"
                f"Matrix index/cols:\n {anchor_cooccurrence_counts_mat.index}\n"
                f"{anchor_cooccurrence_counts_mat.columns}\n"
                f"Both index/cols should equal the input anchor_list (len={len(anchor_list)}): \n"
                f"{anchor_list}\n"
                f"Matrix: {anchor_cooccurrence_counts_mat}"
            )
            raise ValueError from e

        return anchor_cooccurrence_counts_mat

    def normalize_cooccurence_matrix(
        self, cooccurrence_matrix: pd.DataFrame
    ) -> pd.DataFrame:
        """
        Normalize matrix so that each row contains the fraction of times a given anchor (column)
        shows up concurrently to the anchor in row. Diagonals must always == 1.
        """

        return cooccurrence_matrix.divide(
            pd.Series(
                index=cooccurrence_matrix.index,
                data=np.maximum(np.diag(cooccurrence_matrix.values), 1),
            ),
        )

    def anchor_occurrences_per_read(self, read_list: list[str]) -> pd.Series:
        """
        Given a list of reads, generate a pd.Series by extracting all sequences that
        are included in any read from such list and counting the number of occurrences.
        """

        anchor_list = [
            anchor for read in read_list for anchor in self.read_to_anchor_dict[read]
        ]

        return pd.Series(Counter(anchor_list))

    def read_occurrences_per_anchor(self, anchor_list: list[str]) -> pd.Series:
        """
        Given a list of sequences, generate a pd.Series by extracting all reads that
        contain any sequence from such list and counting the number of occurrences.
        """
        read_list = [
            read for anchor in anchor_list for read in self.anchor_to_read_dict[anchor]
        ]

        return pd.Series(Counter(read_list))

    def select_representative_anchor_from_cluster(
        self, cluster_of_anchors_df: pd.DataFrame
    ) -> pd.DataFrame:
        """
        Pick for each cluster the anchor with highest number of reads.

        Input:
            cluster_of_anchors_series: pd.DataFrame(index=range(len()),
            columns=['anchor', 'cluster_id'])

        Output:
            out: pd.DataFrame with additional columns ['counts', 'maximum']
            for each anchor, counts how many reads contain such anchor.
            for each cluster_id, maximum is the bool indicating that that anchor has maximal counts.


        """
        out = pd.concat(
            [
                cluster_of_anchors_df,
                cluster_of_anchors_df["anchor"]
                .apply(lambda u: len(self.anchor_to_read_dict[u]))
                .rename("counts"),
            ],
            axis=1,
        )
        out = pd.concat(
            [
                out,
                out.groupby("cluster_id")["counts"]
                .transform(
                    lambda u: (u == u.max()) * ((u == u.max()) >= (u == u.max()).cumsum())
                )
                .rename("maximum"),
            ],
            axis=1,
        )

        return out

    def select_representative_anchors_by_cooccurrence(
        self,
        anchor_list: list[str],
        clustering_param: float,
        plot_dendrogram: bool = False,
    ) -> pd.DataFrame:

        out = (
            self.select_representative_anchor_from_cluster(
                clustering_anchors_by_cooccurrence(
                    self.normalize_cooccurence_matrix(
                        self.generate_cooccurrence_matrix(anchor_list=anchor_list)
                    ),
                    clustering_param=clustering_param,
                    plot_dendrogram=plot_dendrogram,
                )
            )
            .query("maximum == True")["anchor"]
            .to_list()
        )

        return out

    def select_representative_anchors_by_similarity(
        self,
        anchor_list: list[str],
        clustering_param: float,
        plot_dendrogram: bool = False,
    ) -> pd.DataFrame:

        out = (
            self.select_representative_anchor_from_cluster(
                clustering_anchors_by_similarity(
                    list_anchors_to_cluster=anchor_list,
                    clustering_param=clustering_param,
                    plot_dendrogram=plot_dendrogram,
                )
            )
            .query("maximum == True")["anchor"]
            .to_list()
        )

        return out


def clustering_anchors_by_cooccurrence(
    cooccurence_matrix: pd.DataFrame,
    clustering_param: float,
    plot_dendrogram: bool = False,
) -> pd.DataFrame:
    """
    Given a similarity matrix in the form of a cooccurrence matrix (either raw counts
    or ratios), compute hierarchical clustering, optionally plot dendrogram, and
    return dict where values are clustered sequences.
    """

    linkage_matrix = linkage(pdist(cooccurence_matrix), method="single")
    clusters = fcluster(linkage_matrix, clustering_param, criterion="distance")

    if plot_dendrogram:
        fig, ax = plt.subplots(figsize=(12, 40))

        _ = dendrogram(
            linkage_matrix,
            labels=cooccurence_matrix.columns,
            orientation="right",
            color_threshold=clustering_param,
            ax=ax,
        )
        _ = fig.suptitle("Cooccurrence based clustering.")
        fig.tight_layout()

    out = (
        pd.Series(index=cooccurence_matrix.columns, data=clusters, name="cluster_id")
        .reset_index()
        .rename(columns={"index": "anchor"})
    )

    return out


def clustering_anchors_by_similarity(
    list_anchors_to_cluster: list[str],
    clustering_param: float,
    plot_dendrogram: bool = False,
) -> dict[str, list[str]]:
    """
    Clustering based on anchor similarity. Same input/output
    as clustering_anchors_by_cooccurrence.
    """

    linkage_matrix = linkage(
        squareform(
            calculate_similarity_scores(list_anchors_to_cluster, max_offset=10),
            "single",
        )
    )
    clusters = fcluster(linkage_matrix, clustering_param, criterion="distance")

    if plot_dendrogram:
        fig, ax = plt.subplots(figsize=(12, 40))
        _ = dendrogram(
            linkage_matrix,
            labels=list_anchors_to_cluster,
            orientation="right",
            color_threshold=clustering_param,
            ax=ax,
        )
        _ = fig.suptitle("anchor similarity based clustering.")
        fig.tight_layout()

    out = (
        pd.Series(index=list_anchors_to_cluster, data=clusters, name="cluster_id")
        .reset_index()
        .rename(columns={"index": "anchor"})
    )

    return out


# cluster_similarity_matrix_dict = OrderedDict()

# for idx_cluster_similarity_matrix, cluster_anchors in clusters_of_anchors_dict.items():
#     cluster_similarity_matrix_dict[idx_cluster_similarity_matrix] = (
#         calculate_similarity_scores(cluster_anchors, max_offset=10)
#     )


# mst_dissimilarity = {
#     idx_cluster_similarity_matrix: MinimalMaxDistancePath(
#         cluster_similarity_matrix, base_log_level=40
#     ).find_max_edge_weight_in_mst()
#     for idx_cluster_similarity_matrix, cluster_similarity_matrix in cluster_similarity_matrix_dict.items()
#     if cluster_similarity_matrix.size > 1
# }

# fig, ax = plt.subplots(figsize=(10, 4), ncols=2)
# _ = sns.histplot([item for item in mst_dissimilarity.values()], bins=100, ax=ax[0])
# _ = sns.scatterplot(
#     x=[item for item in mst_dissimilarity.values()],
#     y=[len(clusters_of_anchors_dict[item]) for item in mst_dissimilarity.keys()],
#     ax=ax[1],
# )
