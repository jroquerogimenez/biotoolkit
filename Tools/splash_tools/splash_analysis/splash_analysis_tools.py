"""
Python toolkit for analyzing SPLASH outputs.

"""

import difflib
import itertools
import logging
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Callable, Dict, List, Optional

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt
from matplotlib.patches import Patch

# from pathlib import Path
# from scipy.cluster.hierarchy import fcluster, linkage
# from scipy.spatial.distance import squareform


def exists_common_substring(
    str1: str, str2: str, initial_overlap: Optional[int] = None
) -> Optional[int]:
    """
    Testing if two strings are translation one of another.
    """
    if initial_overlap is None:
        initial_overlap = np.minimum(len(str1) // 2, len(str2) // 2)

    if ((delta := str2.find(str1[:initial_overlap])) >= 0) and (
        str2[delta : (np.minimum(len(str2) - delta, len(str1)) + delta)]
        == str1[: (np.minimum(len(str2) - delta, len(str1)))]
    ):
        return delta

    elif ((delta := str1.find(str2[:initial_overlap])) >= 0) and (
        str1[delta : (np.minimum(len(str1) - delta, len(str2)) + delta)]
        == str2[: (np.minimum(len(str1) - delta, len(str2)))]
    ):
        return -delta

    else:
        return None


def is_periodic_string(string: str) -> Optional[int]:
    """
    Testing if the string has a cyclic pattern
    """
    if ((delta := exists_common_substring(string, string[1:])) is None) or (delta < 0):
        return None
    else:
        return delta + 1


def pairwise_comparison_anchor_all_targets(
    anchor1: pd.Series, anchor2: pd.Series, num_most_freq_target: int = 2
) -> bool:
    """
    Returning boolean indicating whether
    all three strings (anchor, most_freq_target_1, most_freq_target_2)
    across two anchors are all obtained through the same translation.
    """
    if (delta := exists_common_substring(anchor1.name, anchor2.name)) is None:
        return False

    out = True
    for most_freq_target_idx in np.arange(1, num_most_freq_target + 1):
        out = out and (
            delta
            == exists_common_substring(
                anchor1[f"most_freq_target_{most_freq_target_idx}"],
                anchor2[f"most_freq_target_{most_freq_target_idx}"],
            )
        )
        if not out:
            break

    return out


def pairwise_comparison_anchor_fraction_of_targets(
    anchor1: pd.Series, anchor2: pd.Series, num_most_freq_target: int = 2
) -> float:
    """
    Returning fraction of total number of targets that are obtained through the
    same translation as the indexes.
    """
    if (delta := exists_common_substring(anchor1.name, anchor2.name)) is None:
        return 0

    out = 0
    for most_freq_target_idx in np.arange(1, num_most_freq_target + 1):
        out += int(
            delta
            == exists_common_substring(
                anchor1[f"most_freq_target_{most_freq_target_idx}"],
                anchor2[f"most_freq_target_{most_freq_target_idx}"],
            )
        )

    return out / num_most_freq_target


def find_all_string_comparison_matches(
    strings: List[str],
    string_comparison: Callable[[str, str], bool],
    max_search: Optional[int] = None,
) -> pd.Series:
    """
    This function finds all the strings that come
    after a given string (str1) for which string_comparison
    returns true, and returns a pandas Series where
    the index are all the strings from the initial list,
    with the values being the original string "str1" for the matching strings.
    If no match is found, the value is None.
    It does not overwrite existing values in the Series.

    :param strings: An ordered list of strings to compare.
    :param string_comparison: A function that takes two strings and returns a boolean.
    :return: A pandas Series with all strings as index and
    the original string as values for the matches.
    """
    match_dict: Dict[str, Optional[str]] = {
        string: None for string in strings
    }  # Initialize all strings with None

    for i, str1 in enumerate(strings):
        last_search = (
            len(strings)
            if max_search is None
            else np.minimum(len(strings), i + 1 + max_search)
        )
        for str2 in strings[i + 1 : last_search]:
            if match_dict[str2] is None and string_comparison(str1, str2):
                match_dict[str2] = str1

    return pd.Series(match_dict, index=strings)


def compare_anchor_df_all_targets(
    anchor_df: pd.DataFrame, max_search: Optional[int] = None
) -> pd.Series:
    """
    Wrapper combining the pairwise splash anchor comparison
    with the looping function find_all_string_comparison_matches
    """
    return find_all_string_comparison_matches(
        list(anchor_df.index),
        (
            lambda str1, str2: pairwise_comparison_anchor_all_targets(
                anchor_df.loc[str1], anchor_df.loc[str2]
            )
        ),
        max_search,
    )


def compare_anchor_df_at_least_one_target(
    anchor_df: pd.DataFrame,
    max_search: Optional[int] = None,
    num_most_freq_target: int = 2,
) -> pd.Series:
    """
    Wrapper combining the pairwise splash anchor comparison
    with the looping function find_all_string_comparison_matches
    """
    return find_all_string_comparison_matches(
        list(anchor_df.index),
        (
            lambda str1, str2: pairwise_comparison_anchor_fraction_of_targets(
                anchor_df.loc[str1], anchor_df.loc[str2], num_most_freq_target
            )
            > 0
        ),
        max_search,
    )


def compare_anchor_df_index_only(
    anchor_df: pd.DataFrame, max_search: Optional[int] = None
) -> pd.Series:
    """
    Wrapper combining the pairwise splash anchor index only comparison
    with the looping function find_all_string_comparison_matches
    """
    return find_all_string_comparison_matches(
        list(anchor_df.index),
        (lambda str1, str2: exists_common_substring(str1, str2) is not None),
        max_search,
    )


def truncate_splash_anchor(anchor: pd.Series, delta: int) -> pd.Series:
    """
    Auxiliary function that truncates a SPLASH anchor provided as a pd.Series
    by a given positive delta value.
    """

    if delta < 0:
        raise ValueError(f"Delta value is negative: {delta}")
    if delta >= len(anchor.name):
        raise ValueError(
            f"Delta {delta} is larger than the anchor length {len(anchor.name)}."
        )

    out = anchor.copy()
    out.name = out.name[delta:]
    out[["most_freq_target_1", "most_freq_target_2"]] = (
        out["most_freq_target_1"][delta:],
        out["most_freq_target_2"][delta:],
    )

    return out


assert exists_common_substring("TATTTTACGGAGACCAGAAATGA", "ACATATTTTACGGAGACCAG") == 3
assert exists_common_substring("TATTTTA", "ACATATTTTACGGAGACCAG") == 3
assert exists_common_substring("ACATATTTTACGGAGACCAG", "TATTTTACGGAGACCAGAAATGA") == -3
assert exists_common_substring("TATTTTACGGAGACCAGAAATGA", "TATTTTACGGAGACCAG") == 0
assert exists_common_substring("TATTTTACGGAGACCAG", "TATTTTACGGAGACCAGAAATGA") == 0
assert exists_common_substring("T", "TATTTTACGGAGACCAGAAATGA") == 0
assert exists_common_substring("", "TATTTTACGGAGACCAGAAATGA") == 0
assert exists_common_substring("TATTTAGACCAG", "TATTTTACGGAGACCAGAAATGA") is None
assert exists_common_substring("TATTTAGACCAG", "TTGA") is None

assert is_periodic_string("AAGAAGAAGAAGA") == 3
assert is_periodic_string("AAAAAAAA") == 1
assert is_periodic_string("AAAAGAAAA") == 5
assert is_periodic_string("AAAAGAAAAG") == 5
assert is_periodic_string("AAAAGAAAAT") is None
assert is_periodic_string("AAAGAAAGAAAGAAAGA") == 4
assert is_periodic_string("AAGAAAGAAAGAAAGA") == 4
assert is_periodic_string("AGAAAGAAAGAAAGA") == 4
assert is_periodic_string("TATATATATAT") == 2
assert is_periodic_string("GGGGGGGCCGGCGGCGGCGGCGACTCT") is None

anchor_1 = pd.Series(
    data={
        "most_freq_target_1": "GGGGGGGCCGGCGGCGGCGGCGACTCT",
        "most_freq_target_2": "GGGAGATCGGAAGAGCGTCGTGTAGGG",
    },
    name="CCGGTGGGGCGGGGGGCCCGGACACTC",
)
anchor_2 = pd.Series(
    data={
        "most_freq_target_1": "GGGCCGGCGGCGGCGGCGACTCTGGAC",
        "most_freq_target_2": "AGATCGGAAGAGCGTCGTGTAGGGAAA",
    },
    name="TGGGGCGGGGGGCCCGGACACTCGGGG",
)
anchor_3 = pd.Series(
    data={
        "most_freq_target_1": "GGGGGCCGGCGGCGGCGGCGACTCTGG",
        "most_freq_target_2": "GAGATCGGAAGAGCGTCGTGTAGGGAA",
    },
    name="GGTGGGGCGGGGGGCCCGGACACTCGG",
)
anchor_4 = pd.Series(
    data={
        "most_freq_target_1": "GGGGGCCGGCGGCGGCGGCGACTCTGG",
        "most_freq_target_2": "GAGATCGGAACGTCGTGTAGGGAA",
    },
    name="GGTGGGGCGGGGGGCCCGGACACTCGG",
)
anchor_5 = pd.Series(
    data={
        "most_freq_target_1": "GGGGGCCGGCGGCGACTCTGG",
        "most_freq_target_2": "GAGATCGGAAGAGCGTCGTGTAGGGAA",
    },
    name="GGTGGGGCGGGGGGCCCGGACACTCGG",
)

assert pairwise_comparison_anchor_all_targets(anchor_1, anchor_3)
assert not pairwise_comparison_anchor_all_targets(anchor_2, anchor_3)
assert not pairwise_comparison_anchor_all_targets(anchor_1, anchor_4)
assert not pairwise_comparison_anchor_all_targets(anchor_1, anchor_5)


assert truncate_splash_anchor(anchor_1, 2).name == "GGTGGGGCGGGGGGCCCGGACACTC"


def check_anchor_containing_poly_a(
    anchor: pd.Series, num_most_freq_target: int = 2
) -> bool:
    """
    If an anchor contains targets that encode an APA event, then the
    anchor should not contain a beginning of polyA tail
    """

    if not anchor.name.endswith("AAAAA"):
        return False

    for most_freq_target_idx in np.arange(1, num_most_freq_target + 1):
        if (
            anchor[f"most_freq_target_{most_freq_target_idx}"].count("A")
            / len(anchor[f"most_freq_target_{most_freq_target_idx}"])
            > 0.9
        ):
            return True

    return False


def plot_differential_anchor(
    contingency_table: pd.DataFrame,
    metadata_df: pd.DataFrame,
    labeling_covariates: list[str],
    anchor: Optional[str] = None,
    savefig_path: Optional[str] = None,
) -> None:
    contingency_table = pd.concat(
        [
            contingency_table,
            pd.DataFrame(
                0,
                index=metadata_df.index.difference(contingency_table.index),
                columns=contingency_table.columns,
            ),
        ]
    )
    contingency_table.index = contingency_table.index.str.replace(
        r"_[12]$", "", regex=True
    )
    contingency_table_normalized = contingency_table.divide(
        contingency_table.sum(axis=1), axis=0
    ).fillna(0)

    lut = {}
    for covariate in list(labeling_covariates):
        lut[covariate] = dict(
            zip(
                metadata_df[covariate].unique(),
                sns.color_palette("tab20", metadata_df[covariate].nunique()),
            )
        )
    all_color_dict = {}
    for covariate_dict in lut.values():
        all_color_dict.update(covariate_dict)
    row_colors = metadata_df[labeling_covariates].map(lambda u: all_color_dict[u])

    g = sns.clustermap(
        contingency_table_normalized.loc[
            :,
            contingency_table_normalized.max(axis=0)
            > contingency_table_normalized.max(axis=0).quantile(0.9),
        ],
        row_colors=row_colors,
        figsize=(36, 12),
    )

    for idx_covariate, covariate in enumerate(list(labeling_covariates)):
        legend_elements = [
            Patch(facecolor=lut[covariate][label], label=label)
            for label in lut[covariate]
        ]
        _ = g.figure.legend(
            handles=legend_elements,
            title=covariate,
            loc="upper left",
            bbox_to_anchor=(0, 0.2 * idx_covariate),
        )
    if anchor is not None:
        plt.title(anchor)

    if savefig_path is not None:
        g.savefig(savefig_path, format="pdf", bbox_inches="tight")


# Assuming the base_logger is defined elsewhere in your application
base_logger = logging.getLogger("my_custom_logger")


def calculate_similarity_scores(
    strings: list[str],
    logger: logging.Logger = base_logger,
    max_offset: int = 1,
    n_process: int = 1,
) -> np.ndarray:
    """
    Calculate the pairwise similarity scores between a list of strings using difflib.

    Args:
        strings (list[str]): A list of strings for which to calculate similarity scores.

    Returns:
        np.ndarray: A square matrix of pairwise similarity scores.
    """
    base_logger.info("Calculating pairwise similarity scores.")
    size = len(strings)
    # Initialize a matrix to store similarity scores
    similarity_scores = np.zeros((size, size), dtype=float)
    dict_scores = {}

    def aux_generate_score(i: int, j: int) -> float:
        # Calculate similarity ratio using difflib
        score_composite_left = [
            difflib.SequenceMatcher(None, strings[i][offset:], strings[j]).ratio()
            for offset in np.arange(max_offset)
        ]
        score_composite_right = [
            difflib.SequenceMatcher(None, strings[i], strings[j][offset:]).ratio()
            for offset in np.arange(max_offset)
        ]
        return np.max([score_composite_left, score_composite_right])

    with ThreadPoolExecutor(max_workers=n_process) as executor:
        # Submit tasks to the executor
        futures = {
            executor.submit(
                aux_generate_score,
                i=i,
                j=j,
            ): (i, j)
            for (i, j) in itertools.combinations(range(size), 2)
        }
        # Wait for the futures to complete and handle results/errors
        for future in as_completed(futures):
            try:
                dict_scores[futures[future]] = (
                    future.result()
                )  # Retrieve the result or re-raise exception
            except subprocess.CalledProcessError as e:
                logger.error(
                    f"Command execution failed with return code {e.returncode}: {e.stderr}"
                )
            except OSError as e:
                logger.error(f"OS error: {e.strerror}")
            except (
                Exception  # pylint: disable=W0718
            ) as e:  # A fallback for unexpected exceptions; use sparingly
                logger.error(f"Unexpected error: {str(e)}")

    for idx_score, score in dict_scores.items():
        similarity_scores[idx_score[0], idx_score[1]] = 1 - score
        similarity_scores[idx_score[1], idx_score[0]] = 1 - score

    base_logger.info("Pairwise similarity scores calculation completed.")
    return similarity_scores


# def calculate_similarity_scores(strings: list[str], max_offset: int = 1) -> np.ndarray:
#     """
#     Calculate the pairwise similarity scores between a list of strings using difflib.

#     Args:
#         strings (list[str]): A list of strings for which to calculate similarity scores.

#     Returns:
#         np.ndarray: A square matrix of pairwise similarity scores.
#     """
#     base_logger.info("Calculating pairwise similarity scores.")
#     size = len(strings)
#     # Initialize a matrix to store similarity scores
#     similarity_scores = np.zeros((size, size), dtype=float)

#     for i in range(size):
#         for j in range(i + 1, size):
#             # Calculate similarity ratio using difflib
#             score_composite_left = [
#                 difflib.SequenceMatcher(None, strings[i][offset:], strings[j]).ratio()
#                 for offset in np.arange(max_offset)
#             ]
#             score_composite_right = [
#                 difflib.SequenceMatcher(None, strings[i], strings[j][offset:]).ratio()
#                 for offset in np.arange(max_offset)
#             ]
#             score = np.max([score_composite_left, score_composite_right])
#             similarity_scores[i, j] = 1 - score
#             similarity_scores[j, i] = 1 - score

#     base_logger.info("Pairwise similarity scores calculation completed.")
#     return similarity_scores


# def cluster_strings_with_similarity(strings: list[str], threshold: float) -> np.ndarray:
#     """
#     Cluster strings based on their similarity scores using hierarchical clustering.

#     Args:
#         strings (list[str]): A list of strings to cluster.
#         threshold (float): The threshold for forming clusters, adjusted for similarity scores.

#     Returns:
#         np.ndarray: An array indicating the cluster assignment for each string.
#     """
#     base_logger.info("Starting the clustering process with similarity scores.")
#     similarity_scores = calculate_similarity_scores(strings)
#     # Convert similarity scores to distances
#     distances = similarity_scores
#     # Convert the distances matrix into a condensed form required by `linkage`
#     condensed_distances = squareform(distances)
#     # Perform hierarchical clustering
#     Z = linkage(condensed_distances, "single")
#     # Form clusters
#     clusters = fcluster(Z, threshold, criterion="distance")

#     base_logger.info("Clustering process with similarity scores completed.")
#     return Z, clusters


# def aggregate_itemsets(
#     frequent_itemsets_per_file: Dict[Path, pd.DataFrame]
# ) -> List[Set[str]]:
#     """
#     Aggregates itemsets from all samples into a list of sets.

#     Args:
#         frequent_itemsets_per_file (Dict[Path, pd.DataFrame]):
#         Mapping from file paths to DataFrames of frequent itemsets.

#     Returns:
#         List[Set[str]]: A list where each element is a set of sequences from a frequent itemset.
#     """
#     all_itemsets: List[Set[str]] = []
#     for _, df in frequent_itemsets_per_file.items():
#         for itemset in df["itemsets"]:
#             all_itemsets.append(set(itemset))
#     return all_itemsets


# def jaccard_similarity(set1: Set[str], set2: Set[str]) -> float:
#     """Compute the Jaccard similarity between two sets."""
#     intersection = len(set1.intersection(set2))
#     union = len(set1.union(set2))
#     return intersection / union if union != 0 else 0


# def compute_similarity_matrix(itemsets: List[Set[str]]) -> np.ndarray:
#     """
#     Compute a similarity matrix for a list of itemsets.

#     Args:
#         itemsets (List[Set[str]]): A list of sets, each representing an itemset.

#     Returns:
#         np.ndarray: A square matrix of distances between itemsets.
#     """
#     num_itemsets = len(itemsets)
#     distance_matrix = np.zeros((num_itemsets, num_itemsets))

#     for i in range(num_itemsets):
#         for j in range(i, num_itemsets):
#             similarity = jaccard_similarity(itemsets[i], itemsets[j])
#             distance = 1 - similarity  # Convert similarity to distance
#             distance_matrix[i, j] = distance_matrix[j, i] = distance

#     return distance_matrix


# def cluster_itemsets(distance_matrix: np.ndarray, threshold: float = 0.5) -> np.ndarray:
#     """
#     Cluster itemsets based on the distance matrix.

#     Args:
#         distance_matrix (np.ndarray): A square matrix of distances between itemsets.
#         threshold (float): The threshold to control the clustering granularity.

#     Returns:
#         np.ndarray: An array of cluster labels for each itemset.
#     """
#     condensed_matrix = squareform(distance_matrix)
#     linkage_matrix = linkage(condensed_matrix, "ward")
#     cluster_labels = fcluster(linkage_matrix, t=threshold, criterion="distance")
#     return cluster_labels


# def select_representatives(
#     cluster_labels: np.ndarray, itemsets: List[Set[str]]
# ) -> List[Set[str]]:
#     """
#     Selects a representative itemset for each cluster.

#     Args:
#         cluster_labels (np.ndarray): Array of cluster labels.
#         itemsets (List[Set[str]]): The original list of itemsets.

#     Returns:
#         List[Set[str]]: A list of representative itemsets, one for each cluster.
#     """
#     representatives: List[Set[str]] = []
#     for label in set(cluster_labels):
#         # Find indices of itemsets in this cluster
#         indices = [i for i, lbl in enumerate(cluster_labels) if lbl == label]
#         # Select the first itemset as the representative for simplicity
#         # This could be enhanced to select based on other criteria
#         representative = itemsets[indices[0]]
#         representatives.append(representative)
#     return representatives
