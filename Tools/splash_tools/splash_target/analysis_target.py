import pickle as pkl
import re
from typing import Optional

import logomaker
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt
from matplotlib.axes import Axes

from Tools.splash_tools.splash_analysis.anchor_read_combination import (
    COLOR_SCHEME,
    AnchorSequencesAnalysis,
)
from Tools.splash_tools.splash_analysis.contingency_analysis import (
    ContingencyTableAnalysis,
)


def plot_colored_boxes_with_labels(labels: list[str], colors: list[tuple[float]]) -> None:
    """
    Plot colored boxes with labels on top.

    Args:
        labels (list): A list of labels for the boxes.
    """
    _, ax = plt.subplots()

    # Set the limits to adjust spacing
    ax.set_xlim(0, len(labels))
    ax.set_ylim(0, 1)

    # Turn off the axes
    ax.axis("off")

    for i, (label, color) in enumerate(zip(labels, colors[: len(labels)])):
        # Plot each box
        rect = plt.Rectangle((i, 0), 1, 1, color=color)
        ax.add_patch(rect)

        # Add label on top
        ax.text(
            i + 0.5,
            0.5,
            label,
            ha="center",
            va="center",
            color="black",
            rotation=90,
            fontsize=12,
            fontweight="bold",
        )

    plt.show()


def plot_from_sequence_to_extract(
    subsetted_flattened_encoding_matrix: pd.DataFrame,
    table_analysis: ContingencyTableAnalysis,
    anchor_to_plot: str,
    sample_metadata_df: pd.DataFrame,
) -> None:
    _, ax = plt.subplots(figsize=(60, 8), nrows=2, sharex=True)

    _ = generate_sequence_logo(
        subsetted_flattened_encoding_matrix.stack("index").groupby(level=2).sum(),
        normalize_input=False,
        ax=ax[0],
    )

    _ = generate_sequence_logo(
        subsetted_flattened_encoding_matrix.stack("index").groupby(level=2).sum(),
        normalize_input=True,
        ax=ax[1],
    )

    total_anchor_count = (
        table_analysis.contingency_table(anchor_to_plot)
        .sum(axis=1)
        .to_frame("anchor_total_count")
    )
    total_anchor_count.index = [
        re.sub(r"_[12]", "", val) for val in total_anchor_count.index
    ]

    sample_id_to_plot = (
        sample_metadata_df.join(
            subsetted_flattened_encoding_matrix.max(axis=1)
            .groupby(level=0)
            .sum()
            .to_frame("counts")
        )
        .join(total_anchor_count)
        .fillna(0)
    )

    sample_id_to_plot["normalized_counts"] = sample_id_to_plot[
        "counts"
    ] / sample_id_to_plot["anchor_total_count"].apply(lambda u: max(1, u))
    sample_id_to_plot["log1p_counts"] = sample_id_to_plot["counts"].apply(
        lambda u: np.log10(1 + u)
    )

    col_colors = (
        sample_id_to_plot["cell_type"]
        .map(
            dict(
                zip(
                    sample_id_to_plot["cell_type"].unique(),
                    sns.color_palette("husl", sample_id_to_plot["cell_type"].nunique()),
                )
            )
        )
        .to_frame()
        .join(
            sample_id_to_plot["treatment_detail"]
            .map(
                dict(
                    zip(
                        sample_id_to_plot["treatment_detail"].unique(),
                        sns.color_palette(
                            "tab20", sample_id_to_plot["treatment_detail"].nunique()
                        ),
                    )
                )
            )
            .to_frame()
        )
    )

    g = sns.clustermap(
        data=sample_id_to_plot[["log1p_counts", "normalized_counts"]].T,
        row_cluster=False,
        col_cluster=False,
        col_colors=col_colors,
        figsize=(20, 1),
    )
    _ = g.ax_heatmap.tick_params(axis="x", which="major", labelsize=8, labelrotation=90)
    _ = g.ax_heatmap.set_xlabel("")
    _ = g.ax_heatmap.set_ylabel("")
    _ = g.ax_col_colors.set_position(
        [0.05, 0.6, 0.4, 0.4]
    )  # [left, bottom, width, height]
    _ = g.ax_heatmap.set_position([0.05, 0.05, 0.4, 0.4])  # [left, bottom, width, height]
    _ = g.ax_cbar.set_position([0.02, 0.05, 0.01, 0.9])

    plt.show()

    plot_colored_boxes_with_labels(
        sample_id_to_plot["treatment_detail"].unique(),
        sns.color_palette("tab20", sample_id_to_plot["treatment_detail"].nunique()),
    )


def generate_sequence_logo(
    encoded_df: pd.DataFrame,
    anchor_len: int = 27,
    ax: Optional[Axes] = None,
    normalize_input: bool = True,
) -> Axes:
    """
    Generate and display a sequence logo from nucleotide counts.

    Args:
        encoded_df (pd.DataFrame): DataFrame containing the counts
            of nucleotides at each position. Usually output of encode_sequence or
            merge_encode_sequence_list.
        anchor_len (int): Length of anchor. Needed for highlighting anchor sequence.
    """

    if normalize_input:
        encoded_norm_df = process_encoding(encoded_df)
    else:
        encoded_norm_df = encoded_df

    if ax is None:
        _, ax = plt.subplots(figsize=(60, 8))

    logo = logomaker.Logo(encoded_norm_df, color_scheme=COLOR_SCHEME, ax=ax)
    _ = ax.set_ylabel("")
    _ = ax.set_xlabel("")
    _ = ax.tick_params(axis="x", labelsize=24)
    _ = ax.tick_params(axis="y", labelsize=24)
    _ = ax.axvline(x=-0.5, c="k", linewidth=5)
    _ = ax.axvline(x=anchor_len - 0.5, c="k", linewidth=5)
    _ = ax.set_title(
        (f"Max depth: {encoded_df.loc[encoded_norm_df.index].sum(axis=1).max()}"),
        fontsize=24,
    )
    _ = logo.highlight_position_range(pmin=0, pmax=anchor_len - 1, color="gold")
    if normalize_input:
        _ = sns.lineplot(
            x=encoded_norm_df.index,
            y=encoded_df.loc[encoded_norm_df.index].sum(axis=1)
            / encoded_df.loc[encoded_norm_df.index].sum(axis=1).max(),
            linewidth=10,
            c="k",
            alpha=0.5,
            ax=ax,
        )

    return ax


def extract_most_common_sequence(
    flattened_encoding_matrix: pd.DataFrame,
    n_mismatches: int = 0,
) -> tuple[pd.Index, pd.Series]:
    """
    Given a flattened encoding matrix, extract the sequence derived from
    taking the most common nucleotide at each position, return (if any) all
    those reads that match that sequence (return the index), and return the
    sequence along the counts for each nucleotide of how many such reads overlap
    that position.

    Args:
        flattened_encoding_matrix (pd.DataFrame):

    Returns:
        matching_rows_index (pd.Index):
        sequence_with_coverage (pd.Series):

    """

    max_mask_flattened_encoding_matrix = flattened_encoding_matrix.mul(
        flattened_encoding_matrix.mean()
        == flattened_encoding_matrix.mean().groupby(level=0).transform(max)
    )

    matching_rows = (
        max_mask_flattened_encoding_matrix.sum(axis=1)
        >= flattened_encoding_matrix.sum(axis=1) - n_mismatches
    )

    return matching_rows[matching_rows].index, flattened_encoding_matrix.loc[
        matching_rows[matching_rows].index
    ].sum().groupby(level=0).apply(
        lambda u: pd.Series(data=u.max(), index=pd.Index([u.idxmax()[1]]))
    )


def process_encoding(
    encoded_df: pd.DataFrame,
    min_frac_counts: float = 5e-3,
    normalize: bool = True,
) -> pd.DataFrame:
    """
    Filter and normalize an encoding matrix by removing positions where coverage
    is below a fraction of the maximum coverage.

    Args:
        encoded_df (pd.DataFrame): Encoded combined Counter. Columns=character_base,
            index=integer positions (relative to anchor start). Values are integers,
            combined counts across counter items. Usually output of
            merge_encode_sequence_list.
        min_frac_counts (float): Default=5e-3. Positions (indices) where the total
            number of reads (.sum(axis=1)) is less than min_frac_counts the maximal
            coverage (attained at anchor positions) are dropped from encoded matrix.
        normalize (bool): Default=True. Whether to normalize the dataframe across axis=1
            to generate proportion of characters at any given position.

    Returns:
        processed_df (pd.DataFrame): Transformed dataframe, same columns as input df
            and index is a subset of input df index.
    """

    max_coverage = encoded_df.sum(axis=1).max()

    out = encoded_df.loc[encoded_df.sum(axis=1) > max_coverage * min_frac_counts]

    if normalize:
        out = out.divide(out.sum(axis=1), axis=0)

    return out


def plot_logos_for_anchor(
    anchor_to_plot: str,
    unique_targets: list[str],
    flattened_tsc: pd.DataFrame,
    sample_metadata_df: pd.DataFrame,
    anchor_sequence_analysis: AnchorSequencesAnalysis,
    savefig_path: Optional[str] = None,
) -> None:
    """
    In the context of TSC vs ESC, stack logo plots that contain the relevant sequences
    for the comparative analysis.
    """

    dict_to_dump: dict[str, str] = {}

    fig, ax = plt.subplots(
        figsize=(60, 20 + 10 * len(unique_targets)),
        nrows=2 + len(unique_targets),
        sharex=True,
    )

    # ESC plot
    _ = generate_sequence_logo(
        anchor_sequence_analysis.get_merged_encoding_from_anchor(
            anchor_to_plot,
            sample_metadata_df[sample_metadata_df["source_name"] == "ESC"].index,
        ),
        ax=ax[0],
    )

    esc_sequence = "".join(
        process_encoding(
            anchor_sequence_analysis.get_merged_encoding_from_anchor(
                anchor_to_plot,
                sample_metadata_df[sample_metadata_df["source_name"] == "ESC"].index,
            ),
            min_frac_counts=0.2,
        )
        .idxmax(axis=1)
        .values
    )

    dict_to_dump["esc_sequence"] = esc_sequence

    ax[0].set_title(
        f"Main ESC sequence: {esc_sequence}. {ax[0].get_title()}", fontsize=24
    )

    # Aggregate TSC plot
    _ = generate_sequence_logo(
        anchor_sequence_analysis.get_merged_encoding_from_anchor(
            anchor_to_plot,
            sample_metadata_df[sample_metadata_df["source_name"] == "TSC"].index,
        ),
        ax=ax[1],
    )

    print("check1")
    # Targeted TSC plot
    for idx_target, target in enumerate(unique_targets):

        tsc_unique_encoded_df = sum(
            [
                flattened_row.unstack()
                for _, flattened_row in flattened_tsc.loc[
                    flattened_tsc[
                        [
                            (len(anchor_to_plot) + idx_nuc, nuc)
                            for (idx_nuc, nuc) in enumerate(target)
                        ]
                    ].min(axis=1)
                    >= 1
                ].iterrows()
            ]
        )
        print("check2")

        _ = generate_sequence_logo(
            tsc_unique_encoded_df,
            anchor_len=len(anchor_to_plot) + len(target),
            ax=ax[2 + idx_target],
        )

        tsc_sequence = "".join(
            process_encoding(tsc_unique_encoded_df, min_frac_counts=0.2)
            .idxmax(axis=1)
            .values
        )

        dict_to_dump[f"tsc_sequence_{idx_target}"] = tsc_sequence

        ax[2 + idx_target].set_title(
            f"Target: {tsc_sequence}. {ax[2 + idx_target].get_title()}", fontsize=24
        )

    _ = fig.suptitle(f"Anchor {anchor_to_plot}.", fontsize=30)
    fig.tight_layout(pad=4)
    print("save")
    if savefig_path:
        fig.savefig(savefig_path, format="pdf", bbox_inches="tight")
        with open(f"{savefig_path}.pkl", "wb") as f:
            pkl.dump(dict_to_dump, f)

    plt.close()
