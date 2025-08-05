import pandas as pd

from Tools.splash_tools.splash_target.string_reconstruction import reconstruct_string


def prepare_plot_pair(anchor_df_in: pd.DataFrame) -> pd.DataFrame:

    anchor_df = anchor_df_in.copy()

    if (
        len(
            shared_alignment_hit_id := list(
                set(
                    anchor_df.query("target_in_TSC == True")["alignment_hit_id"]
                ).intersection(
                    set(anchor_df.query("target_in_TSC == False")["alignment_hit_id"])
                )
            )
        )
        == 0
    ):
        return pd.DataFrame()

    anchor_df = anchor_df.query(f"alignment_hit_id == '{shared_alignment_hit_id[0]}'")

    anchor_df = anchor_df.loc[
        (
            anchor_df["hsp_subject_start"]
            - anchor_df.loc[anchor_df["target_in_TSC"], "hsp_subject_start"].values[0]
        ).abs()
        < 1000
    ]

    if len(anchor_df) == 1:
        return pd.DataFrame()

    anchor_df = anchor_df.groupby("target_in_TSC").apply(lambda u: u.iloc[0])

    anchor_df = anchor_df.sort_values("target_in_TSC").reset_index(drop=True)

    if anchor_df["hsp_subject_start"].iloc[0] > anchor_df["hsp_subject_end"].iloc[0]:
        anchor_df["hsp_subject_start"] = -anchor_df["hsp_subject_start"]

    min_subject_start = anchor_df["hsp_subject_start"].min()
    # gap = anchor_df["hsp_subject_start"] - min_subject_start
    anchor_df["hsp_subject_aligned"] = anchor_df.apply(
        lambda u: f"{' ' * int(u['hsp_subject_start'] - min_subject_start)}{u['hsp_subject']}",
        axis=1,
    )
    anchor_df["hsp_query_aligned"] = anchor_df.apply(
        lambda u: f"{' ' * int(u['hsp_subject_start'] - min_subject_start)}{u['hsp_query']}",
        axis=1,
    )
    anchor_df["hsp_match_aligned"] = anchor_df.apply(
        lambda u: f"{' ' * int(u['hsp_subject_start'] - min_subject_start)}{u['hsp_match']}",
        axis=1,
    )
    anchor_df["sequence_aligned"] = anchor_df.apply(
        lambda u: f"{' ' * int(u['hsp_subject_start'] - min_subject_start)}{u['sequence']}",
        axis=1,
    )
    reconstructed_subject = reconstruct_string(
        anchor_df["hsp_subject"].iloc[0], anchor_df["hsp_subject"].iloc[1]
    )

    anchor_df["reconstructed_subject"] = reconstructed_subject

    return anchor_df


def plot_pair(anchor_df: pd.DataFrame) -> None:

    print("\n\n\n")
    print(anchor_df["anchor"].unique())
    print("\n")
    print(anchor_df["hsp_query_aligned"].iloc[0])
    print(anchor_df["hsp_match_aligned"].iloc[0])
    print(anchor_df["reconstructed_subject"].unique()[0])
    print(anchor_df["hsp_match_aligned"].iloc[1])
    print(anchor_df["hsp_query_aligned"].iloc[1])
    # print(
    #     prepared_anchor_df.loc[
    #         prepared_anchor_df["target_in_TSC"] is True, "sequence_aligned"
    #     ].values[0]
    # )
    # return prepared_anchor_df['hsp_subject'].values
