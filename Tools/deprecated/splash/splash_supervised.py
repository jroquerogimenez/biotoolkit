import argparse
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from statsmodels.formula.api import glm
from statsmodels.genmod.families import Binomial

# Set up argument parser
parser = argparse.ArgumentParser(
    description="Process input parameters for RNA editing script."
)
parser.add_argument("num_bins", type=int, help="Number of bins")
parser.add_argument(
    "sample_name_to_id_mapping",
    type=str,
    help="Path to the sample name to ID mapping file",
)
parser.add_argument("satc_dump_path", type=str, help="Path to the SATC dump")
parser.add_argument(
    "satc_dir", type=str, default="/usr/local/bin/satc_dump", help="SATC directory"
)
parser.add_argument("anchors_file", type=str, help="Path to the anchors file")
parser.add_argument("directory", type=str, help="Directory path")
parser.add_argument("metadata_file", type=str, help="Path to the metadata file")
parser.add_argument("run_name", type=str, help="Name of the run")
# parser.add_argument(
#     "anchor_sample_fraction_cutoff",
#     type=float,
#     help="Cutoff for the minimum fraction of samples for each anchor",
# )
# parser.add_argument(
#     "num_anchors_for_supervised_test",
#     type=int,
#     help="Maximum number of anchors to be tested",
# )

# Parse arguments
args = parser.parse_args()

# Create directory for supervised analysis files
# os.makedirs(
#     os.path.join(args.directory, args.run_name + "_supervised_metadata"), exist_ok=True
# )
Path(args.directory, f"{args.run_name}_supervised_metadata").mkdir(
    parents=True, exist_ok=True
)

Path(args.directory, f"{args.run_name}_supervised_metadata", "plots").mkdir(
    parents=True, exist_ok=True
)


# Reading metadata and sample conversion files
# metadata = pd.read_csv(args.metadata_file, sep="\t")
# sample_name_id_conversion = pd.read_csv(
#     args.sample_name_to_id_mapping, sep="\t", header=None
# )
# Assuming the first two columns of metadata are what you need
# metadata = pd.read_csv(args.metadata_file, sep="\t", usecols=[0, 1])
# metadata.columns = ["sample_name", "group"]

metadata = pd.read_csv(
    args.metadata_file, sep="\t", usecols=[0, 1], names=["sample_name", "group"], header=0
)

# Read sample name ID conversion and merge with metadata
sample_name_id_conversion = pd.read_csv(
    args.sample_name_id_file, header=0, names=["sample_name", "sample_id"]
)

# Merging with sample name ID conversion
# sample_name_id_conversion.columns = ["sample_name", "sample_id"]
metadata = pd.merge(
    metadata, sample_name_id_conversion, how="left", on="sample_name"
).dropna(subset=["sample_id"])

# Selecting anchors for the supervised GLM
anchors = pd.read_csv(
    args.anchors_file,
    sep="\t",
)

# anchors = pd.read_csv(
#     args.anchors_file,
#     sep="\t",
#     usecols=[
#         "anchor",
#         "effect_size_bin",
#         "number_nonzero_samples",
#         "most_freq_target_1",
#         "cnt_most_freq_target_1",
#         "most_freq_target_2",
#         "cnt_most_freq_target_2",
#         "avg_hamming_distance_max_target",
#     ],
# )
# Filter and sort the DataFrame in a single operation
# anchors = anchors[
#     (
#         anchors["number_nonzero_samples"]
#         > (
#             anchors["number_nonzero_samples"].max(skipna=True)
#             * args.anchor_sample_fraction_cutoff
#         )
#     )
#     & (anchors["avg_hamming_distance_max_target"] > 5)
# ].sort_values(by="effect_size_bin", ascending=False)


# max_sample_num = anchors["number_nonzero_samples"].max(skipna=True)
# anchors = anchors[
#     (
#         anchors["number_nonzero_samples"]
#         > (max_sample_num * args.anchor_sample_fraction_cutoff)
#     )
#     & (anchors["avg_hamming_distance_max_target"] > 5)
# ]
# anchors.sort_values(by="effect_size_bin", ascending=False, inplace=True)
# selected_anchors = anchors.head(min(args.num_anchors_for_supervised_test, len(anchors)))


# Writing selected anchors to a file
# selected_anchors_file = os.path.join(
#     args.directory, args.run_name + "_supervised_metadata", "selected_anchors_GLMnet.txt"
# )
# selected_anchors["anchor"].to_csv(
#     selected_anchors_file, sep="\t", index=False, header=False
# )
selected_anchors_file = (
    Path(args.directory)
    / f"{args.run_name}_supervised_metadata"
    / "selected_anchors_GLMnet.txt"
)

anchors["anchor"].to_csv(
    selected_anchors_file,
    sep="\t",
    index=False,
    header=False,
)

# Running satc_dump to get counts for the selected anchors
for counter in range(args.num_bins):
    try:
        subprocess.run(
            f"{args.satc_dump_path} \
            --anchor_list {selected_anchors_file} \
            {args.satc_dir}/bin{counter}.satc \
            {args.directory}/{args.run_name}_supervised_metadata/satcOut{counter}.tsv",
            shell=True,
            check=True,
        )
    except subprocess.CalledProcessError as e:
        # Handle the error
        print(f"An error occurred: {e}. Command output: {e.stderr}")

# Reading in satcOut files generated by satc_dump
# satc_out_pattern = os.path.join(
#     args.directory, args.run_name + "_supervised_metadata", "satcOut*"
# )
# satc_out_files = glob.glob(satc_out_pattern)
# directory_path = Path(args.directory) / f"{args.run_name}_supervised_metadata"
# satc_out_files = list(directory_path.glob("satcOut*"))

# # Concatenating the data from all satcOut files
# counts = pd.DataFrame()
# for file in satc_out_files:
#     temp_df = pd.read_csv(file, sep="\t", header=None)
#     counts = pd.concat([counts, temp_df])
#     print(satc_out_files.index(file) + 1)  # Printing the counter

# # Renaming columns in counts DataFrame
# counts.columns = ["sample_id", "anchor", "target", "count"]

counts = pd.concat(
    [
        pd.read_csv(
            file, sep="\t", header=None, names=["sample_id", "anchor", "target", "count"]
        )
        for file in list(
            Path(args.directory, f"{args.run_name}_supervised_metadata").glob("satcOut*")
        )
    ],
    ignore_index=True,
)


# Merging counts with metadata
counts = pd.merge(counts, metadata, how="left", left_on="sample_id", right_on="sample_id")


# Initialize a DataFrame to keep GLM information
GLM_output_df = pd.DataFrame()

# Perform GLM for each selected anchor
for counter in range(len(anchors)):
    try:
        anchor_interest = anchors.iloc[counter]["anchor"]
        counts_anchor = counts[counts["anchor"] == anchor_interest]
        counts_anchor["target_count"] = counts_anchor.groupby("target")[
            "count"
        ].transform("sum")
        top_two_targets = counts_anchor.drop_duplicates("target").nlargest(
            2, "target_count"
        )["target"]
        counts_anchor = counts_anchor[counts_anchor["target"].isin(top_two_targets)]

        counts_anchor["anchor_count_per_sample"] = counts_anchor.groupby(
            ["anchor", "sample_name"]
        )["count"].transform("sum")
        counts_anchor["fraction"] = (
            counts_anchor["count"] / counts_anchor["anchor_count_per_sample"]
        )

        counts_anchor_reshape = counts_anchor.pivot(
            index="sample_name", columns="target", values="fraction"
        ).fillna(0)
        counts_anchor_reshape.columns = ["target1_frac", "target2_frac"]
        counts_anchor_reshape["sample_name"] = counts_anchor_reshape.index

        sample_names = pd.DataFrame(counts_anchor_reshape["sample_name"])
        sample_names = sample_names.merge(
            counts_anchor[["sample_name", "group"]].drop_duplicates(),
            left_on="sample_name",
            right_on="sample_name",
            how="left",
        )
        sample_names["class"] = pd.factorize(sample_names["group"])[0]

        counts_anchor_reshape = counts_anchor_reshape.drop(columns=["sample_name"])

        regression_formula = "class ~ target1_frac + target2_frac"
        glmnet_model = glm(
            formula=regression_formula,
            data=counts_anchor_reshape.join(sample_names["class"]),
            family=Binomial(),
        ).fit()

        # Check and plot if the largest coefficient is greater than 1
        if np.max(np.abs(glmnet_model.params)) > 1:
            # Prepare data for output
            GLM_output_df_anchor = pd.DataFrame(
                {
                    "anchor": [anchor_interest],
                    "GLM_coefficients": [str(glmnet_model.params.tolist())],
                    "largest_GLM_coefficient": [np.max(np.abs(glmnet_model.params))],
                }
            )
            GLM_output_df = pd.concat([GLM_output_df, GLM_output_df_anchor])

            # Generate and write plots for the anchor
            fig, axes = plt.subplots(nrows=2, ncols=1, figsize=(8, 12))
            sns.boxplot(
                x="group",
                y="target1_frac",
                data=counts_anchor_reshape.join(sample_names),
                ax=axes[0],
            )
            sns.scatterplot(
                x="target1_frac",
                y="target2_frac",
                hue="group",
                data=counts_anchor_reshape.join(sample_names),
                ax=axes[1],
            )
            plt.savefig(
                Path(
                    args.directory,
                    f"{args.run_name}_supervised_metadata",
                    "plots",
                    f"{anchor_interest}.pdf",
                )
            )
            plt.close(fig)

    except Exception as e:
        print(f"ERROR: {e}")

# Write GLM output to a file
GLM_output_df.to_csv(
    Path(
        args.directory, f"{args.run_name}_supervised_metadata", "GLM_supervised_file.tsv"
    ),
    sep="\t",
    index=False,
)
