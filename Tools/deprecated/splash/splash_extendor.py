import argparse
import os
import re
import subprocess
import time
from typing import Callable

# import numpy as np
import pandas as pd

# from Levenshtein import distance as lev_dist
# from scipy.spatial.distance import hamming
# from sklearn.metrics import pairwise_distances

# Function to calculate Levenshtein distance
# from Levenshtein import distance as lev_dist


# Create the parser
parser = argparse.ArgumentParser(description="Process input arguments for SPLASH.")

# Update arguments
parser.add_argument("anchors_file", help="Path to the anchors file")
parser.add_argument(
    "--effect_size_cutoff",
    type=float,
    help="The effect size cutoff for significant anchors (suggested 0.2)",
)
parser.add_argument(
    "--num_samples_cutoff",
    type=int,
    help="The minimum number of samples for an anchor to be called (suggested 10)",
)
parser.add_argument(
    "--star_executable",
    default="/usr/local/bin/STAR",
    help="Path to STAR executable file",
)
parser.add_argument(
    "--samtools_executable",
    default="/usr/local/bin/samtools",
    help="Path to Samtools executable file",
)
parser.add_argument(
    "--bedtools_executable",
    default="/usr/local/bin/bedtools",
    help="Path to Bedtools executable file",
)
parser.add_argument(
    "--bowtie2_executable",
    default="/usr/bin/bowtie2",
    help="Path to Bowtie2 executable file",
)
parser.add_argument(
    "--star_reference",
    default="/home/ubuntu/Data/Reference/mm39/STAR_index_files",
    help="Path to STAR index files for the reference genome",
)
parser.add_argument(
    "--bowtie2_reference",
    default="/home/ubuntu/Data/Reference/mm39/Bowtie_index_files/",
    help="Path to the Bowtie2 index for the reference genome",
)
parser.add_argument(
    "--bowtie2_univec_index",
    default="/home/ubuntu/Data/Reference/univec/Bowtie_index_files/",
    help="Path to the Bowtie2 index for univec",
)
parser.add_argument(
    "--annotated_splice_juncs_file",
    help="Path to the file containing annotated splice junctions",
)
parser.add_argument(
    "--annotated_exon_boundaries_file",
    help="Path to the file containing annotated exon boundaries",
)
parser.add_argument(
    "--gene_coords_file", help="Path to the file containing gene coordinates"
)
parser.add_argument(
    "--paralogs_file",
    nargs="?",
    default=None,
    help="Path to the file containing list of paralogous genes from reference genome (optional)",
)

# Parse arguments
args = parser.parse_args()

# Assign variables
anchors_file = args.anchors_file
effect_size_cutoff = args.effect_size_cutoff
num_samples_cutoff = args.num_samples_cutoff
star_executable = args.star_executable
samtools_executable = args.samtools_executable
bedtools_executable = args.bedtools_executable
bowtie2_executable = args.bowtie2_executable
star_reference = args.star_reference
bowtie2_reference = args.bowtie2_reference
bowtie2_univec_index = args.bowtie2_univec_index
annotated_splice_juncs_file = args.annotated_splice_juncs_file
annotated_exon_boundaries_file = args.annotated_exon_boundaries_file
gene_coords_file = args.gene_coords_file
paralogs_file = args.paralogs_file


print("----------------  Configuration  ---------------")
for arg, value in vars(args).items():
    print(f"{arg}: {value}")
print("------------------------------------------------", flush=True)


# Assuming anchors_file is already provided through args
print(f"Anchors file: {anchors_file}")

# Start timing the operation
start_time = time.time()
print("reading anchors file")

# Read the anchors file
anchors = pd.read_csv(anchors_file, sep="\t")

# Print the time taken
elapsed_time = time.time() - start_time
print(f"Time taken: {elapsed_time} seconds")


# More renaming and filtering
anchors.rename(
    columns={"M": "anchor_count", "anch_uniqTargs": "num_extendor_per_anchor"},
    inplace=True,
)
# Applying filters
anchors = anchors[
    (anchors["effect_size_bin"] > effect_size_cutoff)
    & (anchors["number_nonzero_samples"] > num_samples_cutoff)
    & ~((anchors["most_freq_target_1"] == "-") | (anchors["most_freq_target_2"] == "-"))
    & (anchors["num_extendor_per_anchor"] > 1)
]
# Ordering
anchors = anchors.sort_values(
    by=["number_nonzero_samples", "anchor", "target_count"],
    ascending=[False, True, False],
)
anchors["extendor_order"] = anchors.groupby("anchor").cumcount() + 1


# Splitting and renaming

anchors_target_1 = (
    anchors.copy()
    .drop(columns=["most_freq_target_2", "cnt_most_freq_target_2"])
    .rename(
        columns={
            "most_freq_target_1": "target",
            "cnt_most_freq_target_1": "target_count",
        },
    )
)

anchors_target_2 = (
    anchors.copy()
    .drop(columns=["most_freq_target_1", "cnt_most_freq_target_1"])
    .rename(
        columns={
            "most_freq_target_2": "target",
            "cnt_most_freq_target_2": "target_count",
        },
    )
)
# Combining datasets
anchors = pd.concat([anchors, anchors_target_2])
anchors["extendor"] = anchors["anchor"] + anchors["target"]

# Further processing
anchors["num_target_per_anchor"] = anchors.groupby("anchor")["target"].transform(
    "nunique"
)
anchors = anchors[anchors["num_target_per_anchor"] > 1].drop(
    columns=["num_target_per_anchor"]
)

# Stop timing
print("Time elapsed:", time.time() - start_time)


# Creating anchor rank data table
anchor_rank_dt = pd.DataFrame(anchors["anchor"].unique()).reset_index()
anchor_rank_dt.columns = ["anchor_index", "anchor"]
anchors = anchors.merge(anchor_rank_dt, how="left", left_on="anchor", right_on="anchor")

# Removing specific strings
excluded_strings = ["AAAAAAAAA", "TTTTTTTTT", "GGGGGGGGG", "CCCCCCCCC"]
anchors = anchors[~anchors["extendor"].str.contains("|".join(excluded_strings))]


# Selecting high rank anchors
anchors_high_rank = anchors[anchors["extendor_order"] < 3]


def compute_string_distances(
    df: pd.DataFrame, method: Callable[[str, str], float]
) -> pd.DataFrame:
    """
    Compute string distances for each row in the given DataFrame.

    Args:
    df (DataFrame): A DataFrame with at least two columns containing strings for distance computation.
    method (Callable[[str, str], float]): A function that takes two strings as input and returns a float as the distance.

    Returns:
    DataFrame: A DataFrame with the computed distances.
    """
    return df.apply(lambda x: method(x["target"], x["target_lead_1"]), axis=1)


# Note: The following operations are more complex in Python and need adaptation.
# This is a simplified version and may not cover all aspects of the original R code.


# Compute Levenshtein and Hamming distances
# You may need to adapt this to your specific requirements.
# anchors_high_rank["lev_dist"] = anchors_high_rank.apply(
#     lambda x: lev_dist(x["target"], x["target_lead_1"]), axis=1
# )
# anchors_high_rank["ham_dist"] = anchors_high_rank.apply(
#     lambda x: hamming(list(x["target"]), list(x["target_lead_1"])), axis=1
# )

# Stop timing
print("Time elapsed:", time.time() - start_time)


# Start timing
start_time = time.time()

# Extracting specific columns and computing fractions
RNA_editing = anchors[
    [
        "anchor",
        "target",
        "anchor_count",
        "target_count",
        "most_freq_target_3",
        "most_freq_target_4",
        "cnt_most_freq_target_3",
        "cnt_most_freq_target_4",
    ]
].copy()

RNA_editing["frac_most_freq_target_3"] = (
    RNA_editing["cnt_most_freq_target_3"] / RNA_editing["anchor_count"]
)
RNA_editing["frac_most_freq_target_4"] = (
    RNA_editing["cnt_most_freq_target_4"] / RNA_editing["anchor_count"]
)

# Filtering and renaming columns
RNA_editing_3 = RNA_editing[
    (RNA_editing["frac_most_freq_target_3"] > 0.05)
    & ~RNA_editing.duplicated(subset=["anchor"])
][["anchor", "anchor_count", "most_freq_target_3", "cnt_most_freq_target_3"]]
RNA_editing_3.rename(
    columns={"most_freq_target_3": "target", "cnt_most_freq_target_3": "target_count"},
    inplace=True,
)

RNA_editing_4 = RNA_editing[
    (RNA_editing["frac_most_freq_target_4"] > 0.05)
    & ~RNA_editing.duplicated(subset=["anchor"])
][["anchor", "anchor_count", "most_freq_target_4", "cnt_most_freq_target_4"]]
RNA_editing_4.rename(
    columns={"most_freq_target_4": "target", "cnt_most_freq_target_4": "target_count"},
    inplace=True,
)

# Removing columns and concatenating data frames
RNA_editing.drop(
    columns=[
        "most_freq_target_3",
        "most_freq_target_4",
        "cnt_most_freq_target_3",
        "cnt_most_freq_target_4",
        "frac_most_freq_target_3",
        "frac_most_freq_target_4",
    ],
    inplace=True,
)
RNA_editing = pd.concat([RNA_editing, RNA_editing_3, RNA_editing_4])

# # Loop for editing targets
# for nt1 in ["A", "C", "G", "T"]:
#     for nt2 in ["A", "C", "G", "T"]:
#         if nt1 != nt2:
#             RNA_editing["edited_target"] = RNA_editing["target"].str.replace(nt1, nt2)
#             print(f"subs {nt1} {nt2}")

#             RNA_editing["num_unique_edit"] = RNA_editing.groupby("anchor")[
#                 "edited_target"
#             ].transform("nunique")
#             RNA_editing.loc[
#                 RNA_editing["num_unique_edit"] == 1, "RNA_editing"
#             ] = f"{nt1}_to_{nt2}"

# # Merging with the original anchors dataframe
# anchors = anchors.merge(
#     RNA_editing[~RNA_editing.duplicated(subset=["anchor"])][["anchor", "RNA_editing"]],
#     how="left",
#     left_on="anchor",
#     right_on="anchor",
# )

# Stop timing
print("Time elapsed:", time.time() - start_time)


# Assuming 'anchors' is a pandas DataFrame
# Add ranks for the anchors
anchors["extendor_index"] = (
    ">"
    + anchors["anchor_index"].astype(str)
    + "_"
    + anchors["extendor_order"].astype(str)
)

# Riffle to make fasta
extendors_fasta = pd.DataFrame(
    {"extendor_index": anchors["extendor_index"], "extendor": anchors["extendor"]}
)
# Convert to data table equivalent in Python
splash_dir = os.getcwd()


# STAR alignment
extendors_fasta.to_csv(
    f"{splash_dir}/extendors_fasta.fa",
    index=False,
    header=False,
    sep="\t",
    quoting=3,
)
try:
    subprocess.run(
        [
            star_executable,
            "--runThreadN 4",
            f"--genomeDir {star_reference}",
            f"--readFilesIn {splash_dir}/extendors_fasta.fa",
            f"--outFileNamePrefix {splash_dir}/STAR_alignment/T2T_extendors",
            "--twopassMode Basic",
            "--alignIntronMax 1000000",
            "--limitOutSJcollapsed 3000000",
            "--chimJunctionOverhangMin 10",
            "--chimSegmentReadGapMax 0",
            "--chimOutJunctionFormat 1",
            "--chimSegmentMin 12",
            "--chimScoreJunctionNonGTAG -4",
            "--chimNonchimScoreDropMin 10",
            "--outSAMtype SAM",
            "--chimOutType SeparateSAMold",
            "--outSAMunmapped None",
            "--clip3pAdapterSeq AAAAAAAAA",
            "--outSAMattributes NH HI AS nM NM",
        ],
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Now grabbing alignment information for extendor sequences after running STAR
alignment_info_extendors = pd.read_csv(
    f"{splash_dir}/STAR_alignment/T2T_extendorsAligned.out.sam",
    header=None,
    # skiprows=lambda x: x.startswith("NH:"),
    usecols=[0, 1, 2, 3, 5, 15],
)
alignment_info_extendors[0] = ">" + alignment_info_extendors[0].astype(str)
alignment_info_extendors["num_alignments"] = alignment_info_extendors.groupby(
    0
).transform("count")
alignment_info_extendors["STAR_T2T_num_mismatches"] = alignment_info_extendors[15].apply(
    lambda x: int(re.split(":", x)[2])
)

# Merging and renaming columns
anchors.drop(
    columns=[
        "STAR_T2T_flag",
        "STAR_T2T_chr",
        "STAR_T2T_coord",
        "STAR_T2T_CIGAR",
        "STAR_T2T_num_alignments",
        "STAR_T2T_num_mismatches",
    ],
    inplace=True,
)
anchors = pd.merge(
    anchors,
    alignment_info_extendors.drop_duplicates(subset=[0]),
    left_on="extendor_index",
    right_on=0,
    how="left",
)
anchors.rename(
    columns={
        1: "STAR_T2T_flag",
        2: "STAR_T2T_chr",
        3: "STAR_T2T_coord",
        5: "STAR_T2T_CIGAR",
        "num_alignments": "STAR_T2T_num_alignments",
    },
    inplace=True,
)

# Adding flags for the STAR alignment status of each extendor
anchors["extendor_index"] = anchors["extendor_index"].apply(lambda x: re.sub(">", "", x))
anchors["is.aligned_STAR"] = 0  # Whether extendor has been mapped by STAR
anchors[
    "is.STAR_chimeric"
] = 0  # Whether STAR reports a chimeric alignment for the extendor
anchors[
    "is.STAR_SJ"
] = 0  # Whether STAR reports a gapped alignment (splice junction for the extendor)


# Reading the chimeric alignments file and updating the 'anchors' DataFrame
num_chimeric_alignments = pd.read_csv(
    f"{splash_dir}/STAR_alignment/T2T_extendorsLog.final.out",
    sep="|",
    skiprows=35,
    header=None,
)
if num_chimeric_alignments.iloc[0, 1] != 0:
    chimeric_alignment_info_extendors = pd.read_csv(
        f"{splash_dir}/STAR_alignment/T2T_extendorsChimeric.out.sam",
        sep="\t",
        header=None,
        skiprows=lambda x: x.startswith("NH:"),
    )
    anchors["is.STAR_chimeric"] = (
        anchors["extendor_index"].isin(chimeric_alignment_info_extendors[0]).astype(int)
    )

# Flagging extendors based on STAR alignment
anchors["is.STAR_SJ"] = (
    anchors["STAR_T2T_CIGAR"].str.contains("N").astype(int)
)  # Extendors with non-NA STAR alignment are flagged as mapped by STAR
anchors["is.aligned_STAR"] = (
    ~(anchors["STAR_T2T_chr"].isna()) & (anchors["is.STAR_chimeric"] == 0)
).astype(
    int
)  # Extendors with non-NA STAR alignment and not chimeric are flagged as mapped by STAR


# Assuming 'anchors' is a pandas DataFrame
# Removing the 'extendor_gene' column if it exists
if "extendor_gene" in anchors.columns:
    anchors.drop(columns=["extendor_gene"], inplace=True)

# Convert SAM to BAM using Samtools
try:
    subprocess.run(
        [
            samtools_executable,
            "view",
            "-S",
            "-b",
            f"{splash_dir}/STAR_alignment/T2T_extendorsAligned.out.sam",
            ">",
            f"{splash_dir}/STAR_alignment/T2T_extendorsAligned.out.bam",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Convert BAM to BED using Bedtools, sort and save
try:
    subprocess.run(
        [
            bedtools_executable,
            "bamtobed",
            "-split",
            "-i",
            f"{splash_dir}/STAR_alignment/T2T_extendorsAligned.out.bam",
            "|",
            "sed",
            "'/^chr/!d'",
            "|",
            "sort",
            "-k1,1",
            "-k2,2n",
            ">",
            f"{splash_dir}/STAR_alignment/T2T_called_exons.bed",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Intersect BED with gene coordinates and process the output
try:
    subprocess.run(
        [
            bedtools_executable,
            "intersect",
            "-a",
            f"{splash_dir}/STAR_alignment/T2T_called_exons.bed",
            "-b",
            gene_coords_file,
            "-wb",
            "-loj",
            "|",
            "cut",
            "-f",
            "4,10",
            "|",
            bedtools_executable,
            "groupby",
            "-g",
            "1",
            "-c",
            "2",
            "-o",
            "distinct",
            ">",
            f"{splash_dir}/STAR_alignment/T2T_extendor_genes.txt",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Read the processed file into a DataFrame
extendor_genes = pd.read_csv(
    f"{splash_dir}/STAR_alignment/T2T_extendor_genes.txt", sep="\t", header=None
)
extendor_genes.columns = ["extendor_index", "extendor_gene"]

# Merge with the anchors DataFrame
anchors = pd.merge(
    anchors,
    extendor_genes.drop_duplicates(subset=["extendor_index"]),
    on="extendor_index",
    how="left",
)

# Replace '.' with NaN in 'extendor_gene' column
anchors["extendor_gene"].replace(".", pd.NA, inplace=True)

# Number of unique extendor gene names for each anchor
anchors["num_extendor_gene_anchor"] = anchors.groupby("anchor")["extendor_gene"].nunique()


# Reading and filtering the SAM file
alignment_info_extendors = pd.read_csv(
    f"{splash_dir}/STAR_alignment/T2T_extendorsAligned.out.sam",
    sep="\t",
    header=None,
    skiprows=lambda x: x.startswith("NH:"),
)
alignment_info_extendors = alignment_info_extendors.drop_duplicates(subset=0)
alignment_info_extendors = alignment_info_extendors[
    alignment_info_extendors[5].str.contains("N")
]

# Writing the filtered data to a new SAM file
alignment_info_extendors.to_csv(
    f"{splash_dir}/STAR_alignment/T2T_only_top_splice_alignments.out.sam",
    sep="\t",
    index=False,
    header=False,
    quoting=3,
)

# Extracting SAM header from BAM file
try:
    subprocess.run(
        [
            samtools_executable,
            "view",
            "-H",
            f"{splash_dir}/STAR_alignment/T2T_extendorsAligned.out.bam",
            ">",
            f"{splash_dir}/STAR_alignment/sam_header.txt",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Concatenating SAM header to the new SAM file
try:
    subprocess.run(
        [
            "cat",
            f"{splash_dir}/STAR_alignment/sam_header.txt",
            f"{splash_dir}/STAR_alignment/T2T_only_top_splice_alignments.out.sam",
            ">",
            f"{splash_dir}/STAR_alignment/T2T_only_top_splice_alignments_with_header.out.sam",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Convert SAM to BAM and then to BED
try:
    subprocess.run(
        [
            samtools_executable,
            "view",
            "-S",
            "-b",
            f"{splash_dir}/STAR_alignment/T2T_only_top_splice_alignments_with_header.out.sam",
            ">",
            f"{splash_dir}/STAR_alignment/T2T_only_top_splice_alignments_with_header.out.bam",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")

try:
    subprocess.run(
        [
            bedtools_executable,
            "bamtobed",
            "-split",
            "-i",
            f"{splash_dir}/STAR_alignment/T2T_only_top_splice_alignments_with_header.out.bam",
            ">",
            f"{splash_dir}/STAR_alignment/extracted_splice_junction.bed",
        ],
        shell=True,
        check=True,
    )
except subprocess.CalledProcessError as e:
    print(f"An error occurred: {e}")


# Read in the extracted splice junctions
splice_junctions = pd.read_csv(
    f"{splash_dir}/STAR_alignment/extracted_splice_junction.bed", header=None
)

# Creating a shifted version of the splice junctions
splice_junctions_shifted = splice_junctions.shift(-1)
splice_junctions_shifted.columns = [
    f"{col}_lead_1" for col in splice_junctions_shifted.columns
]

# Combining original and shifted data
splice_junctions_combined = pd.concat(
    [splice_junctions, splice_junctions_shifted], axis=1
)

# Filtering to only those with the same extendor index
splice_junctions_filtered = splice_junctions_combined[
    splice_junctions_combined[3] == splice_junctions_combined["3_lead_1"]
]

# Creating splice junction strings
splice_junctions_filtered["splice_junc"] = (
    splice_junctions_filtered[0].astype(str)
    + ":"
    + splice_junctions_filtered[2].astype(str)
    + ":"
    + (splice_junctions_filtered["1_lead_1"] + 1).astype(str)
)

# Grouping by extendor index and concatenating splice junctions
splice_junctions_grouped = (
    splice_junctions_filtered.groupby(3)["splice_junc"].agg("--".join).reset_index()
)
splice_junctions_grouped.rename(columns={"splice_junc": "all_splice_juncs"}, inplace=True)

# Cleanup: remove 'alignment_info_extendors' from memory if needed
del alignment_info_extendors
