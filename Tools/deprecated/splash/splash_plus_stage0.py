#!/usr/bin/env python3
import argparse
import gzip
import os
import shutil
import subprocess
import sys
import uuid
from time import localtime, strftime

SPLASH_VERSION = "2.1.4"

parser = argparse.ArgumentParser(
    prog="splash",
    description="Welcome to SPLASH\nVersion: " + SPLASH_VERSION,
    formatter_class=argparse.ArgumentDefaultsHelpFormatter,
)

parser.add_argument(
    "sample_sheet",
    help="path to the file where input samples are defined, the format is: per each line {sample_name}<space>{path}, path is a fastq[.gz] file",
)

group_base_configuration = parser.add_argument_group("Base configuration")
group_base_configuration.add_argument(
    "--outname_prefix", default="result", type=str, help="prefix of output file names"
)
group_base_configuration.add_argument(
    "--anchor_len", default=27, type=int, help="anchor length"
)
group_base_configuration.add_argument(
    "--gap_len",
    default="0",
    type=str,
    help="gap length, if 'auto' it will be inferred from the data, in the opposite case it must be an int",
)
group_base_configuration.add_argument(
    "--target_len", default=27, type=int, help="target length"
)
group_base_configuration.add_argument(
    "--anchor_list",
    default="",
    type=str,
    help="list of accepted anchors, this is path to plain text file with one anchor per line without any header",
)
group_base_configuration.add_argument(
    "--pvals_correction_col_name",
    default="pval_opt",
    type=str,
    help="for which column correction should be applied",
)

group_filters_and_thresholds = parser.add_argument_group("Filters and thresholds")
group_filters_and_thresholds.add_argument(
    "--poly_ACGT_len",
    default=8,
    type=int,
    help="filter out all anchors containing poly(ACGT) of length at least <poly_ACGT_len> (0 means no filtering)",
)
group_filters_and_thresholds.add_argument(
    "--artifacts",
    default="",
    type=str,
    help="path to artifacts, each anchor containing artifact will be filtered out",
)
group_filters_and_thresholds.add_argument(
    "--dont_filter_illumina_adapters",
    default=False,
    action="store_true",
    help="if used anchors containing Illumina adapters will not be filtered out",
)
group_filters_and_thresholds.add_argument(
    "--anchor_unique_targets_threshold",
    default=1,
    type=int,
    help="filter out all anchors for which the number of unique targets is <= anchor_unique_targets_threshold",
)
group_filters_and_thresholds.add_argument(
    "--anchor_count_threshold",
    default=50,
    type=int,
    help="filter out all anchors for which the total count <= anchor_count_threshold",
)
group_filters_and_thresholds.add_argument(
    "--anchor_samples_threshold",
    default=1,
    type=int,
    help="filter out all anchors for which the number of unique samples is <= anchor_samples_threshold",
)
group_filters_and_thresholds.add_argument(
    "--anchor_sample_counts_threshold",
    default=5,
    type=int,
    help="filter out anchor from sample if its count in this sample is <= anchor_sample_counts_threshold",
)
group_filters_and_thresholds.add_argument(
    "--n_most_freq_targets_for_stats",
    default=0,
    type=int,
    help="use at most n_most_freq_targets_for_stats for each contignency table, 0 means use all",
)
group_filters_and_thresholds.add_argument(
    "--fdr_threshold",
    default=0.05,
    type=float,
    help="keep anchors having corrected p-val below this value",
)
group_filters_and_thresholds.add_argument(
    "--min_hamming_threshold",
    default=0,
    type=int,
    help="keep only anchors with a pair of targets that differ by >= min_hamming_threshold",
)

group_additional_out = parser.add_argument_group("Additional output configuration")
group_additional_out.add_argument(
    "--dump_Cjs", default=False, action="store_true", help="output Cjs"
)
group_additional_out.add_argument(
    "--max_pval_opt_for_Cjs",
    default=0.10,
    type=float,
    help="dump only Cjs for anchors that have pval_opt <= max_pval_opt_for_Cjs",
)
group_additional_out.add_argument(
    "--n_most_freq_targets",
    default=2,
    type=int,
    help="number of most frequent tragets printed per each anchor",
)
group_additional_out.add_argument(
    "--with_effect_size_cts",
    default=False,
    action="store_true",
    help="if set effect_size_cts will be computed",
)
group_additional_out.add_argument(
    "--with_pval_asymp_opt",
    default=False,
    action="store_true",
    help="if set pval_asymp_opt will be computed",
)
group_additional_out.add_argument(
    "--sample_name_to_id",
    default="sample_name_to_id.mapping.txt",
    type=str,
    help="file name with mapping sample name <-> sammpe id",
)
group_additional_out.add_argument(
    "--dump_sample_anchor_target_count_txt",
    default=False,
    action="store_true",
    help="if set contignency tables will be generated in text format",
)
group_additional_out.add_argument(
    "--dump_sample_anchor_target_count_binary",
    default=False,
    action="store_true",
    help="if set contignency tables will be generated in binary (satc) format, to convert to text format later satc_dump program may be used, it may take optionally maping from id to sample_name (--sample_names param)",
)
group_additional_out.add_argument(
    "--supervised_test_samplesheet",
    default="",
    help="if used script for finding/visualizing anchors with metadata-dependent variation will be run (forces --dump_sample_anchor_target_count_binary)",
)
group_additional_out.add_argument(
    "--supervised_test_anchor_sample_fraction_cutoff",
    default=0.4,
    type=float,
    help="the cutoff for the minimum fraction of samples for each anchor",
)
group_additional_out.add_argument(
    "--supervised_test_num_anchors",
    default=20000,
    type=int,
    help="maximum number of anchors to be tested example",
)

group_tuning_stats = parser.add_argument_group("Tuning statistics computation")
group_tuning_stats.add_argument(
    "--opt_num_inits", default=10, type=int, help="the number of altMaximize runs"
)
group_tuning_stats.add_argument(
    "--opt_num_iters",
    default=50,
    type=int,
    help="the number of iteration in altMaximize",
)
group_tuning_stats.add_argument(
    "--num_rand_cf", default=50, type=int, help="the number of rand cf"
)
group_tuning_stats.add_argument(
    "--num_splits", default=1, type=int, help="the number of contingency table splits"
)
group_tuning_stats.add_argument(
    "--opt_train_fraction",
    default=0.25,
    type=float,
    help="in calc_stats mode use this fraction to create train X from contingency table",
)
group_tuning_stats.add_argument(
    "--without_alt_max",
    default=False,
    action="store_true",
    help="if set int alt max and related stats will not be computed",
)

group_technical = parser.add_argument_group("Technical and performance-related")
group_technical.add_argument(
    "--bin_path",
    default="bin",
    type=str,
    help="path to a directory where satc, satc_dump, satc_merge, sig_anch, kmc, kmc_tools binaries are (if any not found there splash will check if installed and use installed)",
)

group_technical.add_argument(
    "--n_threads_stage_1",
    default=4,
    type=int,
    help="number of threads for the first stage, too large value is not recomended because of intensive disk access here, but may be profitable if there is a lot of small size samples in the input",
)
group_technical.add_argument(
    "--n_threads_stage_1_internal",
    default=8,
    type=int,
    help="number of threads per each stage 1 thread",
)
group_technical.add_argument(
    "--n_threads_stage_2",
    default=32,
    type=int,
    help="number of threads for the second stage, high value is recommended if possible, single thread will process single bin",
)
group_technical.add_argument(
    "--n_bins",
    default=128,
    type=int,
    help="the data will be split in a number of bins that will be merged later",
)
group_technical.add_argument(
    "--kmc_use_RAM_only_mode",
    default=False,
    action="store_true",
    help="True here may increase performance but also RAM-usage",
)
group_technical.add_argument(
    "--kmc_max_mem_GB",
    default=12,
    type=int,
    help="maximal amount of memory (in GB) KMC will try to not extend",
)


if len(sys.argv) < 2:
    parser.print_help()
    sys.exit(1)

args = parser.parse_args()

bin_path = args.bin_path  # Stage 0
n_threads_stage_1 = args.n_threads_stage_1  # Stage 1
n_threads_stage_1_internal = args.n_threads_stage_1_internal  # Stage 1
n_threads_stage_2 = args.n_threads_stage_2  # Stage 2
anchor_list = args.anchor_list  # Stage 2
n_bins = args.n_bins
anchor_len = args.anchor_len  # Stage 1
target_len = args.target_len  # Stage 1
gap_len = args.gap_len  # Stage 1
poly_ACGT_len = args.poly_ACGT_len  # Stage 1
artifacts = args.artifacts  # Stage 1
dont_filter_illumina_adapters = args.dont_filter_illumina_adapters  # Stage 1
anchor_unique_targets_threshold = args.anchor_unique_targets_threshold  # Stage 2
anchor_count_threshold = args.anchor_count_threshold  # Stage 2
anchor_samples_threshold = args.anchor_samples_threshold  # Stage 2
anchor_sample_counts_threshold = args.anchor_sample_counts_threshold  # Stage 1
n_most_freq_targets = args.n_most_freq_targets  # Stage 2
n_most_freq_targets_for_stats = args.n_most_freq_targets_for_stats  # Stage 2
opt_num_inits = args.opt_num_inits  # Stage 2
opt_num_iters = args.opt_num_iters  # Stage 2
num_rand_cf = args.num_rand_cf  # Stage 2
num_splits = args.num_splits  # Stage 2
opt_train_fraction = args.opt_train_fraction  # Stage 2
kmc_use_RAM_only_mode = args.kmc_use_RAM_only_mode  # Stage 1
kmc_max_mem_GB = args.kmc_max_mem_GB  # Stage 1
without_alt_max = args.without_alt_max  # Stage 2
with_effect_size_cts = args.with_effect_size_cts  # Stage 2
with_pval_asymp_opt = args.with_pval_asymp_opt  # Stage 2
sample_name_to_id = args.sample_name_to_id  # Stage 1 -> 2,4
dump_sample_anchor_target_count_txt = args.dump_sample_anchor_target_count_txt  # Stage 2
dump_sample_anchor_target_count_binary = (
    args.dump_sample_anchor_target_count_binary
)  # Stage 2
pvals_correction_col_name = args.pvals_correction_col_name  # Stage 3
fdr_threshold = args.fdr_threshold  # Stage 3
min_hamming_threshold = args.min_hamming_threshold  # Stage 1
supervised_test_samplesheet = args.supervised_test_samplesheet  # Stage 4
supervised_test_anchor_sample_fraction_cutoff = (
    args.supervised_test_anchor_sample_fraction_cutoff  # Stage 4
)
supervised_test_num_anchors = args.supervised_test_num_anchors  # Stage 4
outname_prefix = args.outname_prefix  # Stage 0
max_pval_opt_for_Cjs = args.max_pval_opt_for_Cjs  # Stage 2
sample_sheet = args.sample_sheet

if supervised_test_samplesheet != "":
    if dump_sample_anchor_target_count_binary is False:
        print(
            "Warning: --supervised_test_samplesheet forces --dump_sample_anchor_target_count_binary"
        )
        dump_sample_anchor_target_count_binary = True
    if shutil.which("Rscript") is None:
        print(
            "Error: Rscript must be installed to run splash with --supervised_test_samplesheet"
        )
        sys.exit(1)

    if n_most_freq_targets < 2:
        print(
            "Warning: --supervised_test_samplesheet requires at least 2 n_most_freq_targets, setting --n_most_freq_targets 2"
        )
        n_most_freq_targets = 2


def get_gap_len_from_the_data() -> int:
    """
    Derive gap_len value if not given as input.
    """
    try:
        with open(sample_sheet, encoding="utf-8") as stream_input_file:
            path = stream_input_file.readline().strip().split()[1]

        with gzip.open(path, "rt") if path.endswith(".gz") else open(
            path, encoding="utf-8"
        ) as stream_input_file:
            stream_input_file.readline()  # skip header
            seq_len = len(stream_input_file.readline().strip())

        return max(0, (seq_len - (target_len + anchor_len)) // 2)

    except ValueError:
        print(f"Error: cannot read first line from {sample_sheet} or {path}")
        sys.exit(1)


if gap_len == "auto":
    gap_len = get_gap_len_from_the_data()
    print("gap_len inferred from input data:", gap_len, flush=True)
else:
    if not gap_len.isdigit():
        print("Error: --gap_len must be 'auto' or integer value")
        sys.exit(1)
    gap_len = int(gap_len)

if opt_train_fraction <= 0.0 or opt_train_fraction >= 1.0:
    print("Error: opt_train_fraction must be in range (0.0;1.0)", flush=True)
    sys.exit(1)


def get_cur_time() -> str:
    """
    Returns formatted local time.
    """
    return strftime("%Y-%m-%d %H:%M:%S", localtime())


print("Welcome to SPLASH")
print("Version: ", SPLASH_VERSION)
print("Current time:", get_cur_time(), flush=True)


print("----------------  Configuration  ---------------")
for arg, value in vars(args).items():
    print(f"{arg}: {value}")
print("------------------------------------------------", flush=True)


def get_prog_or_fail(prog: str) -> str:
    """
    Checks whether executable is accessible and returns path.
    """
    if os.path.exists(prog_path := os.path.join(bin_path, prog)):
        return prog_path

    # maybe it is in the same dir where cur script
    if os.path.exists(prog_path := os.path.join(os.path.dirname(__file__), prog)):
        return prog_path

    # maybe it is installed
    if shutil.which(prog) is not None:
        return prog

    print(f"Error: {prog} does not exist in {bin_path} nor it is installed.")
    sys.exit(1)


_ = get_prog_or_fail("kmc")
_ = get_prog_or_fail("kmc_tools")
supervised_test = (
    get_prog_or_fail("supervised_test.R") if supervised_test_samplesheet != "" else None
)

WAS_ERROR = False


for executable in ["satc", "satc_dump", "satc_merge", "sig_anch"]:
    executable_path = get_prog_or_fail(executable)
    with subprocess.Popen(
        executable_path, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    ) as p:
        out_bin, err_bin = p.communicate()
    VERSION_IS_OK = False
    for line in (out_bin.decode("utf-8") + err_bin.decode("utf-8")).split("\n"):
        if line.startswith("Version:"):
            ver = line.split()[-1]
            if ver != SPLASH_VERSION:
                print(
                    f"Error: {executable_path} version is {ver} while this script is {SPLASH_VERSION}. Please use the same version."
                )
                sys.exit(1)
            else:
                VERSION_IS_OK = True
                break
    if not VERSION_IS_OK:
        print(f"Error: cannot find version number for {executable_path}.")
        sys.exit(1)

RANDOM_HEX = uuid.uuid4().hex
TMP_DIR = "splash_tmp_" + RANDOM_HEX
LOGS_DIR = TMP_DIR.replace("tmp", "log")

os.makedirs(LOGS_DIR, exist_ok=True)

with open(f"{LOGS_DIR}/splash_cmd_stage0.log", "w", encoding="utf-8") as f:
    f.writelines(" ".join(sys.argv))
