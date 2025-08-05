#!/usr/bin/env python3
import argparse
import os
import queue
import subprocess
import sys
import threading
import uuid
from time import localtime, strftime
from typing import Callable, List, Optional, TextIO, Tuple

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
    "--anchor_list",
    default="",
    type=str,
    help="list of accepted anchors, this is path to plain text file with one anchor per line without any header",
)


group_filters_and_thresholds = parser.add_argument_group("Filters and thresholds")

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
    "--n_most_freq_targets_for_stats",
    default=0,
    type=int,
    help="use at most n_most_freq_targets_for_stats for each contignency table, 0 means use all",
)


group_additional_out = parser.add_argument_group("Additional output configuration")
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
    "--random_hex",
    default="",
    type=str,
    help="Random hex defining the run to restart",
)

if len(sys.argv) < 2:
    parser.print_help()
    sys.exit(1)

args = parser.parse_args()

n_threads_stage_2 = args.n_threads_stage_2  # Stage 2
anchor_list = args.anchor_list  # Stage 2
n_bins = args.n_bins  # Stage 1,2,3
anchor_unique_targets_threshold = args.anchor_unique_targets_threshold  # Stage 2
anchor_count_threshold = args.anchor_count_threshold  # Stage 2
anchor_samples_threshold = args.anchor_samples_threshold  # Stage 2
n_most_freq_targets = args.n_most_freq_targets  # Stage 2
n_most_freq_targets_for_stats = args.n_most_freq_targets_for_stats  # Stage 2
opt_num_inits = args.opt_num_inits  # Stage 2
opt_num_iters = args.opt_num_iters  # Stage 2
num_rand_cf = args.num_rand_cf  # Stage 2
num_splits = args.num_splits  # Stage 2
opt_train_fraction = args.opt_train_fraction  # Stage 2
without_alt_max = args.without_alt_max  # Stage 2
with_effect_size_cts = args.with_effect_size_cts  # Stage 2
with_pval_asymp_opt = args.with_pval_asymp_opt  # Stage 2
sample_name_to_id = args.sample_name_to_id  # Stage 1 -> 2,4
dump_sample_anchor_target_count_txt = args.dump_sample_anchor_target_count_txt  # Stage 2
dump_sample_anchor_target_count_binary = (
    args.dump_sample_anchor_target_count_binary
)  # Stage 2
max_pval_opt_for_Cjs = args.max_pval_opt_for_Cjs  # Stage 2

outname_prefix = args.outname_prefix
sample_sheet = args.sample_sheet
random_hex = args.random_hex


_without_alt_max_param = "--without_alt_max" if without_alt_max else ""
_with_effect_size_cts_param = "--with_effect_size_cts" if with_effect_size_cts else ""
_with_pval_asymp_opt_param = "--with_pval_asymp_opt" if with_pval_asymp_opt else ""

anchor_list_param = f"--anchor_list {anchor_list}" if len(anchor_list) else ""


if opt_train_fraction <= 0.0 or opt_train_fraction >= 1.0:
    print("Error: opt_train_fraction must be in range (0.0;1.0)", flush=True)
    sys.exit(1)


with open(sample_sheet, "r", encoding="utf-8") as file:
    inputs: List[Tuple[str, str]] = []
    for line in file:
        if len(line.split()) == 2:
            a, b = line.split()
            inputs.append((b, a))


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


WAS_ERROR = False


class StopAllBecauseCrititcalError(Exception):
    pass


class action_at_function_exit:
    def __init__(self, action: Callable[[], None]) -> None:
        self.action = action

    def __del__(self) -> None:
        self.action()


def check_and_handle_error() -> None:
    global WAS_ERROR  # pylint: disable=global-statement,global-variable-not-assigned
    if WAS_ERROR:
        if threading.current_thread() is threading.main_thread():
            print("Exiting because of previous error")
            sys.exit(1)
        raise StopAllBecauseCrititcalError()


def run_cmd(cmd: str, out: TextIO, err: TextIO) -> None:
    global WAS_ERROR  # pylint: disable=global-statement
    check_and_handle_error()
    cmd = f"/usr/bin/time -v {cmd}"
    out.write(get_cur_time() + ": " + cmd + "\n")
    out.flush()
    with subprocess.Popen(cmd, stderr=err, stdout=out, shell=True) as p:
        p.communicate()
        if p.returncode != 0:
            print(f"Error running command: {cmd}", flush=True)
            if out.name == err.name:
                print(f"For details check {out.name}", flush=True)
            else:
                print(f"For details check {out.name} or {err.name}", flush=True)
            WAS_ERROR = True
            check_and_handle_error()


RANDOM_HEX = uuid.uuid4().hex if random_hex == "" else random_hex
TMP_DIR = "splash_tmp_" + RANDOM_HEX
LOGS_DIR = TMP_DIR.replace("tmp", "log")

os.makedirs(LOGS_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)
os.makedirs(f"{outname_prefix}_Cjs_{RANDOM_HEX}", exist_ok=True)
os.makedirs(f"{outname_prefix}_dumps_{RANDOM_HEX}", exist_ok=True)
os.makedirs(f"{outname_prefix}_satc_{RANDOM_HEX}", exist_ok=True)


with open(f"{LOGS_DIR}/splash_cmd_stage2.log", "w", encoding="utf-8") as f:
    f.writelines(" ".join(sys.argv))


###############################################################################
# STAGE 2
# For each bin merge all samples
# output: file {n_bins} files, where each have
# its (sample, anchor, target, count)
# this stage is used to compute pvals and other stats
###############################################################################

print(f"Starting stage 2. Current time:{get_cur_time()}", flush=True)


def stage_2_task(bin_id_task: int, out: TextIO, err: TextIO) -> None:
    """
    Define stage 2 task as a command line call.
    """
    with open(
        f"{TMP_DIR}/files.bin{bin_id_task}.lst", "w", encoding="utf-8"
    ) as files_list:
        for input_task in inputs:
            files_list.write(f"{TMP_DIR}/{input_task[1]}.{bin_id_task}.bin\n")

    _dump_sample_anchor_target_count_txt_param = (
        f"--dump_sample_anchor_target_count_txt {outname_prefix}_dumps_{RANDOM_HEX}/bin{bin_id_task}.satc.dump"
        if dump_sample_anchor_target_count_txt
        else ""
    )

    _dump_sample_anchor_target_count_binary_param = (
        f"--dump_sample_anchor_target_count_binary {outname_prefix}_satc_{RANDOM_HEX}/bin{bin_id_task}.satc"
        if dump_sample_anchor_target_count_binary
        else ""
    )

    cmd = f"satc_merge \
    {_without_alt_max_param} \
    {_with_effect_size_cts_param} \
    {_with_pval_asymp_opt_param} \
    --cjs_out {outname_prefix}_Cjs_{RANDOM_HEX}/bin{bin_id_task}.cjs \
    --max_pval_opt_for_Cjs {max_pval_opt_for_Cjs} \
    --anchor_count_threshold {anchor_count_threshold} \
    --anchor_samples_threshold {anchor_samples_threshold} \
    --anchor_unique_targets_threshold {anchor_unique_targets_threshold} \
    --n_most_freq_targets {n_most_freq_targets} \
    --n_most_freq_targets_for_stats {n_most_freq_targets_for_stats} \
    --opt_num_inits {opt_num_inits} \
    --opt_num_iters {opt_num_iters} \
    --num_rand_cf {num_rand_cf} \
    --num_splits {num_splits} \
    --opt_train_fraction {opt_train_fraction} \
    {_dump_sample_anchor_target_count_txt_param} \
    {_dump_sample_anchor_target_count_binary_param} \
    --sample_names {sample_name_to_id} \
    --format satc \
    {anchor_list_param} \
    {TMP_DIR}/{outname_prefix}.bin{bin_id_task}.stats.tsv {TMP_DIR}/files.bin{bin_id_task}.lst"
    run_cmd(cmd, out, err)


def stage_2_worker(tid: int) -> None:
    """
    Define worker function for stage 2.
    """
    with open(
        f"{LOGS_DIR}/stage_2_thread-{str(tid).zfill(4)}.log", "w", encoding="utf-8"
    ) as stdoutfile:
        while (item := stage_2_queue.get()) is not None:
            action_at_function_exit(
                stage_2_queue.task_done
            )  # will be called even if stage_2_task will raise exception

            try:
                stage_2_task(item, stdoutfile, stdoutfile)
            except StopAllBecauseCrititcalError:  # just consume next task
                pass


stage_2_queue: queue.Queue[Optional[int]] = queue.Queue()

for bin_id in range(n_bins):
    stage_2_queue.put(bin_id)

stage_2_threads = []
for i in range(n_threads_stage_2):
    t = threading.Thread(target=stage_2_worker, args=(i,))
    t.start()
    stage_2_threads.append(t)

stage_2_queue.join()

# stop workers
for i in range(n_threads_stage_2):
    stage_2_queue.put(None)
for t in stage_2_threads:
    t.join()
check_and_handle_error()

print(f"Stage 2 done. Current time:{get_cur_time()}", flush=True)
