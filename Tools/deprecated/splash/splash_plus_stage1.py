#!/usr/bin/env python3
import argparse
import gzip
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
    "--anchor_sample_counts_threshold",
    default=5,
    type=int,
    help="filter out anchor from sample if its count in this sample is <= anchor_sample_counts_threshold",
)
group_filters_and_thresholds.add_argument(
    "--min_hamming_threshold",
    default=0,
    type=int,
    help="keep only anchors with a pair of targets that differ by >= min_hamming_threshold",
)

group_additional_out = parser.add_argument_group("Additional output configuration")
group_additional_out.add_argument(
    "--sample_name_to_id",
    default="sample_name_to_id.mapping.txt",
    type=str,
    help="file name with mapping sample name <-> sammpe id",
)


group_technical = parser.add_argument_group("Technical and performance-related")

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

n_threads_stage_1 = args.n_threads_stage_1  # Stage 1
n_threads_stage_1_internal = args.n_threads_stage_1_internal  # Stage 1
n_bins = args.n_bins  # Stage 1,2,3
anchor_len = args.anchor_len  # Stage 1
target_len = args.target_len  # Stage 1
gap_len = args.gap_len  # Stage 1
poly_ACGT_len = args.poly_ACGT_len  # Stage 1
artifacts = args.artifacts  # Stage 1
dont_filter_illumina_adapters = args.dont_filter_illumina_adapters  # Stage 1
anchor_sample_counts_threshold = args.anchor_sample_counts_threshold  # Stage 1
kmc_use_RAM_only_mode = args.kmc_use_RAM_only_mode  # Stage 1
kmc_max_mem_GB = args.kmc_max_mem_GB  # Stage 1
sample_name_to_id = args.sample_name_to_id  # Stage 1 -> 2,4
min_hamming_threshold = args.min_hamming_threshold  # Stage 1

outname_prefix = args.outname_prefix
sample_sheet = args.sample_sheet
random_hex = args.random_hex


_artifacts_param = f"--artifacts {artifacts}" if artifacts != "" else ""
_dont_filter_illumina_adapters_param = (
    "--dont_filter_illumina_adapters" if dont_filter_illumina_adapters else ""
)
ram_only_param = "-r" if kmc_use_RAM_only_mode else ""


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


with open(f"{LOGS_DIR}/splash_cmd_stage1.log", "w", encoding="utf-8") as f:
    f.writelines(" ".join(sys.argv))


###############################################################################
# STAGE 1
# Construct (sample, anchor, target, count) records per each sample
# per each sample there is {n_bins} output files
###############################################################################

print(f"Starting stage 1. Current time:{get_cur_time()}", flush=True)


def stage_1_task(
    id_task: int, input_task: Tuple[str, str], out: TextIO, err: TextIO
) -> None:
    """
    Define the stage 1 task as a succession of command line calls.
    """
    sample_name = input_task[1]

    os.makedirs(kmc_dir_tmp_name := f"{TMP_DIR}/kmc_tmp_{sample_name}", exist_ok=True)

    run_cmd(
        f"kmc \
        -t{n_threads_stage_1_internal} \
        -b -ci1 -cs65535 \
        -k{anchor_len + gap_len + target_len} \
        {ram_only_param} \
        -m{kmc_max_mem_GB} \
        {input_task[0]} \
        {TMP_DIR}/{sample_name} \
        {kmc_dir_tmp_name}",
        out,
        err,
    )

    run_cmd(
        f"kmc_tools \
        -t{n_threads_stage_1_internal} \
        transform {TMP_DIR}/{sample_name} \
        sort {TMP_DIR}/{sample_name}.sorted",
        out,
        err,
    )

    run_cmd(
        f"satc \
        --anchor_len {anchor_len} \
        --target_len {target_len} \
        --n_bins {n_bins} \
        --anchor_sample_counts_threshold {anchor_sample_counts_threshold} \
        --min_hamming_threshold {min_hamming_threshold} \
        --poly_ACGT_len {poly_ACGT_len} \
        {_artifacts_param} \
        {_dont_filter_illumina_adapters_param} \
        {TMP_DIR}/{sample_name} \
        {TMP_DIR}/{sample_name}.sorted {id_task}",
        out,
        err,
    )


def stage_1_worker(tid: int) -> None:
    """
    Define the worker function for stage 1.
    """
    with open(
        f"{LOGS_DIR}/stage_1_thread-{str(tid).zfill(4)}.log", "w", encoding="utf-8"
    ) as stdoutfile:
        while (item := stage_1_queue.get()) is not None:
            action_at_function_exit(
                stage_1_queue.task_done
            )  # will be called even if stage_1_task will raise exception

            try:
                stage_1_task(item[0], item[1], stdoutfile, stdoutfile)
            except StopAllBecauseCrititcalError:  # just consume next task
                pass


stage_1_queue: queue.Queue[Optional[Tuple[int, Tuple[str, str]]]] = queue.Queue()

with open(sample_name_to_id, "w", encoding="utf-8") as sample_name_to_id_file:
    for id_task_iterator, input_task_iterator in enumerate(inputs):
        sample_name_to_id_file.write(f"{input_task_iterator[1]} {id_task_iterator}\n")
        stage_1_queue.put((id_task_iterator, input_task_iterator))


stage_1_threads = []
for i in range(n_threads_stage_1):
    t = threading.Thread(target=stage_1_worker, args=(i,))
    t.start()
    stage_1_threads.append(t)

stage_1_queue.join()

# stop workers
for i in range(n_threads_stage_1):
    stage_1_queue.put(None)
for t in stage_1_threads:
    t.join()
check_and_handle_error()

print(f"Stage 1 done. Current time:{get_cur_time()}", flush=True)
