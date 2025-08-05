#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
import threading
import uuid
from time import localtime, strftime
from typing import Callable, TextIO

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
    "--pvals_correction_col_name",
    default="pval_opt",
    type=str,
    help="for which column correction should be applied",
)

group_filters_and_thresholds = parser.add_argument_group("filters and thresholds")
group_filters_and_thresholds.add_argument(
    "--fdr_threshold",
    default=0.05,
    type=float,
    help="keep anchors having corrected p-val below this value",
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

n_bins = args.n_bins  # Stage 1,2,3
sample_name_to_id = args.sample_name_to_id  # Stage 1 -> 2,4
pvals_correction_col_name = args.pvals_correction_col_name  # Stage 3
fdr_threshold = args.fdr_threshold  # Stage 3

outname_prefix = args.outname_prefix
sample_sheet = args.sample_sheet
random_hex = args.random_hex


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

with open(f"{LOGS_DIR}/splash-cmd.log", "w", encoding="utf-8") as f:
    f.writelines(" ".join(sys.argv))


###############################################################################
# STAGE 3
###############################################################################

print(f"Starting stage 3. Current time:{get_cur_time()}", flush=True)

with open(
    f"{TMP_DIR}/files_for_correction.list.txt", "w", encoding="utf-8"
) as files_for_correction:
    for bin_id in range(n_bins):
        files_for_correction.write(
            f"{TMP_DIR}/{outname_prefix}.bin{bin_id}.stats.tsv" + "\n"
        )


with open(f"{LOGS_DIR}/correction.log", "w", encoding="utf-8") as stdoutfile:
    run_cmd(
        f"sig_anch \
--samplesheet {sample_sheet} \
--infile_bins {TMP_DIR}/files_for_correction.list.txt \
--outfile_scores {outname_prefix}.after_correction.scores.tsv \
--outfile_all_anchors_pvals {outname_prefix}.after_correction.all_anchors.tsv \
--fdr_threshold {fdr_threshold} \
--col_name {pvals_correction_col_name}",
        stdoutfile,
        stdoutfile,
    )

check_and_handle_error()
print(f"Stage 3 done. Current time:{get_cur_time()}", flush=True)
