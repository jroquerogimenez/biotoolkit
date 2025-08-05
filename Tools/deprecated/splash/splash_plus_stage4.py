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


group_base_configuration = parser.add_argument_group("Base configuration")
group_base_configuration.add_argument(
    "--outname_prefix", default="result", type=str, help="prefix of output file names"
)


group_additional_out = parser.add_argument_group("Additional output configuration")
group_additional_out.add_argument(
    "--sample_name_to_id",
    default="sample_name_to_id.mapping.txt",
    type=str,
    help="file name with mapping sample name <-> sammpe id",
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

n_bins = args.n_bins
sample_name_to_id = args.sample_name_to_id  # Stage 1 -> 2,4
supervised_test_samplesheet = args.supervised_test_samplesheet  # Stage 4
supervised_test_anchor_sample_fraction_cutoff = (
    args.supervised_test_anchor_sample_fraction_cutoff  # Stage 4
)
supervised_test_num_anchors = args.supervised_test_num_anchors  # Stage 4

outname_prefix = args.outname_prefix  # Stage 0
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
# STAGE 4
###############################################################################

print(f"Starting stage 4. Current time:{get_cur_time()}", flush=True)

if supervised_test_samplesheet != "":
    print("Starting supervised_test")
    print("Current time:", get_cur_time(), flush=True)

    with open(f"{LOGS_DIR}/supervised_test.log", "w", encoding="utf-8") as stdoutfile:
        run_cmd(
            f"Rscript supervised_test.R \
        {n_bins} \
        {sample_name_to_id} \
        satc_dump \
        {outname_prefix}_satc \
        {outname_prefix}.after_correction.scores.tsv \
        . \
        {supervised_test_samplesheet} \
        supervised_test \
        {supervised_test_anchor_sample_fraction_cutoff} \
        {supervised_test_num_anchors}",
            stdoutfile,
            stdoutfile,
        )
    print("supervised_test done")

print("SPLASH finished!")
print("Current time:", get_cur_time(), flush=True)
