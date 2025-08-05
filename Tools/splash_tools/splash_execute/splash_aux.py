#!/usr/bin/env python3

"""
Auxiliary functions for use in Splash or execution.
"""

import difflib
import os
import queue
import shutil
import subprocess
import sys
import threading
from pathlib import Path
from time import localtime, strftime
from typing import Callable, Optional, TextIO, Tuple, Union

from attrs import Attribute

from Tools.analysis_tools import InputTypes, validate_input

WAS_ERROR = False


def get_cur_time() -> str:
    """
    Returns formatted local time.
    """
    return strftime("%Y-%m-%d %H:%M:%S", localtime())


class StopAllBecauseCriticalError(Exception):
    """
    Custom exception.
    """


class ActionAtFunctionExit:
    """
    Custom action at exit.
    """

    def __init__(self, action: Callable[[], None]) -> None:
        self.action = action

    def __del__(self) -> None:
        self.action()


def check_and_handle_error() -> None:
    """
    Custom error handling.
    """
    global WAS_ERROR  # pylint: disable=global-statement,global-variable-not-assigned
    if WAS_ERROR:
        if threading.current_thread() is threading.main_thread():
            print("Exiting because of previous error")
            sys.exit(1)
        raise StopAllBecauseCriticalError()


def run_cmd(cmd: str, out: TextIO, err: TextIO) -> None:
    """
    Custom wrapper for command execution.
    """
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


def get_prog_or_fail(prog: str, bin_path: str) -> str:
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


def stop_queue(
    running_queue: queue.Queue[Optional[Tuple[str, str]]] | queue.Queue[Optional[int]],
    list_threads: list[threading.Thread],
) -> None:
    """
    Auxiliary function to stop queue.
    """
    for _ in range(len(list_threads)):
        if running_queue is not None:
            running_queue.put(None)
    for t in list_threads:
        t.join()
    check_and_handle_error()


def calculate_similarity(str1: str, str2: str) -> float:
    """Aux function to compute anchor similarity."""
    return 1 - difflib.SequenceMatcher(None, str1, str2).ratio()


def validate_anchor_list(  # pylint: disable=unused-argument
    instance: object,
    attribute: "Attribute[Union[str, list[str], Path]]",
    value: Optional[Union[str, list[str], Path]],
) -> None:
    """Aux function to accomodate for the required args of an attrs.validator."""
    if value is not None:
        validate_input(value, InputTypes.ANCHORS)


def validate_artifact_list(  # pylint: disable=unused-argument
    instance: object,
    attribute: "Attribute[Union[str, list[str], Path]]",
    value: Optional[Union[str, list[str], Path]],
) -> None:
    """Aux function to accomodate for the required args of an attrs.validator."""
    if value is not None:
        validate_input(value, InputTypes.ARTIFACTS)


def str_to_path(x: Union[str, Path]) -> Path:
    """Aux function to convert a string into a Path."""
    return Path(x)
