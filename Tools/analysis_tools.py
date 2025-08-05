"""
Python toolkit for analyzing SPLASH outputs.

"""

import logging
import re
import subprocess
import tempfile
from enum import Enum
from pathlib import Path
from typing import List, Optional, Union

import pandas as pd

TOOLS_PATH = "/home/ubuntu/Genomics/Tools"
DEFAULT_LOGGING_LEVEL = 30

LOGGING_LEVEL_MAPPING = {
    10: logging.DEBUG,
    20: logging.INFO,
    30: logging.WARNING,
    40: logging.ERROR,
    50: logging.CRITICAL,
}


def create_or_load_logger(
    name: str = "MainLogger",
    log_level: Union[int, str] = 40,
    format_str: str = "%(levelname)s - %(asctime)s - %(message)s",
) -> logging.Logger:
    """
    Create a logger with a specific format for bash script output.

    :param name: Name of the logger.
    :param log_level: Logging level as an integer or a string.
    :return: Configured logger.
    """
    resolved_log_level = (
        logging.getLevelName(log_level) if isinstance(log_level, str) else log_level
    )
    logger = logging.getLogger(name)
    logger.setLevel(resolved_log_level)
    logger.propagate = False  # Prevents logs from being propagated to the root logger

    if logger.hasHandlers():
        # Logger already exists and is configured, return it directly
        for handler in logger.handlers:
            handler.setLevel(resolved_log_level)
            handler.setFormatter(logging.Formatter(format_str))
        return logger
    else:
        # Add a new handler if none exist
        handler = logging.StreamHandler()
        handler.setLevel(resolved_log_level)
        handler.setFormatter(logging.Formatter(format_str))
        logger.addHandler(handler)

    return logger


def ensure_list(value: Union[str, List[str], Path, pd.Series]) -> List[str]:
    """Ensures the input is a list. Converts a string to a list with a single element."""
    return [str(value)] if isinstance(value, (str, Path)) else list(value)


def write_to_temp_file(lines: List[str], suffix: str) -> Path:
    """Writes lines to a temporary file and returns the file path."""
    with tempfile.NamedTemporaryFile(delete=False, mode="w", suffix=suffix) as temp_file:
        for line in lines:
            temp_file.write(line + "\n")
        return Path(temp_file.name)


class InputTypes(Enum):
    """Enum with input types."""

    FILEPATHS = "filepaths"
    ANCHORS = "anchors"
    ARTIFACTS = "artifacts"


def validate_input(
    input_variable: Optional[Union[str, list[str], Path]], input_type: InputTypes
) -> None:
    """
    Auxiliary tool to check integrity of input variables. Raise error if invalid input,
    return None otherwise.
    Input:
    :input_variable str|list[str]|Path:
    Output:
    None

    Input can either be a string encoding information, a list of strings, or a path to
    a file that contains a list of such strings.
    Information encoded can be a file path or a nucleotide string.
    """

    if input_variable is None:
        raise ValueError("Input variable can not be None.")

    # Check if the input string is actually a file path to an existing file
    if isinstance(input_variable, (str, Path)):
        if Path(input_variable).is_file():
            with Path(input_variable).open("r", encoding="utf-8") as file:
                input_variable = file.read().splitlines()
        else:
            input_variable = [str(input_variable)]

    if input_type == InputTypes.FILEPATHS:
        check_paths(input_variable)
    elif input_type == InputTypes.ANCHORS:
        check_anchors(input_variable)
    elif input_type == InputTypes.ARTIFACTS:
        check_artifacts(input_variable)
    else:
        raise ValueError(f"Invalid input type: {input_type}.")


def check_artifacts(input_list: list[str]) -> None:
    """Aux function to check anchors"""
    for input_element in input_list:
        if not set(input_element).issubset(set(["A", "C", "T", "G"])):
            logging.error(
                f"Artifacts do not contain nucleotides ACTG only: {input_element}."
            )
            raise ValueError


def check_paths(input_list: list[str]) -> None:
    """Aux function to check paths"""
    for input_str in input_list:
        if not Path(input_str).is_file():
            logging.error(f"Element {input_str} from input list is not a filepath.")
            raise ValueError


def check_anchors(input_list: list[str]) -> None:
    """Aux function to check anchors"""
    length_anchor = len(input_list[0])
    for input_element in input_list:
        if len(input_element) != length_anchor:
            logging.error(
                f"Anchors do not all have same length: {input_list[0], input_element}."
            )
            raise ValueError
        if not set(input_element).issubset(set(["A", "C", "T", "G"])):
            logging.error(
                f"Anchors do not contain nucleotides ACTG only: {input_element}."
            )
            raise ValueError


def execute_shell_script(logger: logging.Logger, command: str) -> None:
    """
    Executes a shell command and logs the stdout and stderr in real-time.

    Args:
        logger (logging.Logger): Logger object for logging the output.
        command (str): Shell command to be executed.

    Returns:
        None
    """
    try:
        logger.info("Start shell script.")
        logger.info(f"Running command:\n{command}")
        # Start the subprocess and open pipes to its stdout and stderr
        with subprocess.Popen(
            command,
            shell=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            bufsize=1,  # Line buffered
            universal_newlines=True,
        ) as proc:
            stdout, stderr = [], []
            # Real-time logging of stdout
            if proc.stdout:
                for line in iter(proc.stdout.readline, ""):
                    logger.info(f"Script output: {line.strip()}")
                    stdout.append(line)
            # Real-time logging of stderr
            if proc.stderr:
                for line in iter(proc.stderr.readline, ""):
                    logger.error(f"Script error: {line.strip()}")
                    stderr.append(line)

            proc.wait()  # Wait for the subprocess to exit
            if proc.returncode != 0:
                raise subprocess.CalledProcessError(
                    proc.returncode, command, "".join(stdout), "".join(stderr)
                )
            else:
                logger.info("Shell script execution completed successfully.")

    except subprocess.CalledProcessError as e:
        logger.error(f"Command '{e.cmd}' returned non-zero exit status {e.returncode}.")
        if e.output:
            logger.error(f"Standard Output:\n{e.output}")
        if e.stderr:
            logger.error(f"Error Occurred:\n{e.stderr}")


def get_free_disk_space(
    directory: Path,
    logger: Optional[logging.Logger] = None,
    log_level: Optional[int] = None,
) -> float:
    """
    Gets the amount of free disk space for the given directory in GB.

    Args:
        directory (Path): The directory path to check disk space for.

    Returns:
        Optional[float]: The amount of free disk space in GB, or None if it cannot be determined.
    """

    logger = (
        logger
        if logger is not None
        else (
            create_or_load_logger(
                name="DiskSpaceLogger",
                log_level=log_level if log_level is not None else 10,
            )
        )
    )

    try:
        # Ensuring the directory is a Path object and resolving to absolute path
        directory = Path(directory).resolve()
        logger.info(f"Checking free disk space for: {directory}")

        # Running df -h command
        result = subprocess.run(
            ["df", "-h", str(directory)],
            capture_output=True,
            text=True,
            check=True,
        )
        output = result.stdout

        # Regex to match the line with disk usage information, capturing the available space
        match = re.search(r"^\S+\s+\S+\s+\S+\s+(\S+)(G|T)\s+.*$", output, re.M)
        if match:
            free_space, unit = match.groups()
            free_space = float(free_space)
            if unit == "T":  # Convert TB to GB if necessary
                free_space *= 1024
            logger.info(f"Free disk space: {free_space} GB")
            return free_space
        else:
            logger.error("Could not parse free disk space.")
            raise Exception  # pylint: disable=W0718,W0719
    except Exception as e:  # pylint: disable=W0718
        logger.error(f"Error checking free disk space: {e}")
        raise


def bytes_to_gb(
    file_size_bytes: int,
    logger: Optional[logging.Logger] = None,
    log_level: Optional[int] = None,
) -> float:
    """
    Converts a file size from bytes to gigabytes (GB), logs a warning if the file size is below 1GB,
    and raises an error if the file size is above 1TB.

    Args:
        file_size_bytes (int): The file size in bytes.
        logger (Any): A logging object for logging messages.

    Returns:
        float: The file size in gigabytes (GB).

    Raises:
        ValueError: If the file size is above 1TB.
    """

    logger = (
        logger
        if logger is not None
        else (
            create_or_load_logger(
                name="DefaultLogger",
                log_level=log_level if log_level is not None else DEFAULT_LOGGING_LEVEL,
            )
        )
    )

    size_gb = file_size_bytes / (1024**3)  # Convert bytes to gigabytes
    size_tb = file_size_bytes / (1024**4)  # Convert bytes to terabytes

    if size_tb > 1:
        logger.error(f"File size {size_gb:.2f}GB exceeds the maximum limit of 1TB.")
        raise ValueError(
            f"File size exceeds the maximum limit of 1TB. Size: {size_tb:.2f}TB"
        )
    elif size_gb < 1:
        logger.warning(f"File size is below 1GB. Size: {size_gb:.2f}GB")

    return size_gb
