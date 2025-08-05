"""
Set of auxiliary functions specific to SRAManager.
"""

import re
from enum import Enum, auto
from logging import Logger
from pathlib import Path
from typing import Optional, Tuple
from urllib.parse import urlparse

import boto3
import pandas as pd
from pysradb import SRAweb

from Tools.analysis_tools import create_or_load_logger

DEFAULT_LOGGING_LEVEL = 30

PAIRED_FASTQ_PATTERN = r"(.+?)(?:_)?(1|2)?\.fastq(\.gz)?$"
PAIRED_FILTERED_FASTQ_PATTERN = r"(.+?)(?:_)?(1|2)?(?:\.filtered)\.fastq(\.gz)?$"
PAIRED_UNMAPPED_FASTQ_PATTERN = r"(.+?)(?:\.unmapped)(?:_)?(1|2)?\.fastq(\.gz)?$"

MATCHING_PATTERN = {
    "no_filtering": PAIRED_FASTQ_PATTERN,
    "filtering": PAIRED_FILTERED_FASTQ_PATTERN,
    "unmapped": PAIRED_UNMAPPED_FASTQ_PATTERN,
}


def extract_srr_info(
    filepath: str,
    s3_vs_local: bool,
    logger: Optional[Logger] = None,
    log_level: Optional[int] = None,
) -> Tuple[str, str]:
    "Extract SRR and sra_df column"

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

    # Match the pattern against the file name
    match = re.match(r".*?(SRR\d+?)(?:_)?(1|2)?\.fastq(\.gz)?$", filepath)
    if match:
        srr_code, pair_end = match.group(1), (
            match.group(2) if match.group(2) else "1"
        )  # The SRRxxx code
        df_colname = f"fastq_{pair_end}_{'s3_path' if s3_vs_local else 'filepath'}"
        return srr_code, df_colname

    logger.error(f"Filepath {filepath} is not correctly formatted.")
    raise ValueError


def is_gse_format(s: str) -> bool:
    """GSE format check"""
    return isinstance(s, str) and bool(re.match(r"^GSE\d+$", s))


def is_gsm_format(s: str) -> bool:
    """GSM format check"""
    return isinstance(s, str) and bool(re.match(r"^GSM\d+$", s))


def is_srp_format(s: str) -> bool:
    """SRP format check"""
    return isinstance(s, str) and bool(re.match(r"^SRP\d+$", s))


def is_srs_format(s: str) -> bool:
    """SRS format check"""
    return isinstance(s, str) and bool(re.match(r"^SRS\d+$", s))


def is_srx_format(s: str) -> bool:
    """SRX format check"""
    return isinstance(s, str) and bool(re.match(r"^SRX\d+$", s))


def is_srr_format(s: str) -> bool:
    """SRR format check"""
    return isinstance(s, str) and bool(re.match(r"^SRR\d+$", s))


def is_samn_format(s: str) -> bool:
    """SAMN format check"""
    return isinstance(s, str) and bool(re.match(r"^SAMN\d+$", s))


def is_prjna_format(s: str) -> bool:
    """PRJNA format check"""
    return isinstance(s, str) and bool(re.match(r"^PRJNA\d+$", s))


COLUMNS_TO_KEEP = [
    "study_accession",
    "sample_accession",
    "experiment_accession",
    "experiment_alias",
    "biosample",
    "bioproject",
    "study_title",
    "experiment_description",
    "source_name",
    "organism_taxid",
    "library_strategy",
    "library_source",
    "library_layout",
    "instrument_model",
    "total_spots",
    "total_size",
    "run_total_spots",
    "run_total_bases",
    "run_alias",
    "public_filename",
    "public_size",
    "public_date",
    "public_md5",
    "public_url",
    "aws_url",
]


def format_srp_metadata_df(metadata_df: pd.DataFrame) -> pd.DataFrame:
    """
    Auxiliary function to format the metadata dataframe obtained from an SRP accession.
    """

    assert not metadata_df["run_accession"].duplicated().any()
    assert (metadata_df["experiment_title"] == metadata_df["experiment_desc"]).all()
    # assert metadata_df["organism_taxid"].nunique() == 1
    assert (metadata_df["instrument"] == metadata_df["instrument_model"]).all()
    assert metadata_df["ncbi_access_type"].nunique() == 1
    assert metadata_df["ncbi_free_egress"].nunique() == 1
    # assert (
    #     metadata_df[["experiment_alias", "library_name"]].isna().sum(axis=1).unique()[0]
    #     == 1
    # )
    metadata_df["experiment_alias"].fillna(metadata_df["library_name"], inplace=True)
    metadata_df["experiment_alias"] = metadata_df["experiment_alias"].str.extract(
        r"(GSM\d+)"
    )

    try:
        metadata_df = pd.concat(
            [
                metadata_df,
                metadata_df["experiment_desc"].apply(
                    lambda s: pd.Series(
                        data=re.split(r"\s*[:;]\s*", s),
                        index=[
                            "experiment_alias_check",
                            "experiment_description",
                            "organism_name_check",
                            "library_strategy_check",
                        ],
                    )
                ),
            ],
            axis=1,
        )
    except ValueError:
        metadata_df["experiment_description"] = metadata_df["experiment_desc"]

    # assert (
    #     metadata_df["experiment_alias_check"] == metadata_df["experiment_alias"]
    # ).all()
    # assert (metadata_df["organism_name_check"] == metadata_df["organism_name"]).all()
    # assert (
    #     metadata_df["library_strategy_check"] == metadata_df["library_strategy"]
    # ).all()

    # metadata_df = metadata_df[
    #     (metadata_df["library_strategy"] == "RNA-Seq")
    #     & (metadata_df["organism_taxid"] == "10090")
    # ]

    # assert metadata_df["library_selection"].nunique() == 1
    # # assert metadata_df["public_semantic_name"].nunique() == 1
    # # assert metadata_df["public_supertype"].nunique() == 1
    # assert metadata_df["public_version"].nunique() == 1
    # # assert metadata_df["aws_access_type"].nunique() == 1
    # # assert metadata_df["aws_free_egress"].nunique() == 1
    # # assert metadata_df["public_sratoolkit"].nunique() == 1
    # assert metadata_df["sample_title"].isna().all()
    # # assert (metadata_df['public_url'] == metadata_df['ncbi_url']).all()

    out = metadata_df.copy()
    out.set_index("run_accession", inplace=True)
    out = out[COLUMNS_TO_KEEP]

    return out


class LibraryLayout(Enum):
    "Enum to describe possible library layouts."
    SINGLE = auto()
    PAIRED = auto()


def determine_layout(list_of_fastqs: list[Path]) -> LibraryLayout:
    "This function determines the layout based on the number of FASTQ files"
    if len(list_of_fastqs) == 1:
        return LibraryLayout.SINGLE
    elif len(list_of_fastqs) == 2:
        return LibraryLayout.PAIRED
    else:
        # Handle cases where the number of FASTQ files is unexpected
        raise ValueError("Unexpected number of FASTQ files.")


def check_file_in_s3(
    s3_bucket: str,
    s3_url: str,
    logger: Optional[Logger] = None,
    log_level: Optional[int] = None,
) -> Tuple[str, str]:
    """Check if a file exists in the specified S3 bucket and return its path and file name.

    Args:
        s3_url (str): The S3 URL of the file (e.g., 's3://my-bucket/path/to/myfile.txt').

    Returns:
        tuple: (file_path_within_bucket, file_name) if file exists, otherwise (None, None).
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

    # Parse the S3 URL to extract the bucket name and the file path within the bucket
    parsed_url = urlparse(s3_url)
    if parsed_url.netloc != s3_bucket:
        raise ValueError(
            "The bucket name in the URL does not match the specified bucket name."
        )

    file_path_within_bucket = parsed_url.path.lstrip("/")  # Remove leading '/' if present
    file_name = file_path_within_bucket.split("/")[-1]  # Extract file name

    # Create an S3 client
    s3_client = boto3.client("s3")

    try:
        # Check if the file exists by trying to get its metadata
        s3_client.head_object(Bucket=s3_bucket, Key=file_path_within_bucket)
        return file_path_within_bucket, file_name
    except s3_client.exceptions.ClientError as e:
        # If the error code is 404, the object does not exist
        if e.response["Error"]["Code"] == "404":
            logger.error(f"Error 404: object {s3_url} does not exist.")
            raise ValueError from e
        else:
            # Re-raise the exception if it was not a 404 error
            logger.error(f"An error occurred when checking file {s3_url} in s3.")
            raise


def get_accession_ids(
    gse_accession: Optional[str],
    srp_accession: Optional[str] = None,
    logger: Optional[Logger] = None,
    log_level: Optional[int] = None,
) -> Tuple[str, str]:
    """
    Takes as input either a GSE accession number or an SRP accession number
    and downloads the corresponding metadata.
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

    # Obtain SRP accession and check formatting.
    if ((gse_accession is None) and (srp_accession is None)) or (
        (gse_accession is not None) and (srp_accession is not None)
    ):
        logger.error(
            "Only one of the arguments must not be None."
            f"Currently have gse_accession {gse_accession} and srp_accession {srp_accession}."
        )
        raise ValueError

    if gse_accession is not None:
        if not is_gse_format(gse_accession):
            logger.error(f"GSE accession: {gse_accession} is not correctly formatted.")
            raise ValueError
        gse_query = SRAweb().gse_to_srp(gse_accession).set_index("study_alias")
        if not gse_query.size == 1:
            logger.error(
                "Query returned by pysradb is not correctly formatted."
                f"DataFrame should contain only one entry: {gse_query}"
            )
            raise ValueError
        srp_accession = gse_query.loc[gse_accession, "study_accession"]
    else:
        assert isinstance(srp_accession, str)
        if not is_srp_format(srp_accession):
            logger.error(f"SRP accession: {srp_accession} is not correctly formatted.")
            raise ValueError
        srp_query = SRAweb().srp_to_gse(srp_accession).set_index("study_accession")
        if not srp_query.size == 1:
            logger.error(
                "Query returned by pysradb is not correctly formatted."
                f"DataFrame should contain only one entry: {srp_query}"
            )
            raise ValueError
        gse_accession = srp_query.loc[srp_accession, "study_alias"]

    if not isinstance(gse_accession, str) or not is_gse_format(gse_accession):
        logger.error(f"GSE accession: {gse_accession} is not correctly formatted.")
        raise ValueError
    if not isinstance(srp_accession, str) or not is_srp_format(srp_accession):
        logger.error(f"SRP accession: {srp_accession} is not correctly formatted.")
        raise ValueError

    return gse_accession, srp_accession


def list_s3_fastq_files(
    bucket: str,
    prefix: str,
    logger: Optional[Logger] = None,
    log_level: Optional[int] = None,
) -> pd.DataFrame:
    """
    Lists FASTQ files (.fastq, .fastq.gz) in an S3 bucket and organizes them into a DataFrame.

    Args:
        bucket (str): The S3 bucket name.
        prefix (str): The file path prefix within the S3 bucket.

    Returns:
        pd.DataFrame: A DataFrame with SRA accession numbers as index and columns
        for S3 paths of fastq_1 and fastq_2 files.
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

    s3_client = boto3.client("s3")

    files: list[str] = []
    # Paginate through all objects in the bucket with the specified prefix
    paginator = s3_client.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
        files.extend(
            obj["Key"]
            for obj in page.get("Contents", [])
            if re.search(r"\.fastq(\.gz)?$", obj["Key"])
        )

    # Organize files by SRA accession number
    file_map: dict[str, dict[str, Optional[str]]] = {}
    for file in files:
        match = re.match(PAIRED_FASTQ_PATTERN, Path(file).name)
        if match:
            sra_id, pair_end = match.groups()[:2]
            pair_end = pair_end if pair_end else "1"
            if sra_id not in file_map:
                file_map[sra_id] = {"fastq_1_s3_path": None, "fastq_2_s3_path": None}
            file_map[sra_id][f"fastq_{pair_end}_s3_path"] = f"s3://{bucket}/{file}"

    df = pd.DataFrame.from_dict(file_map, orient="index")
    return df


def list_local_fastq_files(
    directory: Path,
    logger: Optional[Logger] = None,
    log_level: Optional[int] = None,
    is_filtered: str = "no_filtering",
    matching_pattern: Optional[str] = None,
) -> pd.DataFrame:
    """
    Lists FASTQ files (.fastq, .fastq.gz) in a local directory
    recursively and organizes them into a DataFrame.
    Prioritizes .fastq.gz files over .fastq when both
    are present for the same SRA ID and pair end.

    Args:
        directory (Path): The local directory path to start the search from.

    Returns:
        pd.DataFrame: A DataFrame with SRA accession numbers as index
        and columns for paths of fastq_1 and fastq_2 files.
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

    file_map: dict[str, dict[str, Optional[str]]] = {}
    try:
        matching_pattern = (
            MATCHING_PATTERN[is_filtered]
            if matching_pattern is None
            else matching_pattern
        )
    except KeyError as exc:
        logger.error(
            f"Incorrect parameter is_filtered: {is_filtered}.\n"
            f"Must be one of {MATCHING_PATTERN.keys()}."
        )
        raise ValueError from exc

    # Recursively search for FASTQ files
    for file in directory.rglob("*"):
        if file.is_file() and re.search(r"\.fastq(\.gz)?$", file.name):
            match = re.match(matching_pattern, file.name)
            if match:
                sra_id, pair_end, gz = match.groups()
                pair_end = pair_end if pair_end else "1"
                file_key = f"fastq_{pair_end}_filepath"
                current_file_path = str(file)

                # Decide whether to update the file path in the map
                if sra_id in file_map and (existing_file := file_map[sra_id][file_key]):
                    assert isinstance(existing_file, str)
                    # Existing file handling
                    existing_file_is_gz = existing_file.endswith(".gz")
                    if gz and not existing_file_is_gz:
                        # Replace existing .fastq with .fastq.gz
                        file_map[sra_id][file_key] = current_file_path
                        logger.warning(
                            f"Multiple files for {sra_id}_{pair_end}. Prioritizing .fastq.gz file."
                        )
                    elif not gz and existing_file_is_gz:
                        # Ignore current .fastq file as .fastq.gz already exists
                        pass
                    else:
                        # Log warning if another file of the same type is found
                        logger.warning(
                            f"Multiple files for {sra_id}_{pair_end}. Keeping first encountered."
                        )
                else:
                    # New file entry
                    if sra_id not in file_map:
                        file_map[sra_id] = {
                            "fastq_1_filepath": None,
                            "fastq_2_filepath": None,
                        }
                    file_map[sra_id][file_key] = current_file_path

    df = pd.DataFrame.from_dict(file_map, orient="index")
    return df


def find_sra_folders(
    directory: Path,
    logger: Optional[Logger] = None,
    log_level: Optional[int] = None,
) -> pd.DataFrame:
    """
    Searches for folders containing .sra files and returns a DataFrame with SRA accession numbers,
    the folder path, and the .sra file path.

    Args:
        directory (Path): The root directory to start the search from.

    Returns:
        pd.DataFrame: A DataFrame indexed by SRA accession numbers
          with columns for 'prefetch_folderpath' and 'sra_filepath'.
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

    sra_info: dict[str, dict[str, Optional[str]]] = {}

    # Search for .sra files and their containing folders
    for sra_file in directory.rglob("*.sra"):
        sra_id = (
            sra_file.stem
        )  # Assuming the .sra filename without extension is the SRA accession number
        folder_path = sra_file.parent
        sra_info[sra_id] = {
            "prefetch_folderpath": str(folder_path),
            "sra_filepath": str(sra_file),
        }

    df = pd.DataFrame.from_dict(sra_info, orient="index")
    return df
