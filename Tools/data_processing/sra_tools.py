"""
Main class for SRA data management.
"""

import logging
import re
import subprocess
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from functools import partial
from pathlib import Path
from typing import Optional, Union

import boto3
import pandas as pd
from attrs import define, field
from botocore.exceptions import ClientError
from pysradb import SRAweb

from Tools.analysis_tools import (
    bytes_to_gb,
    create_or_load_logger,
    ensure_list,
    execute_shell_script,
    get_free_disk_space,
)
from Tools.data_processing.sra_tools_aux import (
    COLUMNS_TO_KEEP,
    LibraryLayout,
    check_file_in_s3,
    determine_layout,
    extract_srr_info,
    find_sra_folders,
    format_srp_metadata_df,
    get_accession_ids,
    is_gsm_format,
    is_prjna_format,
    is_samn_format,
    is_srp_format,
    is_srr_format,
    is_srs_format,
    is_srx_format,
    list_local_fastq_files,
    list_s3_fastq_files,
)

S3_BUCKET = "jaimemain"
SRA_METADATA_COLUMNS = COLUMNS_TO_KEEP + [
    "gse_accession",
    "prefetch_folderpath",
    "sra_filepath",
    "fastq_1_filepath",
    "fastq_2_filepath",
    "fastq_1_s3_path",
    "fastq_2_s3_path",
]


@define(kw_only=True)
class SRAManager:
    """
    Class to manage all the data manipulations related to files stored in the
    Sequence Read Archive (SRA).

    sramanager = SRAManager()

    sramanager.process_gse_accession("GSE123456")
    sramanager.check_data()


    sramanager.add_gse_accession("GSE123456")
    sramanager.prefetch_sra
    sramanager.fasterq_dump
    sramanager.compress
    sramanager.upload_to_s3
    sramanager.download_from_s3

    """

    sra_metadata: pd.DataFrame = field(init=False)

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.sra_metadata = pd.DataFrame(columns=SRA_METADATA_COLUMNS)

        self.base_logger = create_or_load_logger(name="BaseLogger", log_level=self.base_log_level)
        self.shell_logger = create_or_load_logger(name="ShellLogger", log_level=self.shell_log_level)

    def _check_srr_accession_list(
        self, srr_accession_list: Optional[Union[str, list[str], pd.Series]] = None
    ) -> list[str]:
        "Aux function to parse list of SSR."
        if srr_accession_list is not None:
            srr_accession_list = ensure_list(srr_accession_list)
            if not all(is_srr_format(srr_accession) for srr_accession in srr_accession_list):
                self.base_logger.error(f"SRR accessions not correctly formatted:\n {srr_accession_list}")
                raise ValueError
        else:
            srr_accession_list = list(self.sra_metadata.index)

        if len(srr_accession_list) != len(set(srr_accession_list)):
            self.base_logger.error("List contains duplicated SRR accessions.")
            raise ValueError

        return srr_accession_list

    def _check_correctness_metadata_df(self) -> None:
        if self.sra_metadata.duplicated().any():
            self.base_logger.error("Metadata dataframe contains duplicated rows.")
            raise ValueError
        if self.sra_metadata.index.has_duplicates:
            self.base_logger.error("Metadata dataframe contains duplicated indices.")
            raise ValueError

    def _check_existence_files(self) -> None:
        local_filepaths = (
            self.sra_metadata[
                [
                    "sra_filepath",
                    "fastq_1_filepath",
                    "fastq_2_filepath",
                ]
            ]
            .stack()
            .to_list()
        )
        for filepath in local_filepaths:
            if not Path(filepath).exists():
                self.base_logger.error(f"File {filepath} stored in the metadata can not be found.")
                raise ValueError

        s3_filepaths = self.sra_metadata[["fastq_1_s3_path", "fastq_2_s3_path"]].stack().to_list()
        for s3_filepath in s3_filepaths:
            _ = check_file_in_s3(S3_BUCKET, s3_filepath, self.base_logger)

    def _check_library_layout_match_files(self) -> None:
        pass

    def _check_data(self) -> None:
        """
        General function to check that sra_metadata table contains valid data.
        """
        if self.sra_metadata.size == 0:
            self.base_logger.info("SRA accession database is empty.")
            return
        self._check_correctness_metadata_df()
        self._check_existence_files()
        self._check_library_layout_match_files()
        assert (
            self.sra_metadata[
                [
                    "study_accession",
                    "sample_accession",
                    "experiment_accession",
                    "experiment_alias",
                    "biosample",
                    "bioproject",
                ]
            ]
            .apply(
                lambda u: all(
                    [
                        is_srp_format(u["study_accession"]),
                        is_srs_format(u["sample_accession"]),
                        is_srx_format(u["experiment_accession"]),
                        is_gsm_format(u["experiment_alias"]),
                        is_samn_format(u["biosample"]),
                        is_prjna_format(u["bioproject"]),
                    ]
                ),
                axis=1,
            )
            .all()
        )

    def _prepare_prefetch(
        self,
        srr_accession_list: list[str],
        output_dir: Path,
        skip_processed: bool,
    ) -> list[str]:
        """
        Scraping .sra files.
        """
        # Scrape files from target folder
        self.base_logger.info(f"Scraping .sra files from output directory {output_dir}")
        self._analyze_scraped_files(
            find_sra_folders(output_dir, logger=self.base_logger),
            ["prefetch_folderpath", "sra_filepath"],
        )

        # Check integrity metadata dataframe
        self._check_data()

        # Skip SRR accessions that already have a .sra folder/file in the output folder.
        if skip_processed:
            srr_accession_list = self._filter_processed_accessions(
                srr_accession_list=srr_accession_list,
                metadata_column="prefetch_folderpath",
            )

        # Check if any SRR must be prefetched, estimate disk space if so.
        if len(srr_accession_list) > 0:
            self.base_logger.info(
                f"List of SRR files to prefetch ({len(srr_accession_list)}):\n \
                                  {srr_accession_list}"
            )
            get_free_disk_space(directory=output_dir, logger=self.base_logger)
        else:
            self.base_logger.info("No SRR files to prefetch.")

        return srr_accession_list

    def _prepare_fastq_dump(
        self,
        srr_accession_list: list[str],
        output_dir: Path,
        tmp_dir: Path,
        n_process: int,
        skip_processed: bool,
        errors: str = "raise",
    ) -> list[str]:
        """
        Scraping FASTQ files locally.
        """
        # Scrape files from target folder.
        self.base_logger.info(f"Scraping FASTQ files from output directory {output_dir}")
        self._analyze_scraped_files(
            list_local_fastq_files(output_dir, logger=self.base_logger),
            ["fastq_1_filepath", "fastq_2_filepath"],
        )

        # Check integrity metadata dataframe
        self._check_data()

        # Skip SRR accessions that already have a fastq file in the output folder.
        if skip_processed:
            srr_accession_list = self._filter_processed_accessions(
                srr_accession_list=srr_accession_list, metadata_column="fastq_1_filepath"
            )

        # Check that SRR files to fastq-dump have been prefetched.
        # If prefetch folderpath is missing, then must prefetch first.
        if not (
            miss_prefetch_folders := self.sra_metadata.loc[
                self.sra_metadata["prefetch_folderpath"].isna()
            ].index.intersection(pd.Index(srr_accession_list))
        ).empty:
            self.base_logger.warning(
                f"\nRequested SRA prefetched folders {list(miss_prefetch_folders)} are unavailable."
                "\nOmitting those SRA accessions from fasterq-dump call."
                "\nPrefetch those accession numbers before re-running fasterq_dump."
            )
            srr_accession_list = [item for item in srr_accession_list if item not in miss_prefetch_folders]
        # If folders are present but files missing, then raise an error.
        if (
            not (
                missing_prefetched_sra_files := self.sra_metadata.loc[
                    self.sra_metadata["sra_filepath"].isna()
                ].index.intersection(pd.Index(srr_accession_list))
            )
            .difference(miss_prefetch_folders)
            .empty
        ):
            self.base_logger.error(
                f"\nRequested SRA prefetched files {missing_prefetched_sra_files} are unavailable."
                "\nHowever, SRA folders are present. Check for any errors in the metadata."
            )
            raise ValueError

        # Check if any SRR must be fasterq-dumped, estimate disk space if so.
        if len(srr_accession_list) > 0:
            self.base_logger.info(
                f"List of SRR accessions to fastq-dump ({len(srr_accession_list)}):\n \
                    {srr_accession_list}"
            )
            self._estimate_disk_space_for_fasterq_dump(
                srr_accession_list=srr_accession_list,
                n_process=n_process,
                fasterq_dump_workdir=tmp_dir,
                errors=errors,
            )
            get_free_disk_space(directory=output_dir, logger=self.base_logger)
        else:
            self.base_logger.info("No files to process with fasterq-dump.")

        return srr_accession_list

    def _prepare_compress(
        self,
        srr_accession_list: list[str],
    ) -> list[Path]:

        if not (
            accessions_wo_fastq := self.sra_metadata.loc[
                self.sra_metadata[["fastq_1_filepath", "fastq_2_filepath"]].isna().all(axis=1)
            ].index.intersection(pd.Index(srr_accession_list))
        ).empty:
            self.base_logger.warning(
                f"\nRequested SRA accessions to compress {list(accessions_wo_fastq)} unavailable."
                "\nOmitting those SRA accessions from gzip call."
                "\nFasterq_dump those accession numbers before re-running compress."
            )
            srr_accession_list = [item for item in srr_accession_list if item not in accessions_wo_fastq]

        file_path_list = [
            Path(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"])
            for srr_accession in srr_accession_list
            if not pd.isna(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"])
        ] + [
            Path(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"])
            for srr_accession in srr_accession_list
            if not pd.isna(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"])
        ]

        if len(fastqs_already_compressed := [file for file in file_path_list if file.suffix == ".gz"]) > 0:
            self.base_logger.info(
                f"\nRequested FASTQ files to compress \
                {list(fastqs_already_compressed)} are already compressed."
                "\nOmitting those FASTQ files from gzip call."
            )
            file_path_list = [item for item in file_path_list if item not in fastqs_already_compressed]

        if len(file_path_list) > 0:
            self.base_logger.info(
                f"List of FASTQ files to compress ({len(file_path_list)}):\n \
                                {file_path_list}"
            )
        else:
            self.base_logger.info("No FASTQ file to compress.")

        return file_path_list

    def _prepare_s3_upload(
        self,
        srr_accession_list: list[str],
        bucket_folderpath: str,
        skip_processed: bool,
    ) -> list[Path]:
        """
        Scraping FASTQ files in s3.
        """
        # Scrape files from target folder
        self.base_logger.info(f"Scraping FASTQ files from s3 bucket {S3_BUCKET}/{bucket_folderpath}")
        self._analyze_scraped_files(
            list_s3_fastq_files(bucket=S3_BUCKET, prefix=bucket_folderpath, logger=self.base_logger),
            ["fastq_1_s3_path", "fastq_2_s3_path"],
        )

        # Check integrity metadata dataframe
        self._check_data()

        # Skip SRR accessions that already have a fastq file in the s3 folder.
        if skip_processed:
            srr_accession_list = self._filter_processed_accessions(
                srr_accession_list=srr_accession_list, metadata_column="fastq_1_s3_path"
            )

        # Look for fastq files that must be uploaded to s3.
        # Call to _check_data makes sure there's the appropriate correspondence between
        # library layout and number of files.
        if not (
            missing_fastq_dumped_files := self.sra_metadata[
                self.sra_metadata[["fastq_1_filepath", "fastq_2_filepath"]].isna().all(axis=1)
            ].index.intersection(pd.Index(srr_accession_list))
        ).empty:
            self.base_logger.warning(
                f"\nRequested SRA FASTQ files {list(missing_fastq_dumped_files)} are unavailable."
                "\nOmitting those SRA accessions from upload to s3 call."
                "\nfasterq-dump those accession numbers before re-running upload to s3."
            )
            srr_accession_list = [
                item for item in srr_accession_list if item not in missing_fastq_dumped_files
            ]

        file_path_list = [
            Path(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"])
            for srr_accession in srr_accession_list
            if not pd.isna(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"])
        ] + [
            Path(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"])
            for srr_accession in srr_accession_list
            if not pd.isna(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"])
        ]

        if len(file_path_list) > 0:
            self.base_logger.info(
                f"List of FASTQ files to upload ({len(file_path_list)}):\n \
                                  {file_path_list}"
            )
        else:
            self.base_logger.info("No FASTQ file to upload.")

        return file_path_list

    def _prepare_s3_download(
        self,
        srr_accession_list: list[str],
        output_dir: Path,
        bucket_folderpath: str,
        skip_processed: bool,
    ) -> list[str]:
        """
        Scraping FASTQ files in local directory.
        """
        # Scrape files from source folder
        self.base_logger.info(f"Scraping FASTQ files from s3 bucket {S3_BUCKET}/{bucket_folderpath}")
        self._analyze_scraped_files(
            list_s3_fastq_files(bucket=S3_BUCKET, prefix=bucket_folderpath, logger=self.base_logger),
            ["fastq_1_s3_path", "fastq_2_s3_path"],
        )

        # Scrape files from target folder
        self.base_logger.info(f"Scraping FASTQ files from output directory {output_dir}")
        self._analyze_scraped_files(
            list_local_fastq_files(output_dir, logger=self.base_logger),
            ["fastq_1_filepath", "fastq_2_filepath"],
        )

        # Check integrity metadata dataframe
        self._check_data()

        # Skip SRR accessions that already have a fastq file in the local folder.
        if skip_processed:
            srr_accession_list = self._filter_processed_accessions(
                srr_accession_list=srr_accession_list, metadata_column="fastq_1_filepath"
            )

        # Look for fastq files that must be downloaded from s3.
        # Call to _check_data makes sure there's the appropriate correspondence between
        # library layout and number of files.
        if not (
            missing_s3_files := self.sra_metadata[
                self.sra_metadata[["fastq_1_s3_path", "fastq_2_s3_path"]].isna().all(axis=1)
            ].index.intersection(pd.Index(srr_accession_list))
        ).empty:
            self.base_logger.warning(
                f"\nRequested SRA FASTQ files in s3 {list(missing_s3_files)} are unavailable."
                "\nOmitting those SRA accessions from download from s3 call."
                "\nRun locally fasterq-dump and upload to s3 those accession numbers."
            )
            srr_accession_list = [item for item in srr_accession_list if item not in missing_s3_files]

        # Look for fastq files that must be downloaded from s3.
        s3_file_path_list = [
            self.sra_metadata.loc[srr_accession, "fastq_1_s3_path"]
            for srr_accession in srr_accession_list
            if not pd.isna(self.sra_metadata.loc[srr_accession, "fastq_1_s3_path"])
        ] + [
            self.sra_metadata.loc[srr_accession, "fastq_2_s3_path"]
            for srr_accession in srr_accession_list
            if not pd.isna(self.sra_metadata.loc[srr_accession, "fastq_2_s3_path"])
        ]

        if len(s3_file_path_list) > 0:
            self.base_logger.info(
                f"List of FASTQ files to download ({len(s3_file_path_list)}):\n \
                                  {s3_file_path_list}"
            )
            get_free_disk_space(directory=output_dir, logger=self.base_logger)
        else:
            self.base_logger.info("No FASTQ file to download.")

        return s3_file_path_list

    def _analyze_scraped_files(self, local_files: pd.DataFrame, columns_in_sra_metadata: list[str]) -> None:
        # Subset to those files whose SRA accession is in metadata.
        local_files = local_files.loc[local_files.index.intersection(self.sra_metadata.index)]

        if len(local_files) > 0:
            # First complete any missing entries.
            missing_in_dataframe = self.sra_metadata.loc[
                self.sra_metadata[columns_in_sra_metadata[0]].isna()
            ].index.intersection(local_files.index)
            if len(missing_in_dataframe) > 0:
                self.base_logger.info(
                    f"\nFound sra/fastq files for {len(local_files.index)} SRA accessions\n \
                    {list(missing_in_dataframe)} with missing files in metadata."
                    "\nUpdating dataframe with those files."
                )
                self.sra_metadata.loc[missing_in_dataframe, columns_in_sra_metadata] = self.sra_metadata.loc[
                    missing_in_dataframe, columns_in_sra_metadata
                ].fillna(local_files.loc[missing_in_dataframe, columns_in_sra_metadata])
            # Then check any discrepancies
            already_existing_in_dataframe = self.sra_metadata.loc[
                ~self.sra_metadata[columns_in_sra_metadata[0]].isna()
            ].index.intersection(local_files.index)
            if len(already_existing_in_dataframe) > 0 and not (
                existing_df := self.sra_metadata.loc[
                    already_existing_in_dataframe, columns_in_sra_metadata
                ].astype(str)
            ).equals(
                scraped_df := local_files.loc[already_existing_in_dataframe, columns_in_sra_metadata].astype(
                    str
                )
            ):
                self.base_logger.warning(
                    "There is a discrepancy between paths stored in df and scraped from folder."
                    f"\nStored in df: {existing_df}"
                    f"\nScraped from folder: {scraped_df}"
                )
        else:
            self.base_logger.info(
                "Found no sra/fastq files in output directory that match requested SRA accessions."
            )

    def _filter_processed_accessions(self, srr_accession_list: list[str], metadata_column: str) -> list[str]:
        """
        Auxiliary function to filter out from an SSR accession list all those
        entries for which there is a filepath present in the metadata_column
        column of the sra_metadata dataframe.
        """
        updated_srr_accession_list = [
            srr_accession
            for srr_accession in srr_accession_list
            if pd.isna(self.sra_metadata.loc[srr_accession, metadata_column])
        ]
        if (
            n_srr_list := len(
                srr_present := list(set(srr_accession_list).difference(set(updated_srr_accession_list)))
            )
        ) > 0:
            self.base_logger.info(f"Omitting {n_srr_list} SRR accessions already processed: {srr_present}")
        return updated_srr_accession_list

    def _estimate_disk_space_for_fasterq_dump(
        self,
        srr_accession_list: list[str],
        n_process: int,
        fasterq_dump_workdir: Path,
        errors: str = "raise",
    ) -> None:
        """
        Auxiliary function to estimate available disk space and warn if not enough.
        """

        gb_space = get_free_disk_space(directory=fasterq_dump_workdir, logger=self.base_logger)
        sra_file_space_max = bytes_to_gb(int(self.sra_metadata.loc[srr_accession_list, "total_size"].max()))
        needed_gb_space = n_process * sra_file_space_max * 20

        self.base_logger.info(
            "\nFasterq-dump needs 20x disk space to process a file."
            f"\nFasterq-dump is being done in a volume that has {gb_space}GB of space."
            f"\nLargest file to fasterq-dump is {sra_file_space_max:.1f}GB in size."
            f"\nRunning {n_process} in parallel may require up to {needed_gb_space:.1f}GB."
        )
        if needed_gb_space > gb_space * 0.7:
            self.base_logger.warning("Available space may not be enough to process the samples.")
        if needed_gb_space > gb_space * 0.9:
            if errors == "raise":
                self.base_logger.error("Not enough disk space to run fasterq-dump.")
                raise Exception  # pylint: disable=W0719
            elif errors == "warn":
                self.base_logger.warning("Not enough disk space to run fasterq-dump.")
            else:
                self.base_logger.error(f"Parameter errors: {errors} should be raise or warn.")
                raise ValueError

    def process_gse_accession(
        self,
        bucket_folderpath: str,
        output_dir: Path = Path.cwd(),
        gse_accession: Optional[str] = None,
        srp_accession: Optional[str] = None,
        n_process: int = 4,
        n_threads: int = 4,
    ) -> None:
        """
        Processes a given GEO Series (GSE) accession or SRA Project (SRP) accession by downloading
        the corresponding sequencing data files to a specified output directory, with options for
        parallel processing. Prefetches .sra files from SRA NIH server, fasterq-dumps, uploads
        to s3.

        Parameters:
            bucket_folderpath (str): s3 path to folder where FASTQ files will be stored
            output_dir (Path): Local directory where files are processed and stored.
                Defaults to the current working directory.
            gse_accession (Optional[str]): The GEO Series accession number (e.g., GSE#####).
                If provided, the function will focus on processing this accession. Default: None.
            srp_accession (Optional[str]): The SRA Project accession number (e.g., SRP#####).
                This is an alternative to the GSE accession, either gse_accession or srp_accession
                must be provided, but only one.  Default: None.
            n_process (int): The number of parallel processes to use for processing. Default is 4.
            n_threads (int): The number of threads per process to use for processing. Default is 4.

        Returns:
            None
        """
        self.add_gse_accession(gse_accession=gse_accession, srp_accession=srp_accession)
        srr_accession_list = self.sra_metadata[self.sra_metadata["gse_accession"] == gse_accession].index
        self.prefetch_sra(
            srr_accession_list=srr_accession_list,
            output_dir=Path(output_dir),
            n_process=n_process,
        )
        self.fasterq_dump(
            srr_accession_list=srr_accession_list,
            n_process=n_process,
            n_threads=n_threads,
        )
        self.compress(
            srr_accession_list=srr_accession_list,
            n_process=n_process,
        )
        self.upload_to_s3(
            bucket_folderpath=bucket_folderpath,
            srr_accession_list=srr_accession_list,
        )

    def add_gse_accession(
        self, gse_accession: Optional[str] = None, srp_accession: Optional[str] = None
    ) -> Optional[pd.DataFrame]:
        """
        Processes a GEO Series (GSE) accession or SRA Project (SRP) accession: downloads and
        formats the metadata to stage for further download and processing.

        Parameters:
            gse_accession (Optional[str]): The GEO Series accession number (e.g., GSE#####).
                If provided, the function will focus on processing this accession. Default: None.
            srp_accession (Optional[str]): The SRA Project accession number (e.g., SRP#####).
                This is an alternative to the GSE accession, either gse_accession or srp_accession
                must be provided, but only one.  Default: None.

        Returns:
            Optional[pd.DataFrame]: returns a dataframe if metadata could not be properly
            formatted and appended to the main metadata dataframe.
        """
        self._check_data()
        gse_accession, srp_accession = get_accession_ids(gse_accession, srp_accession, self.base_logger)

        # Use pysradb to download the corresponding metadata.
        try:
            downloaded_sra_metadata = SRAweb().sra_metadata(srp_accession, detailed=True)
        except KeyError:
            self.base_logger.error(f"pysradb failed to query metadata for SRP: {srp_accession}.")

        if gse_accession in self.sra_metadata["gse_accession"]:
            self.base_logger.warning(f"GSE accession {gse_accession} is already present in the metadata.")

        if srp_accession in self.sra_metadata["study_accession"]:
            self.base_logger.warning(f"SRP accession {srp_accession} is already present in the metadata.")

        # Properly format the metadata and append to current metadata df.
        try:
            formatted_sra_metadata = format_srp_metadata_df(downloaded_sra_metadata)
            formatted_sra_metadata["gse_accession"] = gse_accession
            self.sra_metadata = pd.concat([self.sra_metadata, formatted_sra_metadata])
            self.sra_metadata.drop_duplicates(inplace=True)
            return None
        except ValueError as e:
            self.base_logger.error("Downloaded metadata could not be properly formatted.")
            self.base_logger.error(f"Raised ValueError: {e}")
            return downloaded_sra_metadata

    def prefetch_sra(
        self,
        srr_accession_list: Optional[Union[str, list[str]]] = None,
        output_dir: Path = Path.cwd(),
        skip_processed: bool = True,
        n_process: int = 4,
        dry_run: bool = False,
    ) -> None:
        """
        Initiates the prefetching of SRA (Sequence Read Archive) files based on
        their SRR accession numbers. This function allows for the downloading of
        single or multiple SRA files into a specified directory, with options
        to skip already prefetched files and to control the number of parallel download processes.

        Args:
            srr_accession_list (Optional[Union[str, list[str]]]): A single SRR accession number
                as a string or a list of SRR accession numbers to prefetch. If None, take the
                list of SRR accessions from the index of the self.sra_metadata dataframe.
            output_dir (Path): The directory where the SRA files will be
                downloaded. Defaults to the current working directory.
            skip_processed (bool): If True, skips the download of files that
                have already been prefetched in the output directory. Defaults to True.
            n_process (int): The number of parallel processes to use for downloading the files.
                Defaults to 4.

        Returns:
            None
        """
        srr_accession_list = self._check_srr_accession_list(srr_accession_list)
        output_dir = Path(output_dir)

        # Prepare for prefetch
        srr_accession_list = self._prepare_prefetch(
            srr_accession_list=srr_accession_list,
            output_dir=output_dir,
            skip_processed=skip_processed,
        )

        if dry_run:
            return

        # Execute prefetch
        with ThreadPoolExecutor(max_workers=n_process) as executor:
            # Map each SRA ID to the download_sra function, passing the output directory
            executor.map(
                partial(execute_shell_script, self.shell_logger),
                [
                    f"prefetch \
                    -O {output_dir.resolve()}/ \
                    -X 40000000 \
                    {srr_accession}"
                    for srr_accession in srr_accession_list
                ],
            )

        # Fill-in filepaths in metadata dataframe.
        for srr_accession in srr_accession_list:
            if (output_dir / srr_accession).exists():
                self.base_logger.info(
                    f"SRR accession {srr_accession} properly prefetched.\n"
                    f"Contents stored in {(output_dir/srr_accession).resolve()}"
                )
                self.sra_metadata.loc[srr_accession, "prefetch_folderpath"] = (
                    output_dir / srr_accession
                ).resolve()
            if (output_dir / f"{srr_accession}/{srr_accession}.sra").exists():
                self.base_logger.info(
                    f"SRA file: {(output_dir / srr_accession / (srr_accession+'.sra')).resolve()}"
                )
                self.sra_metadata.loc[srr_accession, "sra_filepath"] = (
                    output_dir / f"{srr_accession}/{srr_accession}.sra"
                ).resolve()

    def _extract_fasterq_dump_default_dir(self, srr_accession_list: list[str]) -> Path:
        if (
            len(
                prefetch_workdir := (
                    self.sra_metadata.loc[srr_accession_list, "prefetch_folderpath"]
                    .dropna()
                    .apply(lambda u: str(Path(u).parent))
                    .unique()
                )
            )
            == 0
        ):
            self.base_logger.error(
                "Couldn't find any working directory for requested SRA accessions."
                "\nHave these SRA accessions been prefetched?"
            )
            raise ValueError

        if len(prefetch_workdir) > 1:
            self.base_logger.warn(
                "SRA prefetch downloads are scattered across multiple folders.\n"
                "Keeping first one to estimate disk space size."
            )
        return Path(prefetch_workdir[0])

    def _fasterq_dump(
        self,
        srr_accession: str,
        n_threads: int = 4,
        tmp_dir: Optional[Path] = None,
        output_dir: Optional[Path] = None,
        auto_compress: bool = False,
    ) -> None:

        srr_dir = Path(self.sra_metadata.loc[srr_accession, "prefetch_folderpath"])
        tmp_dir = Path(tmp_dir) / "tmp/" if tmp_dir is not None else srr_dir
        output_dir = Path(output_dir) if output_dir is not None else srr_dir

        fasterq_dump_command = f"fasterq-dump \
            {srr_dir.resolve()}\
            --split-3 \
            --threads {n_threads} \
            --temp {tmp_dir.resolve()} \
            -O {output_dir.resolve()}"
        execute_shell_script(self.shell_logger, fasterq_dump_command)

        # Check for the existence of output files
        found_files = [
            file
            for file in output_dir.iterdir()
            if file.is_file() and re.match(rf"^{srr_accession}(_[12])?\.fastq$", file.name)
        ]

        if not found_files:
            self.base_logger.error(f"No output files found for {srr_accession}.")
            raise ValueError

        self.base_logger.info(f"Command fasterq-dump generated the following files: {found_files}")

        if (expected_layout := self.sra_metadata.loc[srr_accession, "library_layout"]) != (
            actual_layout := determine_layout(found_files).name
        ):
            self.base_logger.error(f"Mismatch: Expected {expected_layout}, but got {actual_layout}.")
            raise ValueError

        self.base_logger.info(f"Match: Both expected and actual layouts are {expected_layout}.")
        fastq_1_filepath_found = [
            file.resolve() for file in found_files if re.match(rf"^{srr_accession}(_1)?\.fastq$", file.name)
        ]
        fastq_2_filepath_found = [
            file.resolve() for file in found_files if re.match(rf"^{srr_accession}_2\.fastq$", file.name)
        ]
        if len(fastq_1_filepath_found) != 1:
            self.base_logger.error(f"Error when looking for compressed files paths: {found_files}")
            raise ValueError
        self.sra_metadata.loc[srr_accession, "fastq_1_filepath"] = fastq_1_filepath_found[0]
        if expected_layout == "PAIRED":
            if len(fastq_2_filepath_found) != 1:
                self.base_logger.error(f"Error when looking for compressed files paths: {found_files}")
                raise ValueError
            self.sra_metadata.loc[srr_accession, "fastq_2_filepath"] = fastq_2_filepath_found[0]

        if auto_compress:
            file_path_list = self._prepare_compress(srr_accession_list=[srr_accession])
            for file_path in file_path_list:
                execute_shell_script(self.shell_logger, f"gzip {file_path.resolve()}")

            if (self.sra_metadata.loc[srr_accession, "fastq_1_filepath"] is not None) and (
                Path(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"]) in file_path_list
            ):
                self.sra_metadata.loc[srr_accession, "fastq_1_filepath"] = Path(
                    str(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"]) + ".gz"
                )
            if (self.sra_metadata.loc[srr_accession, "fastq_2_filepath"] is not None) and (
                Path(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"]) in file_path_list
            ):
                self.sra_metadata.loc[srr_accession, "fastq_2_filepath"] = Path(
                    str(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"]) + ".gz"
                )

    def fasterq_dump(  # pylint: disable=R0913 # noqa: C901
        self,
        srr_accession_list: Optional[Union[str, list[str]]] = None,
        n_process: int = 4,
        n_threads: int = 6,
        output_dir: Optional[Path] = None,
        tmp_dir: Optional[Path] = None,
        skip_processed: bool = True,
        dry_run: bool = False,
        auto_compress: bool = False,
        errors: str = "raise",
    ) -> None:
        """
        Executes the fasterq-dump command on a list of SRR accession
        numbers to download FASTQ files,
        with options for parallel processing.

        Parameters:
            srr_accession_list (Optional[Union[str, List[str]]]): A single SRR accession
                number or a list of SRR accession numbers to be processed.
                If None, take the list of SRR accessions from the index
                of the self.sra_metadata dataframe.
            n_process (int): The number of parallel processes to use for downloading. Default: 4.
            n_threads (int): The number of threads per process for fasterq-dump to use. Default: 6.
            output_dir (Optional[Path]): The directory where the output FASTQ files will be saved.
                If None, use the directory where .sra files are stored.
            tmp_dir (Optional[Path]): The directory to be used for temporary files.
                If None, use the directory where .sra files are stored.
            skip_processed (bool): If True, skips downloading for accession numbers that
                have already been processed and are present in the output directory. Default: True.

        Returns:
            None
        """
        srr_accession_list = self._check_srr_accession_list(srr_accession_list)
        output_dir = Path(output_dir) if output_dir is not None else None
        tmp_dir = Path(tmp_dir) if tmp_dir is not None else None

        # Prepare for fastq_dump
        srr_accession_list = self._prepare_fastq_dump(
            srr_accession_list=srr_accession_list,
            output_dir=(
                output_dir
                if output_dir is not None
                else self._extract_fasterq_dump_default_dir(srr_accession_list=srr_accession_list)
            ),
            tmp_dir=(
                tmp_dir
                if tmp_dir is not None
                else self._extract_fasterq_dump_default_dir(srr_accession_list=srr_accession_list)
            ),
            n_process=n_process,
            skip_processed=skip_processed,
            errors=errors,
        )

        if dry_run:
            return

        # Run fasterq-dump
        with ThreadPoolExecutor(max_workers=n_process) as executor:
            # Submit tasks to the executor
            futures = [
                executor.submit(
                    self._fasterq_dump,
                    srr_accession=srr_accession,
                    output_dir=output_dir,
                    tmp_dir=tmp_dir,
                    n_threads=n_threads,
                    auto_compress=auto_compress,
                )
                for srr_accession in srr_accession_list
            ]
            # Wait for the futures to complete and handle results/errors
            for future in as_completed(futures):
                try:
                    future.result()  # Retrieve the result or re-raise exception
                except subprocess.CalledProcessError as e:
                    self.base_logger.error(
                        f"Command execution failed with return code {e.returncode}: {e.stderr}"
                    )
                except OSError as e:
                    self.base_logger.error(f"OS error: {e.strerror}")
                except (
                    Exception  # pylint: disable=W0718
                ) as e:  # A fallback for unexpected exceptions; use sparingly
                    self.base_logger.error(f"Unexpected error: {str(e)}")

    def compress(
        self,
        srr_accession_list: Optional[Union[str, list[str]]] = None,
        n_process: int = 4,
        dry_run: bool = False,
    ) -> None:
        "Compress all local files."

        srr_accession_list = self._check_srr_accession_list(srr_accession_list)

        file_path_list = self._prepare_compress(srr_accession_list=srr_accession_list)

        if dry_run:
            return

        # Execute prefetch
        with ThreadPoolExecutor(max_workers=n_process) as executor:
            # Map each SRA ID to the download_sra function, passing the output directory
            executor.map(
                partial(execute_shell_script, self.shell_logger),
                [f"gzip {file_path.resolve()}" for file_path in file_path_list],
            )

        for srr_accession in srr_accession_list:
            if (self.sra_metadata.loc[srr_accession, "fastq_1_filepath"] is not None) and (
                Path(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"]) in file_path_list
            ):
                self.sra_metadata.loc[srr_accession, "fastq_1_filepath"] = Path(
                    str(self.sra_metadata.loc[srr_accession, "fastq_1_filepath"]) + ".gz"
                )
            if (self.sra_metadata.loc[srr_accession, "fastq_2_filepath"] is not None) and (
                Path(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"]) in file_path_list
            ):
                self.sra_metadata.loc[srr_accession, "fastq_2_filepath"] = Path(
                    str(self.sra_metadata.loc[srr_accession, "fastq_2_filepath"]) + ".gz"
                )

    def _upload_single_file_to_s3(
        self,
        bucket_folderpath: str,
        file_path: Path,
    ) -> Optional[str]:
        """Upload a single file to an S3 bucket using pathlib."""

        s3_client = boto3.client("s3")
        try:
            s3_client.upload_file(
                str(file_path.resolve()),
                S3_BUCKET,
                s3_filepath := re.sub(r"/+", "/", f"{bucket_folderpath}/{file_path.name}"),
            )
            s3_path = f"s3://{S3_BUCKET}/{s3_filepath}"
            self.base_logger.info(f"Uploaded {file_path} to {s3_path}")
            return s3_path
        except boto3.exceptions.S3UploadFailedError as e:
            self.base_logger.error(f"Failed to upload {file_path}: {e}")
            return None

    def upload_to_s3(
        self,
        bucket_folderpath: str,
        srr_accession_list: Optional[Union[str, list[str]]] = None,
        skip_processed: bool = True,
        n_process: int = 4,
        dry_run: bool = False,
    ) -> None:
        """
        Upload multiple files to a S3 bucket in parallel,
        accepting various formats for file_paths.
        """
        srr_accession_list = self._check_srr_accession_list(srr_accession_list)

        # Prepare for file upload to s3.
        file_path_list = self._prepare_s3_upload(
            bucket_folderpath=bucket_folderpath,
            srr_accession_list=srr_accession_list,
            skip_processed=skip_processed,
        )

        if dry_run:
            return

        # Upload to s3
        with ThreadPoolExecutor(max_workers=n_process) as executor:
            future_to_file = {
                executor.submit(self._upload_single_file_to_s3, bucket_folderpath, file_path): file_path
                for file_path in file_path_list
                if file_path.is_file()
            }

            for future in as_completed(future_to_file):
                srr_accession, sra_df_column_in_s3 = extract_srr_info(
                    filepath=future_to_file[future].name,
                    s3_vs_local=True,
                    logger=self.base_logger,
                )
                try:
                    s3_path = future.result()
                    if s3_path:  # Only add to results if the upload was successful (s3_path is not empty)
                        self.sra_metadata.loc[srr_accession, sra_df_column_in_s3] = s3_path
                except Exception as e:  # pylint: disable=W0718
                    self.base_logger.error(f"Upload failed for {srr_accession}: {e}")

    def _download_single_file_from_s3(
        self,
        output_dir: Path,
        bucket_filepath: str,
    ) -> Optional[str]:
        """Download a single file from a S3 bucket using pathlib."""

        s3_client = boto3.client("s3")
        s3_filepath_within_bucket, file_name = check_file_in_s3(S3_BUCKET, bucket_filepath, self.base_logger)
        local_file_path = output_dir / file_name

        try:
            s3_client.download_file(S3_BUCKET, s3_filepath_within_bucket, str(local_file_path.resolve()))
            self.base_logger.info(f"Downloaded {bucket_filepath} to {local_file_path}")
            return str(local_file_path)
        except ClientError as e:
            error_code = e.response["Error"]["Code"]
            if error_code == "404":
                self.base_logger.error(f"File not found: {bucket_filepath}")
            else:
                self.base_logger.error(f"Failed to download {bucket_filepath}: {e}")
            return None

    def download_from_s3(
        self,
        bucket_folderpath: str,
        output_dir: Path = Path.cwd(),
        srr_accession_list: Optional[Union[str, list[str]]] = None,
        skip_processed: bool = True,
        n_process: int = 4,
        dry_run: bool = False,
    ) -> None:
        """
        Download multiple files from a S3 bucket in parallel,
        accepting various formats for file_paths.

        Use bucket_folderpath to indicate the s3 folder where fastq files are stored.
        This will first scrap all the paths and add them to the metadata df, then
        will proceed to download.
        """
        srr_accession_list = self._check_srr_accession_list(srr_accession_list)
        output_dir = Path(output_dir)

        # Prepare for file download from s3.
        s3_file_path_list = self._prepare_s3_download(
            output_dir=output_dir,
            bucket_folderpath=bucket_folderpath,
            srr_accession_list=srr_accession_list,
            skip_processed=skip_processed,
        )

        if dry_run:
            return

        # Download from s3
        with ProcessPoolExecutor(max_workers=n_process) as executor:
            future_to_file = {
                executor.submit(
                    self._download_single_file_from_s3, output_dir, str(bucket_filepath)
                ): bucket_filepath
                for bucket_filepath in s3_file_path_list
            }

            for future in as_completed(future_to_file):
                srr_accession, sra_df_column_in_local = extract_srr_info(
                    filepath=future_to_file[future],
                    s3_vs_local=False,
                    logger=self.base_logger,
                )
                try:
                    s3_path = future.result()
                    if s3_path:  # Only add to results if the download was successful (s3_path is not empty)
                        self.sra_metadata.loc[srr_accession, sra_df_column_in_local] = s3_path
                except Exception as e:  # pylint: disable=W0718
                    self.base_logger.error(f"Download failed for {srr_accession}: {e}")

    def available_sra_in_s3(
        self,
        bucket_folderpath: str,
    ) -> list[str]:
        """
        Scan the s3 bucket and folder to scrape all SRR files and return all the corresponding
        SRP accessions.
        """

        out = []
        for srr_accession in self._check_srr_accession_list(
            list_s3_fastq_files(bucket=S3_BUCKET, prefix=bucket_folderpath, logger=self.base_logger).index
        ):

            if not len(srp_accession := SRAweb().srr_to_srp(srr_accession)["study_accession"]) == 1:
                self.base_logger.error(
                    f"Query for SRR accession {srr_accession} returned multiple SRP accessions."
                )
                raise ValueError
            out.append(srp_accession.values[0])

        return list(set(out))

    def scrape_local_fastq(
        self,
        output_dir: Path,
        is_filtered: str = "no_filtering",
        matching_pattern: Optional[str] = None,
    ) -> None:
        """
        Scraping FASTQ files in local directory.
        """

        # Scrape files from target folder
        self.base_logger.info(f"Scraping FASTQ files from directory {output_dir}")
        self._analyze_scraped_files(
            list_local_fastq_files(
                output_dir,
                logger=self.base_logger,
                is_filtered=is_filtered,
                matching_pattern=matching_pattern,
            ),
            ["fastq_1_filepath", "fastq_2_filepath"],
        )

        # Check integrity metadata dataframe
        self._check_data()

    def generate_sample_sheet(
        self,
        output_file: str,
        srr_accession_list: Optional[Union[str, list[str]]] = None,
        library_layout: LibraryLayout = LibraryLayout.SINGLE,
        write_sample_name: bool = True,
    ) -> None:
        """
        Generate sample sheet for Splash execution.
        """
        srr_accession_list = self._check_srr_accession_list(srr_accession_list)
        self._check_data()

        files_for_sample_sheet = [
            Path(filepath)
            for filepath in self.sra_metadata.loc[srr_accession_list, "fastq_1_filepath"]
            if not pd.isna(filepath)
        ]
        if library_layout == LibraryLayout.PAIRED:
            files_for_sample_sheet = files_for_sample_sheet + [
                Path(filepath)
                for filepath in self.sra_metadata.loc[srr_accession_list, "fastq_2_filepath"]
                if not pd.isna(filepath)
            ]

        try:
            with Path(output_file).open("w", encoding="utf-8") as temp_file:
                for path in files_for_sample_sheet:
                    filename = path.stem
                    # For files ending with .fastq.gz, path.stem will still contain .fastq
                    if filename.endswith(".fastq"):
                        filename = filename.rsplit(".fastq", 1)[0]
                    if write_sample_name:
                        temp_file.write(f"{filename}\t{path}\n")
                    else:
                        temp_file.write(f"{path}\n")
            self.base_logger.info(f"Successfully processed paths and written to {output_file}")
        except Exception as e:  # pylint: disable=W0718
            self.base_logger.error(f"Failed to process paths: {e}")
            raise ValueError

    def generate_covariate_sheet(
        self,
        output_file: str,
        covariate_var_column: str,
        srr_accession_list: Optional[Union[str, list[str]]] = None,
    ) -> None:
        """
        Generate covariate sheet for Splash supervised regression.
        """
        srr_accession_list = self._check_srr_accession_list(srr_accession_list)
        self._check_data()

        self.sra_metadata.loc[srr_accession_list, covariate_var_column].str.replace(
            r"\s+", "_", regex=True
        ).to_csv(output_file, sep="\t", header=False)
