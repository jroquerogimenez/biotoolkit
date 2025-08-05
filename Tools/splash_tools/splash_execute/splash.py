"""
Main module for Splash staging via Python imports.
"""

import logging
import queue
import shutil
import stat
import subprocess
import textwrap
import threading
import uuid
from concurrent.futures import ThreadPoolExecutor, as_completed
from enum import Enum
from pathlib import Path
from typing import Callable, List, Optional, Tuple, Union

import attrs
import numpy as np
import pandas as pd
from attrs import define, field

from Tools.analysis_tools import (
    TOOLS_PATH,
    InputTypes,
    create_or_load_logger,
    ensure_list,
    execute_shell_script,
    validate_input,
)
from Tools.splash_tools.splash_execute.splash_aux import (
    ActionAtFunctionExit,
    StopAllBecauseCriticalError,
    run_cmd,
    stop_queue,
    str_to_path,
    validate_anchor_list,
    validate_artifact_list,
)


class SplashStages(Enum):
    """Enum with currently implemented Splash stages."""

    STAGE1 = "1"
    STAGE2 = "2"
    STAGE3 = "3"
    STAGE4 = "4"


def _prepare_anchor_list(anchor: Optional[Union[str, List[str], Path]]) -> list[str]:

    validate_input(anchor, input_type=InputTypes.ANCHORS)

    if isinstance(anchor, (str, Path)) and Path(anchor).is_file():
        with Path(anchor).open(mode="r", encoding="utf-8") as file:
            # List comprehension to read lines and strip newline characters
            anchor = [line.strip() for line in file]

    return ensure_list(anchor)


def _execute_multithread(
    stage: int,
    target: Callable[[str], None],
    stage_queue: queue.Queue[Optional[Tuple[str, str]]] | queue.Queue[Optional[int]],
    logs_dir: Path,
    n_parallel: int = 4,
) -> None:

    threads = []
    for tid in range(n_parallel):
        logging.info(f"Adding job to {tid}th thread.")
        t = threading.Thread(
            target=target,
            args=(str(logs_dir / f"stage_{stage}_thread-{str(tid).zfill(4)}.log"),),
        )
        t.start()
        threads.append(t)

    stage_queue.join()

    stop_queue(stage_queue, threads)


@define(kw_only=True)
class Splash:  # noqa: R0902,R0903
    """
    Main class for preparing execution

    sample_sheet
    random_hex
    output_dir
    sample_id_offset

    anchor_list
    artifact_list
    anchor_len
    target_len
    gap_len
    n_bins

    n_threads_stage_1_internal # S1
    poly_acgt_len # S1
    dont_filter_illumina_adapters # S1
    anchor_unique_targets_threshold # S2
    anchor_count_threshold # S2
    anchor_samples_threshold # S2
    anchor_sample_counts_threshold # S1
    n_most_freq_targets # S2
    n_most_freq_targets_for_stats # S2
    opt_num_inits # S2
    opt_num_iters # S2
    num_rand_cf # S2
    num_splits # S2
    opt_train_fraction # S2
    kmc_use_ram_only_mode # S1
    kmc_max_mem_gb # S1
    fdr_threshold # S3
    min_hamming_threshold # S1
    max_pval_opt_for_cjs # S2
    satc_chunksize # S4

    base_log_level
    shell_log_level

    """

    sample_sheet: Optional[str] = field(default=None)
    random_hex: Optional[str] = field(default=None)
    output_dir: Union[str, Path] = field(factory=Path.cwd)
    sample_id_offset: int = field(default=0, validator=attrs.validators.ge(0))
    frozen_run: bool = field(default=False)

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    anchor_list: Optional[Union[str, list[str], Path]] = field(default=None, validator=validate_anchor_list)
    artifact_list: Optional[Union[str, list[str], Path]] = field(
        default=None, validator=validate_artifact_list
    )
    anchor_len: int = field(default=27, validator=[attrs.validators.ge(1), attrs.validators.le(32)])
    target_len: int = field(default=27, validator=[attrs.validators.ge(1), attrs.validators.le(32)])
    gap_len: int = field(default=0, validator=attrs.validators.ge(0))
    n_bins: int = field(default=128, validator=attrs.validators.ge(1))

    n_threads_stage_1_internal: int = field(default=8, validator=attrs.validators.ge(0))
    delete_intermediate_stage_1_internal: bool = field(default=True)
    poly_acgt_len: int = field(default=8, validator=attrs.validators.ge(0))
    dont_filter_illumina_adapters: bool = field(default=False)
    anchor_unique_targets_threshold: int = field(default=1)
    anchor_count_threshold: int = field(default=50)
    anchor_samples_threshold: int = field(default=1)
    anchor_sample_counts_threshold: int = field(default=5)
    n_most_freq_targets: int = field(default=12)
    n_most_freq_targets_for_stats: int = field(default=0)
    opt_num_inits: int = field(default=10)
    opt_num_iters: int = field(default=50)
    num_rand_cf: int = field(default=50)
    num_splits: int = field(default=1)
    opt_train_fraction: float = field(
        default=0.25, validator=[attrs.validators.ge(0), attrs.validators.le(1)]
    )
    kmc_use_ram_only_mode: bool = field(default=False)
    kmc_max_mem_gb: int = field(default=2, validator=attrs.validators.ge(2))
    fdr_threshold: float = field(default=0.05, validator=[attrs.validators.ge(0), attrs.validators.le(1)])
    min_hamming_threshold: int = field(default=0, validator=attrs.validators.ge(0))
    max_pval_opt_for_cjs: float = field(default=0.10)
    satc_chunksize: int = field(default=10000)

    _random_hex: str = field(init=False)
    outname_prefix: str = field(init=False)
    tmp_dir: Path = field(init=False, converter=str_to_path)
    logs_dir: Path = field(init=False, converter=str_to_path)
    sample_sheet_filepath: Path = field(init=False, converter=str_to_path)
    sample_name_to_id_filepath: Path = field(init=False, converter=str_to_path)
    anchor_filepath: Path = field(init=False, converter=str_to_path)
    artifact_filepath: Path = field(init=False, converter=str_to_path)
    cj_folderpath: Path = field(init=False, converter=str_to_path)
    satc_folderpath: Path = field(init=False, converter=str_to_path)
    scores_filepath: Path = field(init=False, converter=str_to_path)
    all_scores_filepath: Path = field(init=False, converter=str_to_path)
    contingency_folderpath: Path = field(init=False, converter=str_to_path)

    stage_1_queue: queue.Queue[Optional[Tuple[str, str]]] = field(init=False, factory=queue.Queue)
    stage_2_queue: queue.Queue[Optional[int]] = field(init=False, factory=queue.Queue)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    inputs: List[Tuple[str, str]] = field(init=False)

    def __attrs_post_init__(self) -> None:

        # Define filepaths and folderpaths.
        self._random_hex = uuid.uuid4().hex[:16] if self.random_hex is None else self.random_hex
        self.outname_prefix = f"{self._random_hex}_run/{self._random_hex}_run"

        # Stage 0
        self.tmp_dir = self.output_dir / Path(f"{self.outname_prefix}_tmp")
        self.logs_dir = self.output_dir / Path(f"{self.outname_prefix}_log")
        self.sample_sheet_filepath = self.output_dir / Path(f"{self.outname_prefix}_sample_sheet.txt")
        self.sample_name_to_id_filepath = self.output_dir / Path(
            f"{self.outname_prefix}_sample_name_to_id.mapping.txt"
        )
        self.anchor_filepath = self.output_dir / Path(f"{self.outname_prefix}_anchor_list.txt")
        self.artifact_filepath = self.output_dir / Path(f"{self.outname_prefix}_artifact_list.txt")

        # Output Stage 2
        self.cj_folderpath = self.output_dir / Path(f"{self.outname_prefix}_Cjs")
        self.satc_folderpath = self.output_dir / Path(f"{self.outname_prefix}_satc")

        # Output Stage 3
        self.scores_filepath = self.output_dir / Path(f"{self.outname_prefix}.after_correction.scores.pkl")
        self.all_scores_filepath = self.output_dir / Path(
            f"{self.outname_prefix}.after_correction.all_anchors.tsv"
        )

        # Output Stage 4
        self.contingency_folderpath = self.output_dir / Path(f"{self.outname_prefix}_contingency")

        # Logging
        self.base_logger = create_or_load_logger(name="BaseLogger", log_level=self.base_log_level)
        self.shell_logger = create_or_load_logger(name="ShellLogger", log_level=self.shell_log_level)

        # Instantiate
        if self.random_hex is None:
            self._input_files_staging()
        elif not self.frozen_run:
            self.base_logger.info(
                "Class instantiated from previous run.\n"
                "Checking whether required files are present for re-start processing.\n"
                "Set frozen_run=True if don't want to execute any Splash step."
            )
            self._check_files_staging()
        else:
            self.base_logger.warning(
                "Class instantiated for analysis only (frozen_run=True), can not execute Splash."
            )

        self.base_logger.info(
            "\n"
            + textwrap.dedent(
                f"""
                Staging class initialized {"with" if self.random_hex is not None
                                                   else "without"} previous execution.
                - Random hex code: {self._random_hex}
                - Tmp directory: {self.tmp_dir.resolve()}
                - Logs directory: {self.logs_dir.resolve()}
                - Sample sheet: {self.sample_sheet_filepath.resolve()}
                - Sample name to ID mapping: {self.sample_name_to_id_filepath.resolve()}
                {"- Anchors filepath: "+
                 str(self.anchor_filepath.resolve()) if self.anchor_list is not None else ""}
                {"- Artifacts filepath: "+
                 str(self.artifact_filepath.resolve()) if self.artifact_list is not None else ""}
                """
            ).strip()
        )

    def _input_files_staging(self) -> None:

        # Create folders tmp_dir and logs_dir.
        self.tmp_dir.mkdir(parents=True, exist_ok=False)
        self.logs_dir.mkdir(parents=True, exist_ok=False)

        # Stage sample_sheet_filepath
        if (self.sample_sheet is None) or (not Path(self.sample_sheet).exists()):
            self.base_logger.error(
                "Provided sample sheet path is invalid (and required as hex code is None)."
            )
            raise ValueError

        shutil.copy(Path(self.sample_sheet), self.sample_sheet_filepath)
        self.sample_sheet_filepath.chmod(self.sample_sheet_filepath.stat().st_mode & ~stat.S_IWUSR)

        self.inputs = self._transform_sample_sheet()

        # Stage sample_name_to_id_filepath
        with open(self.sample_name_to_id_filepath, "w", encoding="utf-8") as sample_name_to_id_file:
            for id_task, input_task in enumerate(self.inputs):
                sample_name_to_id_file.write(f"{input_task[0]} {self.sample_id_offset + id_task}\n")
        self.sample_name_to_id_filepath.chmod(self.sample_name_to_id_filepath.stat().st_mode & ~stat.S_IWUSR)

        # Stage anchor_filepath
        if self.anchor_list is not None:
            if isinstance(self.anchor_list, (str, Path)) and Path(self.anchor_list).is_file():
                shutil.copy(Path(self.anchor_list), self.anchor_filepath)
            else:
                with open(self.anchor_filepath, "w", encoding="utf-8") as file:
                    for string in ensure_list(self.anchor_list):
                        if len(string) != self.anchor_len:
                            self.base_logger.error(
                                "Anchor length mismatch.\n"
                                f"Provided anchor {string} has length {len(string)}.\n"
                                f"Expected length from anchor_len parameter is: {self.anchor_len}"
                            )
                            raise ValueError
                        file.write(f"{string}\n")
            self.anchor_filepath.chmod(self.anchor_filepath.stat().st_mode & ~stat.S_IWUSR)

        # Stage artifact_filepath
        if self.artifact_list is not None:
            if isinstance(self.artifact_list, (str, Path)) and Path(self.artifact_list).is_file():
                shutil.copy(Path(self.artifact_list), self.artifact_filepath)
            else:
                with open(self.artifact_filepath, "w", encoding="utf-8") as file:
                    for string in ensure_list(self.artifact_list):
                        file.write(f"{string}\n")
            self.artifact_filepath.chmod(self.artifact_filepath.stat().st_mode & ~stat.S_IWUSR)

    def _transform_sample_sheet(self) -> List[Tuple[str, str]]:
        """Aux fct to transform sample sheet into self.input."""
        out = []
        with open(self.sample_sheet_filepath, "r", encoding="utf-8") as file:
            for line in file:
                if len(line.split()) != 2:
                    self.base_logger.error(
                        f"Sample sheet is not properly formatted: line {line}."
                        "Each line should contain a sample/file name and its filepath."
                    )
                    raise ValueError
                a, b = line.split()
                if not Path(b).is_file():
                    self.base_logger.error(f"Sample sheet contains filepaths pointing to missing files: {b}.")
                    raise ValueError
                out.append((a, b))
        return out

    def _check_existence(self, path: Path, raise_error: bool = True) -> None:
        if not path.exists():
            if raise_error:
                self.base_logger.error(f"Missing file/folder {path.resolve()}.")
                raise ValueError

            self.base_logger.info(f"Missing file/folder {path.resolve()}.")

    def _check_files_staging(self) -> None:

        # Checking files/folders created at _input_files_staging.
        self._check_existence(self.tmp_dir, raise_error=False)
        self._check_existence(self.logs_dir, raise_error=False)
        self._check_existence(self.sample_sheet_filepath)
        self._check_existence(self.sample_name_to_id_filepath)

        if self.anchor_list is not None:
            self._check_existence(self.anchor_filepath)

        if self.artifact_list is not None:
            self._check_existence(self.artifact_filepath)

        self.inputs = self._transform_sample_sheet()

        sample_name_to_id_df = pd.read_csv(
            self.sample_name_to_id_filepath,
            header=None,
            sep=" ",
            names=["sample_name", "id"],
        ).set_index("sample_name")

        # Stage sample_name_to_id_filepath
        for id_task, input_task in enumerate(self.inputs):
            if (expected_val := sample_name_to_id_df.loc[f"{input_task[0]}", "id"]) != (
                observed_val := self.sample_id_offset + id_task
            ):
                self.base_logger.error(
                    f"Mismatch in pre-existing sample sheets for sample {input_task[0]}.\n"
                    f"Previous id stored in file: {expected_val}\n"
                    f"Current id derived at instatiation: {observed_val}\n"
                    "Check that sample_id_offset parameter matches the original one."
                )
                raise ValueError

        # Checking files/folders created at stage 1.
        self._check_existence((self.tmp_dir / "stage_1_tmp"), raise_error=False)

        # Checking files/folders created at stage 2.
        self._check_existence((self.tmp_dir / "stage_2_tmp"), raise_error=False)
        self._check_existence(self.cj_folderpath, raise_error=False)
        self._check_existence(self.satc_folderpath, raise_error=False)

        # Checking files/folders created at stage 3.
        self._check_existence((self.tmp_dir / "stage_3_tmp"), raise_error=False)
        self._check_existence(
            (self.tmp_dir / "stage_3_tmp/stage_3_files_for_correction.list.txt"),
            raise_error=False,
        )
        self._check_existence(self.all_scores_filepath, raise_error=False)
        self._check_existence(self.scores_filepath, raise_error=False)
        self._check_existence(self.scores_filepath.with_suffix(".tsv"), raise_error=False)

        # Checking files/folders created at stage 4.
        self._check_existence((self.tmp_dir / "stage_4_tmp"), raise_error=False)
        self._check_existence(self.contingency_folderpath, raise_error=False)

    def _stage_1_staging(self, overwrite: bool = False) -> None:
        """
        Set up filepaths and directories for stage 1.
        If overwrite=True, delete previous outputs from stage 1.
        """

        stage_1_tmp_dir = self.tmp_dir / "stage_1_tmp/"

        if overwrite:
            shutil.rmtree(stage_1_tmp_dir, ignore_errors=True)
        else:
            if stage_1_tmp_dir.exists():
                self.base_logger.error(
                    "Already existing tmp data from stage 1 run. Set overwrite=True to overwrite.\n"
                    f"Folder already present: {stage_1_tmp_dir.resolve()}"
                )
                raise ValueError

        stage_1_tmp_dir.mkdir(parents=True, exist_ok=True)

        for input_task in self.inputs:
            (stage_1_tmp_dir / f"stage_1_tmp_{input_task[0]}").mkdir(parents=True, exist_ok=True)

    def _stage_2_staging(self, overwrite: bool = False) -> None:
        """
        Set up filepaths and directories for stage 2.
        If overwrite=True, delete previous outputs from stage 2.
        """

        stage_2_tmp_dir = self.tmp_dir / "stage_2_tmp/"

        if overwrite:
            shutil.rmtree(self.cj_folderpath, ignore_errors=True)
            shutil.rmtree(self.satc_folderpath, ignore_errors=True)
            shutil.rmtree(stage_2_tmp_dir, ignore_errors=True)
        else:
            if self.cj_folderpath.exists() or self.satc_folderpath.exists() or stage_2_tmp_dir.exists():
                self.base_logger.error(
                    "Already existing tmp data from stage 2 run. Set overwrite=True to overwrite.\n"
                    f"Folder/file already present: \n"
                    f"{self.cj_folderpath if self.cj_folderpath.exists() else ''}"
                    f"{self.satc_folderpath if self.satc_folderpath.exists() else ''}"
                    f"{stage_2_tmp_dir if stage_2_tmp_dir.exists() else ''}"
                )
                raise ValueError

        self.cj_folderpath.mkdir(parents=True, exist_ok=True)
        self.satc_folderpath.mkdir(parents=True, exist_ok=True)
        stage_2_tmp_dir.mkdir(parents=True, exist_ok=True)

        for bin_id in range(self.n_bins):
            with open(stage_2_tmp_dir / f"files.bin{bin_id}.lst", "w", encoding="utf-8") as files_list:
                for input_task in self.inputs:
                    stage_1_tmp_file = (
                        self.tmp_dir / f"stage_1_tmp/stage_1_tmp_{input_task[0]}/{input_task[0]}.{bin_id}.bin"
                    )
                    if not stage_1_tmp_file.exists():
                        self.base_logger.warning(
                            f"Missing stage 1 file for sample {input_task[0]} and bin {bin_id}."
                        )
                    files_list.write(f"{stage_1_tmp_file.resolve()}\n")

    def _stage_3_staging(self, overwrite: bool = False) -> None:
        """
        Set up filepaths and directories for stage 3.
        If overwrite=True, delete previous outputs from stage 3.
        """

        stage_3_tmp_dir = self.tmp_dir / "stage_3_tmp/"

        if overwrite:
            stage_3_tmp_dir.unlink(missing_ok=True)
            self.all_scores_filepath.unlink(missing_ok=True)
            self.scores_filepath.unlink(missing_ok=True)
        else:
            if stage_3_tmp_dir.exists() or self.all_scores_filepath.exists() or self.scores_filepath.exists():
                self.base_logger.error(
                    "Already existing tmp data from stage 3 run. Set overwrite=True to overwrite.\n"
                    f"Folder/file already present: \n"
                    f"{stage_3_tmp_dir if stage_3_tmp_dir.exists() else ''}"
                    f"{self.all_scores_filepath if self.all_scores_filepath.exists() else ''}"
                    f"{self.scores_filepath if self.scores_filepath.exists() else ''}"
                )
                raise ValueError

        stage_3_tmp_dir.mkdir(parents=True, exist_ok=True)

        stage_2_tmp_dir = self.tmp_dir / "stage_2_tmp/"

        with open(
            (stage_3_tmp_dir / "stage_3_files_for_correction.list.txt"),
            "w",
            encoding="utf-8",
        ) as files_for_correction:
            for bin_id in range(self.n_bins):
                stage_2_tmp_file = stage_2_tmp_dir / f"bin{bin_id}.stats.tsv"
                if not stage_2_tmp_file.exists():
                    self.base_logger.warning(f"Missing stage 2 file for bin {bin_id}.")
                files_for_correction.write(f"{stage_2_tmp_file.resolve()}\n")

    def _stage_4_staging(self, overwrite: bool = False) -> None:
        """
        Set up filepaths and directories for stage 4.
        """

        stage_4_tmp_dir = self.tmp_dir / "stage_4_tmp/"

        if overwrite:
            self.base_logger.warning("With overwrite=True all contingency tables are deleted.")
            shutil.rmtree(self.contingency_folderpath, ignore_errors=True)
            shutil.rmtree(stage_4_tmp_dir, ignore_errors=True)
        else:
            if self.contingency_folderpath.exists() or stage_4_tmp_dir.exists():
                self.base_logger.warning(
                    "Already existing tmp data from stage 4 run. Set overwrite=True to clear.\n"
                    f"Folder/file already present: \n"
                    f"{self.contingency_folderpath if self.contingency_folderpath.exists() else ''}"
                    f"{stage_4_tmp_dir if stage_4_tmp_dir.exists() else ''}"
                )

        self.contingency_folderpath.mkdir(parents=True, exist_ok=True)
        stage_4_tmp_dir.mkdir(parents=True, exist_ok=True)

        if not self.satc_folderpath.exists():
            self.base_logger.error(f"The specified folder '{self.satc_folderpath}' does not exist.")
            raise ValueError

        if (observed := {path.name for path in self.satc_folderpath.glob("bin*.satc")}) != (
            expected := {f"bin{num}.satc" for num in range(self.n_bins)}
        ):
            self.base_logger.error(
                "The satc_folder does not contain required bin files with consecutive numbers.\n"
                f"Got: {observed}\n"
                f"Expected: {expected}"
            )
            raise ValueError

    def _stage_1_create_commands(self, input_task: Tuple[str, str]) -> list[str]:
        """
        Create command string to execute stage 1.
        """

        sample_name = input_task[0]

        try:
            id_task = (
                pd.read_csv(
                    self.sample_name_to_id_filepath,
                    header=None,
                    sep=" ",
                    names=["sample_name", "id"],
                )
                .set_index("sample_name")
                .loc[sample_name, "id"]
            )
        except Exception as e:
            self.base_logger.error(f"Error when reading mapping sample name to id: {e}")
            raise ValueError from e

        stage_1_tmp_dir = self.tmp_dir / f"stage_1_tmp/stage_1_tmp_{sample_name}/"

        artifacts_command_str = (
            f"--artifacts {self.artifact_filepath.resolve()}" if self.artifact_list is not None else ""
        )

        command_1 = f"kmc \
            -t{self.n_threads_stage_1_internal} \
            -b -ci1 -cs65535 \
            -k{self.anchor_len + self.gap_len + self.target_len} \
            {'-r' if self.kmc_use_ram_only_mode else ''} \
            -m{self.kmc_max_mem_gb} \
            {input_task[1]} \
            {stage_1_tmp_dir.resolve()}/{sample_name} \
            {stage_1_tmp_dir.resolve()}"

        command_2 = f"kmc_tools \
            -t{self.n_threads_stage_1_internal} \
            transform {stage_1_tmp_dir.resolve()}/{sample_name} \
            sort {stage_1_tmp_dir.resolve()}/{sample_name}.sorted"

        command_3 = f"satc \
            --anchor_len {self.anchor_len} \
            --target_len {self.target_len} \
            --n_bins {self.n_bins} \
            --anchor_sample_counts_threshold {self.anchor_sample_counts_threshold} \
            --min_hamming_threshold {self.min_hamming_threshold} \
            --poly_ACGT_len {self.poly_acgt_len} \
            {artifacts_command_str} \
            {'--dont_filter_illumina_adapters' if self.dont_filter_illumina_adapters else ''} \
            {stage_1_tmp_dir.resolve()}/{sample_name} \
            {stage_1_tmp_dir.resolve()}/{sample_name}.sorted \
            {id_task}"

        command_4 = f"touch {stage_1_tmp_dir.resolve()}/{sample_name}.stage_1_complete"

        if self.delete_intermediate_stage_1_internal:
            command_4 = f"{command_4}; \
                truncate -s 0 {stage_1_tmp_dir.resolve()}/{sample_name}.kmc_pre; \
                truncate -s 0 {stage_1_tmp_dir.resolve()}/{sample_name}.kmc_suf; \
                truncate -s 0 {stage_1_tmp_dir.resolve()}/{sample_name}.sorted.kmc_pre; \
                truncate -s 0 {stage_1_tmp_dir.resolve()}/{sample_name}.sorted.kmc_suf"

        return [command_1, command_2, command_3, command_4]

    def _stage_2_create_commands(
        self,
        bin_id_task: int,
    ) -> list[str]:
        """
        Create command string to execute stage 2.
        """

        stage_2_tmp_dir = self.tmp_dir / "stage_2_tmp/"

        _dump_satc_filename = self.satc_folderpath / f"bin{bin_id_task}.satc"

        _cj_out_filepath = self.cj_folderpath / f"bin{bin_id_task}.cjs"

        _anchor_list_param = (
            f"--anchor_list {self.anchor_filepath.resolve()}" if self.anchor_list is not None else ""
        )

        command_1 = f"satc_merge \
        --with_effect_size_cts \
        --with_pval_asymp_opt \
        --cjs_out {_cj_out_filepath.resolve()} \
        --max_pval_opt_for_Cjs {self.max_pval_opt_for_cjs} \
        --anchor_count_threshold {self.anchor_count_threshold} \
        --anchor_samples_threshold {self.anchor_samples_threshold} \
        --anchor_unique_targets_threshold {self.anchor_unique_targets_threshold} \
        --n_most_freq_targets {self.n_most_freq_targets} \
        --n_most_freq_targets_for_stats {self.n_most_freq_targets_for_stats} \
        --opt_num_inits {self.opt_num_inits} \
        --opt_num_iters {self.opt_num_iters} \
        --num_rand_cf {self.num_rand_cf} \
        --num_splits {self.num_splits} \
        --opt_train_fraction {self.opt_train_fraction} \
        --dump_sample_anchor_target_count_binary {_dump_satc_filename.resolve()} \
        --sample_names {self.sample_name_to_id_filepath.resolve()} \
        --format satc \
        {_anchor_list_param} \
        {stage_2_tmp_dir.resolve()}/bin{bin_id_task}.stats.tsv \
        {stage_2_tmp_dir.resolve()}/files.bin{bin_id_task}.lst"

        return [command_1]

    def _stage_3_create_commands(self) -> list[str]:
        """
        Create command string to execute stage 3.
        """

        stage_3_tmp_dir = self.tmp_dir / "stage_3_tmp/"

        command_1 = f"sig_anch \
        --samplesheet {self.sample_sheet_filepath.resolve()} \
        --infile_bins {stage_3_tmp_dir.resolve()}/stage_3_files_for_correction.list.txt \
        --outfile_scores {self.scores_filepath.with_suffix('.tsv').resolve()} \
        --outfile_all_anchors_pvals {self.all_scores_filepath.resolve()} \
        --fdr_threshold {self.fdr_threshold} \
        --col_name pval_opt"

        return [command_1]

    def _stage_4_create_commands(self, temp_random_hex: str) -> list[str]:
        """
        Create command string to execute stage 4.
        """

        tmp_input_satc = self.tmp_dir / f"stage_4_tmp/temp_anchor_{temp_random_hex}.txt"
        tmp_intermediate_satc = self.tmp_dir / f"stage_4_tmp/temp_satc_dump_{temp_random_hex}.txt"

        command_1 = f"{TOOLS_PATH}/splash_tools/splash_execute/satc_dump_folder.sh \
            --satc_folder {self.satc_folderpath.resolve()} \
            --anchor_file {tmp_input_satc.resolve()} \
            --sample_name_to_id {self.sample_name_to_id_filepath.resolve()} \
            --output_filename {tmp_intermediate_satc.resolve()}"

        # Python script with chunksize argument
        command_2 = f"python {TOOLS_PATH}/splash_tools/splash_execute/contingency_satc.py \
            {tmp_intermediate_satc.resolve()} \
            --output_directory {self.contingency_folderpath.resolve()} \
            --chunksize {self.satc_chunksize}"

        return [command_1, command_2]

    def _stage_1_worker(self, log_filepath: str) -> None:
        """
        Define the worker function for stage 1.
        """
        with open(
            log_filepath,
            "w",
            encoding="utf-8",
        ) as stdoutfile:
            while (item := self.stage_1_queue.get()) is not None:
                ActionAtFunctionExit(
                    self.stage_1_queue.task_done
                )  # will be called even if stage_1_task will raise exception

                try:
                    [command_1, command_2, command_3, command_4] = self._stage_1_create_commands(item)
                    run_cmd(command_1, stdoutfile, stdoutfile)
                    run_cmd(command_2, stdoutfile, stdoutfile)
                    run_cmd(command_3, stdoutfile, stdoutfile)
                    run_cmd(command_4, stdoutfile, stdoutfile)
                except StopAllBecauseCriticalError:  # just consume next task
                    pass

    def _stage_2_worker(self, log_filepath: str) -> None:
        """
        Define worker function for stage 2.
        """
        with open(
            log_filepath,
            "w",
            encoding="utf-8",
        ) as stdoutfile:
            while (item := self.stage_2_queue.get()) is not None:
                ActionAtFunctionExit(
                    self.stage_2_queue.task_done
                )  # will be called even if stage_2_task will raise exception

                try:
                    [command_1] = self._stage_2_create_commands(item)
                    run_cmd(command_1, stdoutfile, stdoutfile)
                except StopAllBecauseCriticalError:  # just consume next task
                    pass

    def _stage_4_worker(self, anchor_list_to_process: list[str]) -> None:

        temp_random_hex = uuid.uuid4().hex[:8]

        self.base_logger.info(f"Processing {len(anchor_list_to_process)} anchors at temp {temp_random_hex}.")

        # Write anchor to temporary file
        with open(
            (self.tmp_dir / f"stage_4_tmp/temp_anchor_{temp_random_hex}.txt"),
            "w",
            encoding="utf-8",
        ) as file:
            for anc in anchor_list_to_process:
                file.write(anc + "\n")

        [command_1, command_2] = self._stage_4_create_commands(temp_random_hex=temp_random_hex)
        self.base_logger.info(f"Executing command:\n{command_1}")
        execute_shell_script(self.shell_logger, command_1)

        self.base_logger.info(f"Executing command:\n{command_2}")
        execute_shell_script(self.shell_logger, command_2)

    def execute(  # noqa: C901
        self,
        stage: SplashStages,
        overwrite: bool = False,
        n_parallel: int = 4,
        anchor_to_contingency: Optional[Union[str, List[str], Path]] = None,
    ) -> None:
        """Stage execution function."""

        if self.frozen_run:
            self.base_logger.error(
                "This instance has been created with frozen_run=True. Can not execute Splash."
            )
            raise ValueError

        try:
            stage in SplashStages
        except TypeError as e:
            self.base_logger.error(
                "Input value stage must be of the type SplashStages.STAGEx where x is 1/2/3/4.\n"
                f"Input value was: {stage}"
            )
            raise ValueError from e

        self.base_logger.info(f"Starting stage {stage}.")

        if stage == SplashStages.STAGE1:
            self._stage_1_staging(overwrite=overwrite)
            for sample_to_queue in self.inputs:
                self.stage_1_queue.put(sample_to_queue)
            _execute_multithread(
                1,
                self._stage_1_worker,
                self.stage_1_queue,
                n_parallel=n_parallel,
                logs_dir=self.logs_dir,
            )

        if stage == SplashStages.STAGE2:
            self._stage_2_staging(overwrite=overwrite)
            for bin_id in range(self.n_bins):
                self.stage_2_queue.put(bin_id)
            _execute_multithread(
                2,
                self._stage_2_worker,
                self.stage_2_queue,
                n_parallel=n_parallel,
                logs_dir=self.logs_dir,
            )

        if stage == SplashStages.STAGE3:
            self._stage_3_staging(overwrite=overwrite)

            with open(f"{self.logs_dir.resolve()}/correction.log", "w", encoding="utf-8") as stdoutfile:
                try:
                    [command] = self._stage_3_create_commands()
                    run_cmd(
                        command,
                        stdoutfile,
                        stdoutfile,
                    )
                except StopAllBecauseCriticalError:  # just consume next task
                    pass

            # Store output as pickle file.
            pd.read_csv(
                self.scores_filepath.with_suffix(".tsv"),
                sep="\t",
            ).set_index(
                "anchor"
            ).to_pickle(self.scores_filepath)

        if stage == SplashStages.STAGE4:

            anchor_list_requested = _prepare_anchor_list(anchor_to_contingency)

            anchor_list_to_process = (
                [
                    anc
                    for anc in anchor_list_requested
                    if not (self.contingency_folderpath / f"contingency_{anc}.pkl").exists()
                ]
                if not overwrite
                else anchor_list_requested
            )

            if len(anchor_list_to_process) == 0:
                self.base_logger.info(
                    textwrap.dedent(
                        """
                        There are no anchors to process.
                        Inital list was empty or all anchors already have tables.
                        """
                    ).strip()
                )
                return

            self._stage_4_staging(overwrite=overwrite)

            anchor_list_to_process_chunk_list = [
                item for item in np.array_split(anchor_list_to_process, n_parallel) if len(item) > 0
            ]

            self.base_logger.info(
                f"There are {len(anchor_list_to_process)} anchors to process.\n"
                f"Splitting them into {n_parallel} chunks.\n"
                f"Chunk sizes: {[len(chunk) for chunk in anchor_list_to_process_chunk_list]}"
            )

            with ThreadPoolExecutor(max_workers=n_parallel) as executor:
                # Submit tasks to the executor
                futures = [
                    executor.submit(
                        self._stage_4_worker,
                        anchor_list_to_process=list(partial_anchor_list_to_process),
                    )
                    for partial_anchor_list_to_process in anchor_list_to_process_chunk_list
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

        self.base_logger.info(f"Stage {stage} done.")

    def execute_end_to_end(
        self,
        overwrite: bool = False,
        n_parallel_stage_1: int = 4,
        n_parallel_stage_2: int = 4,
    ) -> None:
        """
        Wrapper function to execute Splash end-to-end whenever a set of anchors
        is already provided.
        """

        self.execute(SplashStages.STAGE1, overwrite=overwrite, n_parallel=n_parallel_stage_1)
        self.execute(SplashStages.STAGE2, overwrite=overwrite, n_parallel=n_parallel_stage_2)
        self.execute(SplashStages.STAGE3, overwrite=overwrite)
        self.execute(
            SplashStages.STAGE4,
            overwrite=overwrite,
            anchor_to_contingency=self.anchor_filepath,
        )
