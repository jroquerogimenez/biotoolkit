"""
Python toolkit for analyzing SPLASH outputs.

"""

import logging
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Union

import pandas as pd
from attrs import define, field

from Tools.analysis_tools import (
    InputTypes,
    create_or_load_logger,
    ensure_list,
    validate_input,
)
from Tools.splash_tools.splash_execute.splash_aux import str_to_path


@define(kw_only=True)
class ContingencyTableAnalysis:
    """
    A class for analyzing contingency tables with associated sample and anchor metadata.

    Attributes:
        folder_path (str): Path to the folder containing the pickle files.
        sample_metadata (pd.DataFrame): Pandas DataFrame containing the sample metadata.
        anchor_metadata (pd.DataFrame): Pandas DataFrame containing the anchor metadata.
    """

    contingency_folderpath: Path = field(converter=str_to_path)
    sample_metadata_path: Path = field(converter=str_to_path)

    sample_metadata: pd.DataFrame = field(init=False)

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.sample_metadata = pd.read_csv(
            self.sample_metadata_path,
            sep="\t",
            header=None,
            names=["sample_name", "sample_type"],
        )

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.base_log_level
        )
        self.shell_logger = create_or_load_logger(
            name="ShellLogger", log_level=self.shell_log_level
        )

    def contingency_table(
        self,
        anchor: str,
    ) -> pd.DataFrame:
        """
        Process a single anchor sequence to find matching targets.

        Args:
            anchor (str): The anchor nucleotide sequence.

        Returns:
            contingency_table (pd.DataFrame): Contingency table for the input anchor.
        """

        try:
            return pd.read_pickle(
                self.contingency_folderpath / f"contingency_{anchor}.pkl"
            )
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f"Anchor {anchor} does not have a contingency table available."
            ) from exc

    def _quantile_table_from_contingency(
        self, contingency_table: pd.DataFrame, quantile_list: list[float]
    ) -> pd.DataFrame:
        """
        Method that creates a quantile table stratified by cell_type.
        """

        def aux_fct(u: pd.DataFrame) -> pd.DataFrame:
            out = pd.concat(
                [
                    u.quantile(quant, axis=0).to_frame(f"quant_{quant:.2f}")
                    for quant in quantile_list
                ],
                axis=1,
            )
            return out

        try:
            return (
                contingency_table.join(
                    self.sample_metadata.set_index("sample_name"), how="outer"
                )
                .fillna(0)
                .groupby("sample_type")
                .apply(lambda u: aux_fct(u.drop(columns="sample_type")))
            )
        except KeyError as e:
            self.base_logger.error(f"Failed to build quantile table. Error {e}")
            raise ValueError from e

    def differential_quantile_table(
        self,
        anchor: str,
        quantile_list: list[float],
    ) -> Optional[pd.DataFrame]:
        """
        Compact tool to summarize a relevant contingency table.
        """

        if not isinstance(quantile_list, list) or len(quantile_list) != 2:
            self.base_logger.error(
                f"Invalid quantile_list parameter {quantile_list}. "
                "Must be a list of two floats."
            )

        try:
            quantile_table = self._quantile_table_from_contingency(
                contingency_table=(
                    contingency_table := pd.read_pickle(
                        self.contingency_folderpath / f"contingency_{anchor}.pkl"
                    )
                ),
                quantile_list=quantile_list,
            )
        except ValueError:
            return None

        out = (
            quantile_table.loc[
                (
                    slice(None),
                    contingency_table.columns[
                        (
                            quantile_table.loc["ESC", f"quant_{quantile_list[1]:.2f}"]
                            < quantile_table.loc["TSC", f"quant_{quantile_list[0]:.2f}"]
                            / 1e4
                        )
                        & (
                            quantile_table.loc["TSC", f"quant_{quantile_list[1]:.2f}"]
                            > 100
                        )
                    ],
                ),
                :,
            ]
            .swaplevel(0, 1)
            .sort_index()
        )
        out.index.names = [anchor, "sample_type"]

        self.base_logger.info(f"Completed quantile table for anchor {anchor}.")

        return out

    def all_anchors_differential_quantile_table(
        self,
        anchor_input: Union[str, List[str], Path],
        quantile_list: list[float],
        n_process: int = 8,
    ) -> Dict[str, Optional[List[str]]]:
        """
        Analyzes contingency tables for given anchor sequences.

        Args:
            anchors (Union[str, List[str]]): A single anchor sequence or a list of anchor sequences.
            max_workers (int): Maximum number of parallel threads.

        Returns:
            Dict[str, Optional[List[str]]]: A dictionary where keys are anchor sequences
            and values are lists of matching targets or None.
        """

        validate_input(anchor_input, input_type=InputTypes.ANCHORS)

        if isinstance(anchor_input, (str, Path)) and Path(anchor_input).is_file():
            with Path(anchor_input).open(mode="r", encoding="utf-8") as file:
                # List comprehension to read lines and strip newline characters
                anchor_list = [line.strip() for line in file]
        else:
            anchor_list = ensure_list(anchor_input)

        out = {}

        with ProcessPoolExecutor(max_workers=n_process) as executor:
            # Extract seq_to_readseq_mapping attributes for each sample in parallel.
            futures = {
                executor.submit(
                    self.differential_quantile_table,
                    anchor=anchor,
                    quantile_list=quantile_list,
                ): anchor
                for anchor in anchor_list
            }
            # Store output in dict[sample_id, dict[anchor, list[read sequence]]]
            for future in as_completed(futures):
                try:
                    val = future.result()
                    if val is not None and len(val) > 0:
                        out[futures[future]] = val.index.get_level_values(0)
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

        return out

    def compare_table_analysis(
        self,
        other_table_analysis: "ContingencyTableAnalysis",
        anchor_input: Union[str, List[str], Path],
    ) -> None:
        """
        Compare two different table analysis classes over a set of anchors.
        """

        self.base_logger.info("Start comparison of sets of contingency tables.")

        validate_input(anchor_input, input_type=InputTypes.ANCHORS)

        if isinstance(anchor_input, (str, Path)) and Path(anchor_input).is_file():
            with Path(anchor_input).open(mode="r", encoding="utf-8") as file:
                # List comprehension to read lines and strip newline characters
                anchor_list = [line.strip() for line in file]
        else:
            anchor_list = ensure_list(anchor_input)

        differing_anchors = []

        for anchor_to_compare in anchor_list:
            other_table = other_table_analysis.contingency_table(anchor_to_compare)
            table = self.contingency_table(anchor_to_compare)

            if not other_table.index.equals(table.index):
                self.base_logger.error(
                    f"Indices do not match for anchor {anchor_to_compare}:\n"
                    f"Current table index: {table.index}\n"
                    f"Other table index: {other_table.index}\n"
                    f"Symmetric diff: {other_table.index.symmetric_difference(table.index)}"
                )
                differing_anchors.append(anchor_to_compare)
                continue
            if not other_table.columns.equals(table.columns):
                self.base_logger.error(
                    f"Columns do not match for anchor {anchor_to_compare}:\n"
                    f"Current table columns: {table.columns}\n"
                    f"Other table columns: {other_table.columns}\n"
                    f"Symmetric diff: {other_table.columns.symmetric_difference(table.columns)}"
                )
                differing_anchors.append(anchor_to_compare)
                continue
            if not other_table.equals(table):
                self.base_logger.error(
                    f"Table values do not match for anchor {anchor_to_compare}"
                )
                differing_anchors.append(anchor_to_compare)

        if len(differing_anchors) > 0:
            self.base_logger.error(
                "\n\n"
                f"List of anchors whose contingency tables differ: \n{differing_anchors}"
            )
            self.base_logger.debug(table)
            self.base_logger.debug(other_table)
        else:
            self.base_logger.info("Both sets of contingency tables are identical.")
