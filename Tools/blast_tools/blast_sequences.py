import logging
import pickle as pkl
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Optional

import pandas as pd
from attrs import define, field
from Bio.Blast import NCBIXML
from Bio.Blast.Applications import NcbiblastnCommandline

from Tools.analysis_tools import create_or_load_logger
from Tools.splash_tools.splash_execute.splash_aux import str_to_path


@define(kw_only=True)
class BlastSequences:
    """
    Wrapper class to run BLAST

    """

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    timeout_param: int = field(default=600)
    temp_dir: Path = field(default=Path("/tmp/genomics"), converter=str_to_path)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.base_log_level
        )
        self.shell_logger = create_or_load_logger(
            name="ShellLogger", log_level=self.shell_log_level
        )

        self.temp_dir.mkdir(parents=True, exist_ok=True)

    def _aux_prepare_sequences_to_blast(
        self,
        anchor: str,
        sample_metadata_df: pd.DataFrame,
        list_tsc_target: list[str],
        list_top_target: list[str],
    ) -> str:
        """
        Prepare sequences for BLAST for a given anchor using sample metadata and target lists.

        This method serializes the input data to a temporary file, executes an external
        Python script to process the data, and returns the output.

        Args:
            anchor (str): The anchor identifier.
            sample_metadata_df (pd.DataFrame): DataFrame containing sample metadata.
            list_tsc_target (list[str]): List of TSC targets for the anchor.
            list_top_target (list[str]): List of top targets for the anchor.

        Returns:
            pd.DataFrame: DataFrame output from the external script processing.
        """

        if len(list_top_target) == 0 or len(list_tsc_target) == 0:
            self.base_logger.error(f"Empty target lists for anchor {anchor}.")
            raise ValueError

        input_dict = {
            "anchor": anchor,
            "sample_metadata_df": sample_metadata_df,
            "list_tsc_target": list_tsc_target,
            "list_top_target": list_top_target,
        }
        with tempfile.NamedTemporaryFile(
            mode="wb",
            delete=False,
            dir=self.temp_dir,
            suffix=f"__input_dict_anchor_{anchor}",
        ) as temp_input_dict_file:
            pkl.dump(input_dict, temp_input_dict_file)

        self.base_logger.debug(
            f"Preparing dataframe to BLAST for anchor {anchor} at {temp_input_dict_file.name}"
        )

        output_text = subprocess.run(
            [
                "/home/ubuntu/Genomics/.venv/bin/python",
                "/home/ubuntu/Genomics/Tools/blast_tools/anchor_to_blast_df.py",
                temp_input_dict_file.name,
            ],
            check=True,
            capture_output=True,
            timeout=self.timeout_param,
        )

        df_filepath = output_text.stdout.decode("utf-8").strip()

        self.base_logger.debug(
            f"Completed dataframe to BLAST for anchor {anchor}"
            f"\nDataframe saved at location {df_filepath}"
        )

        return df_filepath

    def prepare_sequences_to_blast(  # noqa C901
        self,
        anchor_list: list[str],
        sample_metadata_df: pd.DataFrame,
        anchor_to_list_tsc_target_dict: dict[str, list[str]],
        anchor_to_list_top_target_dict: dict[str, list[str]],
        n_process: int = 8,
        temp_results_filepath: Optional[Path] = None,
    ) -> pd.DataFrame:
        """
        Prepare sequences for BLAST by processing sample metadata and generating temporary results.

        This method processes sequences in parallel for each anchor in `anchor_list` using a
        ProcessPoolExecutor. It collects the results into a temporary file and constructs
        a DataFrame ready for BLAST.

        Args:
            anchor_list (list[str]): List of anchors to process.
            sample_metadata_df (pd.DataFrame): DataFrame containing sample metadata.
            anchor_to_list_tsc_target_dict (dict[str, list[str]]): Dictionary mapping
                anchors to their corresponding lists of TSC targets.
            anchor_to_list_top_target_dict (dict[str, list[str]]): Dictionary mapping
                anchors to their corresponding lists of top targets.

        Returns:
            pd.DataFrame: DataFrame containing sequences prepared for BLAST,
                with an added 'sequence_id' column.
        """

        if temp_results_filepath is not None:
            df_to_blast = self._aux_process_df_to_blast(str(temp_results_filepath))

        else:
            temp_results_df = pd.DataFrame()

            self.base_logger.info(
                f"Preparing dataframes for provided anchors ({len(anchor_list)})."
            )
            self.base_logger.debug(f"Anchor list:\n {anchor_list}.")

            with tempfile.NamedTemporaryFile(
                delete=False, dir=self.temp_dir, suffix="__df_to_blast"
            ) as temp_file:
                temp_results_file = temp_file.name
                self.base_logger.info(
                    f"Saving temporary dataframes at: {temp_results_file}"
                )

            try:
                with ProcessPoolExecutor(max_workers=n_process) as executor:
                    # Extract seq_to_readseq_mapping attributes for each sample in parallel.
                    futures = {
                        executor.submit(
                            self._aux_prepare_sequences_to_blast,
                            anchor=anchor,
                            sample_metadata_df=sample_metadata_df,
                            list_tsc_target=anchor_to_list_tsc_target_dict[anchor],
                            list_top_target=anchor_to_list_top_target_dict[anchor],
                        ): anchor
                        for anchor in anchor_list
                    }
                    for future in as_completed(futures):
                        completed_anchor = futures[future]
                        completed_anchor_result = future.result()
                        try:
                            temp_results_df = pd.concat(
                                [
                                    temp_results_df,
                                    pd.read_pickle(completed_anchor_result),
                                ]
                            )
                            temp_results_df.to_pickle(temp_results_file)
                            self.base_logger.info(
                                f"Completed anchor {completed_anchor}"
                            )  # Retrieve the result or re-raise exception
                            self.base_logger.debug(
                                f"Result: {completed_anchor_result}"
                                f"\nCurrent results df shape: {temp_results_df.shape}"
                                f"\nNumber unique anchors: {temp_results_df['anchor'].nunique()}"
                            )
                        except TimeoutError:
                            self.base_logger.error(
                                f"Task {completed_anchor} exceeded timeout {self.timeout_param}s."
                            )
                            future.cancel()
                        except subprocess.CalledProcessError as e:
                            self.base_logger.error(
                                f"Command execution failed: return code {e.returncode}: {e.stderr}"
                            )
                        except OSError as e:
                            self.base_logger.error(f"OS error: {e.strerror}")
                        except (
                            Exception  # pylint: disable=W0718
                        ) as e:  # A fallback for unexpected exceptions; use sparingly
                            self.base_logger.error(f"Unexpected error: {str(e)}")
            except TimeoutError:
                self.base_logger.error("Global timeout")

            df_to_blast = self._aux_process_df_to_blast(temp_results_file)

        if (
            len(
                missing_anchors := set(anchor_list).difference(set(df_to_blast["anchor"]))
            )
            > 0
        ):
            logging.warning("Anchors requested are no longer present in the output.")
            logging.warning(f"Number of missing anchors: {len(missing_anchors)}).")
            logging.debug(f"Anchors:\n{missing_anchors}")

        return df_to_blast

    def _aux_process_df_to_blast(self, temp_results_file: str) -> pd.DataFrame:

        df_to_blast = (
            pd.read_pickle(temp_results_file)
            .reset_index(drop=True)
            .reset_index(drop=False, names="sequence_id")
        )
        df_to_blast["sequence_id"] = df_to_blast["sequence_id"].apply(lambda u: f"id_{u}")

        if (df_to_blast["sequence"].apply(len) == 0).any():
            missing_sequences = df_to_blast.loc[
                df_to_blast["sequence"].apply(len) == 0, ["anchor", "target"]
            ]

            self.base_logger.warn(
                f"Some (anchor, target) pairs ({len(missing_sequences)}) have no sequence."
                f"\n{missing_sequences}"
                f"\nDropping those entries from dataframe."
            )

            df_to_blast = df_to_blast[df_to_blast["sequence"] != ""]

        if (
            len(
                duplicated_sequences := df_to_blast.loc[
                    df_to_blast["sequence"].isin(
                        df_to_blast.loc[df_to_blast.duplicated(subset="sequence")][
                            "sequence"
                        ].unique()
                    )
                ]
            )
            > 0
        ):
            self.base_logger.warn(
                f"Some (anchor, target) pairs ({len(duplicated_sequences)}) led to same sequences."
                f"\n{duplicated_sequences['sequence'].nunique()} distinct sequences among those."
                f"\nRemoving duplicates from dataframe."
            )

            df_to_blast.drop_duplicates(subset="sequence", inplace=True)

        return df_to_blast

    def run_blast(
        self,
        df_to_blast: pd.DataFrame,
        evalue: float = 1e-18,
        max_target_seq: int = 50,
        max_hsps: int = 5,
        n_process: int = 8,
    ) -> pd.DataFrame:
        """
        Run BLAST for the given sequences and return the results as a DataFrame.

        This method creates a temporary FASTA file from the input DataFrame, executes a BLAST search
        using the NCBI BLAST command line tool, and processes the resulting XML output to generate a
        DataFrame with the BLAST results.

        Args:
            df_to_blast (pd.DataFrame): DataFrame containing sequences to be blasted.
                Must have columns 'sequence_id' and 'sequence'.

        Returns:
            pd.DataFrame: DataFrame containing BLAST results, including alignment details
                and original sequence information.
        """

        blastn_cline, out_filepath = self._create_blastn_cline(
            df_to_blast,
            evalue=evalue,
            max_target_seq=max_target_seq,
            max_hsps=max_hsps,
            n_process=n_process,
        )
        self.base_logger.info(f"Running BLAST:\n {blastn_cline}")

        with subprocess.Popen(f"{blastn_cline}", shell=True) as blastn_process:
            blastn_process.wait()

            self.base_logger.info(f"BLAST completed. Parsing output file {out_filepath}")

        results_df = (
            self._parse_blast(out_filepath=out_filepath)
            .set_index("sequence_id")
            .join(df_to_blast.set_index("sequence_id"), how="inner")
            .reset_index(drop=True)
        )

        results_df = self._aux_sanity_check_with_anchors(results_df)

        return results_df

    def _create_blastn_cline(
        self,
        df_to_blast: pd.DataFrame,
        evalue: float = 1e-18,
        max_target_seq: int = 10,
        max_hsps: int = 5,
        n_process: int = 8,
    ) -> tuple[str, str]:
        """
        Create a temporary
        """

        with tempfile.NamedTemporaryFile(
            mode="w+", delete=False, suffix="__fasta"
        ) as temp_fasta:
            self.base_logger.info(
                f"Writing sequences to temp FASTA file: {temp_fasta.name}"
            )
            for _, row in df_to_blast.iterrows():
                _ = temp_fasta.write(f">{row['sequence_id']}\n{row['sequence']}\n")

            blastn_cline = NcbiblastnCommandline(
                query=temp_fasta.name,
                db="/home/ubuntu/Data/Reference/mm39/Blast_index/mm39",
                outfmt=5,
                evalue=evalue,
                max_target_seqs=max_target_seq,
                max_hsps=max_hsps,
                num_threads=n_process,
                out=(out_filepath := f"{temp_fasta.name}_out.xml"),
            )

        return blastn_cline, out_filepath

    def _parse_blast(self, out_filepath: str) -> pd.DataFrame:

        with Path(out_filepath).open("r", encoding="utf-8") as f:

            blast_records = NCBIXML.parse(f)
            records = list(blast_records)

            # Process and structure the data
            results = []
            for record in records:
                assert len(record.alignments) == len(record.descriptions)
                for alignment_idx, (alignment, description) in enumerate(
                    zip(record.alignments, record.descriptions)
                ):
                    for hsp_idx, hsp in enumerate(alignment.hsps):
                        results.append(
                            {
                                "sequence_id": str(record.query),
                                "record_query_letters": record.query_letters,
                                "record_query_id": record.query_id,
                                "record_query_length": record.query_length,
                                "alignment_idx": alignment_idx,
                                "alignment_title": alignment.title,
                                "alignment_hit_id": alignment.hit_id,
                                "alignment_hit_def": alignment.hit_def,
                                "alignment_length": alignment.length,
                                "alignment_accession": alignment.accession,
                                "description_title": description.title,
                                "description_score": description.score,
                                "description_bits": description.bits,
                                "description_e_value": description.e,
                                "description_num_alignments": description.num_alignments,
                                "description_accession": description.accession,
                                "hsp_idx": hsp_idx,
                                "hsp_score": hsp.score,
                                "hsp_bits": hsp.bits,
                                "hsp_e_value": hsp.expect,
                                "hsp_identities": hsp.identities,
                                "hsp_positives": hsp.positives,
                                "hsp_gaps": hsp.gaps,
                                "hsp_align_length": hsp.align_length,
                                "hsp_strand": hsp.strand,
                                "hsp_query": hsp.query,
                                "hsp_query_start": hsp.query_start,
                                "hsp_query_end": hsp.query_end,
                                "hsp_match": hsp.match,
                                "hsp_subject": hsp.sbjct,
                                "hsp_subject_start": hsp.sbjct_start,
                                "hsp_subject_end": hsp.sbjct_end,
                            }
                        )

        return pd.DataFrame(results)

    def _aux_sanity_check_with_anchors(self, out: pd.DataFrame) -> pd.DataFrame:

        # Check that each pair (anchor, target) leads to a unique sequence
        assert (
            out.groupby(["anchor", "target"])
            .apply(lambda u: u["sequence"].nunique())
            .unique()
            == [1]
        ).all()

        # Check that any sequence is derived from a single anchor.
        # This is the result of removing duplicated sequences in the preparation step.
        assert (out.groupby("sequence")["anchor"].nunique().unique() == [1]).all()

        # Drop record_query_letters
        assert (out["record_query_letters"] == out["record_query_length"]).all()

        # Drop record_query_id
        assert (
            out.groupby("sequence")["record_query_id"].nunique().unique() == [1]
        ).all()

        # Drop record_query_length
        assert (out["record_query_length"] == out["sequence"].apply(len)).all()

        # Drop alignment_accession
        assert (
            out.groupby(["sequence", "alignment_idx"])["alignment_accession"]
            .nunique()
            .unique()
            == [1]
        ).all()

        # Drop description_accession
        assert (
            out.groupby(["sequence", "alignment_idx"])["description_accession"]
            .nunique()
            .unique()
            == [1]
        ).all()

        # Drop alignment_title and description_title
        assert (out["alignment_title"] == out["description_title"]).all()
        assert (
            out.apply(
                lambda u: f"{u['alignment_hit_id']} {u['alignment_hit_def']}"
                == u["alignment_title"],
                axis=1,
            )
        ).all()

        # Drop description_num_alignments (it's the number of entries when grouping
        # by sequence, alignment_idx).
        assert (
            out.groupby(["sequence", "alignment_idx"])
            .apply(lambda u: u["description_num_alignments"].unique()[0] == len(u))
            .all()
        )

        # Drop columns
        out = out.drop(
            columns=[
                "record_query_letters",
                "record_query_id",
                "record_query_length",
                "alignment_title",
                "alignment_accession",
                "description_title",
                "description_accession",
                "description_num_alignments",
            ],
            errors="ignore",
        )

        # Check alignment_length is characterized by alignment_hit_def: each
        # alignment_hit_def has its unique corresponding alignment_length value.
        assert (
            out[["alignment_hit_def", "alignment_length"]]
            .value_counts()
            .reset_index(drop=False)["alignment_hit_def"]
            .value_counts()
            .unique()
            == [1]
        ).all()

        # Rename description_ columns into alignment_ columns
        # Rename alignment_length to reflect its characterization from _hit_
        out = out.rename(
            columns={
                "description_score": "alignment_score",
                "description_bits": "alignment_bits",
                "description_e_value": "alignment_e_value",
                "alignment_length": "alignment_hit_length",
            }
        )

        # Check uniqueness of alignment_ columns wrt to idx.
        for alignment_column in [
            col for col in out.columns if col.startswith("alignment_")
        ]:
            assert (
                out.groupby(["sequence", "alignment_idx"])[alignment_column]
                .nunique()
                .unique()
                == [1]
            ).all()

        # Check alignment_e_value is minimum over HSPs
        assert (
            out.groupby(["sequence", "alignment_idx"]).apply(
                lambda u: u["alignment_e_value"].unique()[0] == u["hsp_e_value"].min()
            )
        ).all()

        # Check alignment_bits is maximum over HSPs
        assert (
            out.groupby(["sequence", "alignment_idx"]).apply(
                lambda u: u["alignment_bits"].unique()[0] == u["hsp_bits"].max()
            )
        ).all()

        # Check alignment_score is maximum over HSPs
        assert (
            out.groupby(["sequence", "alignment_idx"]).apply(
                lambda u: u["alignment_score"].unique()[0] == u["hsp_score"].max()
            )
        ).all()

        # Check that each hsp_idx is distinct within an alignment.
        assert (
            out.groupby(["sequence", "alignment_idx"])["hsp_idx"].value_counts().unique()
            == [1]
        ).all()

        # Check that hsp_strand is always positive for the query.
        assert (
            out["hsp_strand"].apply(pd.Series)[0].value_counts().index == ["Plus"]
        ).all()

        # Check that hsp_strand info is actually derived from _start and _end.
        assert (
            (out["hsp_query_start"] <= out["hsp_query_end"])
            == (out["hsp_strand"].apply(pd.Series)[0] == "Plus")
        ).all()  # Always Plus: <-> always start < end.

        assert (
            (out["hsp_subject_start"] <= out["hsp_subject_end"])
            == (out["hsp_strand"].apply(pd.Series)[1] == "Plus")
        ).all()

        # Check that hsp_identities and hsp_positives are equal, and that those are the
        # number of matches '|' in the hsp_match.
        # Gaps are not equal to the number of spaces in hsp_match. These spaces may correspond
        # to gaps (insertions/deletions) but also polymorphisms.
        assert (out["hsp_identities"] == out["hsp_positives"]).all()
        assert (
            out["hsp_identities"] == out["hsp_match"].apply(lambda u: u.count("|"))
        ).all()

        # Check that hsp_align_length is the length of hsp_match.
        assert (out["hsp_align_length"] == out["hsp_match"].apply(len)).all()

        # Check that hsp_align_length >= hsp_identities + hsp_gaps
        assert (out["hsp_align_length"] >= (out["hsp_positives"] + out["hsp_gaps"])).all()

        # Reorder columns, remove those
        out = (
            out[
                [
                    "anchor",
                    "target",
                    "sequence",
                    "target_in_TSC",
                    "alignment_idx",
                    "alignment_hit_id",
                    "alignment_hit_def",
                    "alignment_hit_length",
                    "alignment_bits",
                    "alignment_score",
                    "alignment_e_value",
                    "hsp_idx",
                    "hsp_bits",
                    "hsp_score",
                    "hsp_e_value",
                    # "hsp_align_length",
                    # "hsp_identities",
                    "hsp_gaps",
                    # "hsp_positives",
                    # "hsp_strand",
                    "hsp_match",
                    "hsp_query",
                    "hsp_query_start",
                    "hsp_query_end",
                    "hsp_subject",
                    "hsp_subject_start",
                    "hsp_subject_end",
                ]
            ]
            .sort_values(["anchor", "target", "alignment_idx", "hsp_idx"])
            .reset_index(drop=True)
        )

        return out
