import tempfile
from io import StringIO

import pandas as pd
from Bio.Blast import NCBIXML
from Bio.Blast.Applications import NcbiblastnCommandline


class BlastError(Exception):
    """Custom exception for errors in the BLAST process."""

    def __init__(self, message: str, stderr: str, command: str):
        super().__init__(message)
        self.stderr = stderr
        self.command = command

    def __str__(self) -> str:
        return f"{self.args[0]}\nBLAST Error: {self.stderr}\nCommand: {self.command}"


def run_blast(
    df: pd.DataFrame, db_path: str, evalue_threshold: float = 1.0, max_hits: int = 50
) -> pd.DataFrame:
    """
    Runs a BLASTn search for multiple sequences against a specified local database.

    Parameters:
    df (pd.DataFrame): A DataFrame containing two columns: 'sequence_id' for unique sequence IDs and
                       'sequence' for the nucleotide sequences.
    db_path (str): The file path to the local BLAST database.
    evalue_threshold (float, optional): The E-value threshold for BLAST search. Defaults to 1.0.
    max_hits (int, optional): Maximum number of aligned sequences to return. Defaults to 50.


    Returns:
    pd.DataFrame: A DataFrame with BLAST results, including the sequence ID, match ID, alignment length, score, gaps, e-value,
                  and the start and end positions of each match.

    Each sequence from the input DataFrame is written to a temporary FASTA file and used as the query for the BLASTn search.
    The function returns a DataFrame with the results of these searches, collating matches from the BLAST database.
    """

    # Check if the DataFrame contains the required columns
    if "sequence_id" not in df.columns or "sequence" not in df.columns:
        raise ValueError("DataFrame must contain 'sequence_id' and 'sequence' columns.")

    # Create a temporary FASTA file
    with tempfile.NamedTemporaryFile(mode="w+", delete=False) as temp_fasta:
        for _, row in df.iterrows():
            temp_fasta.write(f">{row['sequence_id']}\n{row['sequence']}\n")
        temp_fasta_path = temp_fasta.name

    # Setup the BLAST command
    blastn_cline = NcbiblastnCommandline(
        query=temp_fasta_path,
        db=db_path,
        outfmt=5,
        evalue=evalue_threshold,
        max_target_seqs=max_hits,
    )

    stdout, stderr = blastn_cline()

    # Check for errors
    if stderr:
        raise BlastError("Error occurred while running BLAST.", stderr, str(blastn_cline))

    # Parse the XML output
    blast_records = NCBIXML.parse(StringIO(stdout))
    records = list(blast_records)

    # Process and structure the data
    results = []
    for record in records:
        for alignment in record.alignments:
            for hsp in alignment.hsps:
                results.append(
                    {
                        "sequence_id": str(record.query),
                        "match_id": alignment.title.split("|")[1],
                        "description": alignment.title.split("|")[-1],
                        "align_length": hsp.align_length,
                        "score": hsp.score,
                        "gaps": hsp.gaps,
                        "e_value": hsp.expect,
                        "query_start": hsp.query_start,
                        "query_end": hsp.query_end,
                        "subject_start": hsp.sbjct_start,
                        "subject_end": hsp.sbjct_end,
                    }
                )

    return pd.DataFrame(results)


# # Assuming base_logger is instantiated elsewhere with logging.getLogger(name)
# base_logger = logging.getLogger("blast_db_check")


# @attr.s(auto_attribs=True)
# class BlastDBChecker:
#     db_path: Path

#     def __attrs_post_init__(self) -> None:
#         """
#         Post-initialization to ensure db_path is a Path instance.
#         """
#         if not isinstance(self.db_path, Path):
#             self.db_path = Path(self.db_path)
#         base_logger.info(f"Initialized BlastDBChecker for {self.db_path}")

#     def check_db_files(self) -> bool:
#         """
#         Checks for the presence of necessary BLAST database files.

#         Returns:
#             bool: True if all necessary files are found, False otherwise.
#         """
#         expected_extensions = [".nhr", ".nin", ".nsq"]
#         found_files = {ext: False for ext in expected_extensions}

#         for file in self.db_path.iterdir():
#             for ext in expected_extensions:
#                 if file.suffix == ext:
#                     found_files[ext] = True
#                     base_logger.info(f"Found {ext} file: {file}")

#         missing_files = [ext for ext, found in found_files.items() if not found]
#         if missing_files:
#             base_logger.error(f"Missing database files: {', '.join(missing_files)}")
#             return False
#         return True


# def check_and_update_blastdb_env(desired_path: str) -> None:
#     """
#     Checks the current BLASTDB environment variable and updates it if necessary.

#     Args:
#         desired_path (str): The desired path for the BLASTDB environment variable.
#     """
#     current_blastdb = os.environ.get("BLASTDB")
#     if current_blastdb != desired_path:
#         base_logger.info(f"Updating BLASTDB from {current_blastdb} to {desired_path}")
#         os.environ["BLASTDB"] = desired_path
#     else:
#         base_logger.info("BLASTDB is already set to the desired path.")


# # if __name__ == "__main__":
# #     desired_path = "/home/ubuntu/Data/Reference/mm39/Blast_index"
# #     check_and_update_blastdb_env(desired_path)

# # def test_blast_db_checker():
# #     """
# #     Tests the BlastDBChecker class.
# #     """
# #     # Example usage - replace with your actual path
# #     checker = BlastDBChecker("/home/ubuntu/Data/Reference/mm39/Blast_index")
# #     assert checker.check_db_files(), "Database files are missing or incorrectly named."
