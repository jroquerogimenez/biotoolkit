import json
from pathlib import Path


def generate_json_dict(
    input_sample_sheet: str,
    output: str,
    contrasts: str,
    nf_outdir: str,
    reference_folder: str,
) -> None:

    data = {
        "input": str(input_sample_sheet),
        "contrasts": str(contrasts),
        "source": "fastq",
        "outdir": str(nf_outdir),
        "fasta": f"{reference_folder}/mm39/GCF_000001635.27/GCF_000001635.27_GRCm39_genomic.fna",
        "gtf": f"{reference_folder}/mm39/GCF_000001635.27/mm39_genomic.gtf",
        "gff": f"{reference_folder}/mm39/GCF_000001635.27/genomic.gff",
        "transcript_fasta": f"{reference_folder}/mm39/GCF_000001635.27/rna.fna",
        "star_index": f"{reference_folder}/mm39/STAR_index_files/",
        "aligner": "star",
        "pseudo_aligner": "",
        "save_unaligned": True,
        "save_align_intermeds": True,
        "rmats": False,
        "dexseq_exon": False,
        "edger_exon": False,
        "dexseq_dtu": False,
        "sashimi_plot": False,
        "suppa": False,
    }

    with Path(output).open("w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=4, separators=(",", ": "))
