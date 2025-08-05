from typing import List

import pandas as pd
import pybedtools


def series_to_bed(series: pd.Series) -> pybedtools.BedTool:
    """
    Convert a pandas Series of genomic intervals to a BED file. If there's no strand value in any item,
    the BED file will contain only chromosome, start, and end columns. If strand values are present,
    they will be included as the fourth column.

    Parameters:
    - series: pandas Series, each item in the format 'chr:start-stop' or 'chr:start-stop:strand'

    Returns:
    - A pybedtools.BedTool object representing the intervals
    """
    # Extract chrom, start, end, and optionally strand using regex
    df = series.str.extract(r"(chr\w+):(\d+)-(\d+)(?::(.))?")

    # Check for strand information presence
    strand_present = not df[3].isnull().all()

    # Convert to a list of intervals using pybedtools, including strand information if available
    if strand_present:
        interval_list: List[pybedtools.Interval] = [
            pybedtools.Interval(
                chrom=row[0],
                start=int(row[1]),
                end=int(row[2]),
                strand=row[3] if pd.notnull(row[3]) else ".",
            )
            for row in df.itertuples(index=False)
        ]
    else:
        interval_list = [
            pybedtools.Interval(chrom=row[0], start=int(row[1]), end=int(row[2]))
            for row in df.itertuples(index=False, name=None)
        ]

    # Create a BedTool object from the list of intervals
    bedtool_out = pybedtools.BedTool(interval_list)

    return bedtool_out
