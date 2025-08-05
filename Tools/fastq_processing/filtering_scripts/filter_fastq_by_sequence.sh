#!/bin/bash

# This script subsets a FASTQ file (compressed or uncompressed) to include only those reads that contain a specific nucleotide sequence
# or any of a list of sequences. It also handles paired-end FASTQ files.
# Default behavior is to look for and process the paired file, if found. We can optionally ignore the paired
# file even if found. We can alternatively raise an error if the paired file is not found.
# Paired files must be named with the convention *_1.fastq(.gz) / *_2.fastq(.gz)
# Usage:
#   ./extract_reads_from_fastq.sh <sequence_or_file> <fastq_file>
# Where:
#   <sequence_or_file> is either a single nucleotide sequence or a file containing multiple sequences (one per line).
#   <fastq_file> is the path to the FASTQ file to be processed.



# Function to display usage information
usage() {
    echo "Usage: $0 <sequence_or_file> <fastq_file>" >&2
    exit 1
}

# Check if at least two arguments are given
if [ "$#" -lt 2 ]; then
    usage
fi

# Assign arguments to variables
sequence_or_file=$1
fastq_file=$2

DIR="$(dirname "$(readlink -f "$0")")"
source "$DIR/script_tools.sh"

# Check if the FASTQ file exists
if [ ! -f "$fastq_file" ]; then
    echo "Error: FASTQ file not found." >&2
    exit 1
else
    check_fastq_format "$fastq_file"
fi


# Function to handle both compressed and uncompressed FASTQ files
process_fastq() {
    local fastq_file=$1

    # Check if the file is compressed
    if [[ "$fastq_file" == *.gz ]]; then
        zcat "$fastq_file"
    else
        cat "$fastq_file"
    fi | LC_ALL=C awk 'ORS=(NR%4?"\n":"@@@\n")' | \
    LC_ALL=C awk -v seq="$sequence_regex" 'BEGIN { RS="@@@\n"; FS="\n" }
    {
        if ($2 ~ seq) {
            print $0
        }
    }'
}

# Wrapper function to process the FASTQ file and capture output
process_and_capture_output() {
    local input_fastq_file=$1

    # Determine the output file name based on input file extension
    local output_fastq_file
    if [[ "$input_fastq_file" == *.gz ]]; then
        output_fastq_file="${input_fastq_file%.fastq.gz}.filtered.fastq.gz"
    else
        output_fastq_file="${input_fastq_file%.fastq}.filtered.fastq"
    fi

    # Call the process function using command substitution and redirect output to the new file
    if [[ "$input_fastq_file" == *.gz ]]; then
        process_fastq "$input_fastq_file" | gzip > "$output_fastq_file"
    else
        process_fastq "$input_fastq_file" > "$output_fastq_file"
    fi

    # check_fastq_format "$output_fastq_file"
}

# Determine if the first argument is a file or a single sequence
if [ -f "$sequence_or_file" ]; then
    # It's a file, read sequences into an array
    readarray -t sequences < "$sequence_or_file"
else
    # It's a single sequence, store it in an array
    sequences=("$sequence_or_file")
fi

# Convert the array to a string of sequences separated by '|'
sequence_regex=$(IFS="|" ; echo "${sequences[*]}")

# Process the FASTQ file
process_and_capture_output "$fastq_file" 

