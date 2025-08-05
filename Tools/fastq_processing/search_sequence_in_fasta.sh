#!/bin/bash

# Check if both file and sequence are provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <fastq_file> <sequence>"
    exit 1
fi

fastq_file=$1
sequence=$2

# Print a description of what the script will do
echo "Searching for sequence '$sequence' in FASTQ file '$fastq_file'."

# Search for the sequence in the FASTQ file
# FASTQ format: every 4th line starting from the second line contains the sequence
LC_ALL=C if awk 'NR % 4 == 2' "$fastq_file" | grep -F -q "$sequence"; then
    echo "Sequence found."
else
    echo "Sequence not found."
fi
