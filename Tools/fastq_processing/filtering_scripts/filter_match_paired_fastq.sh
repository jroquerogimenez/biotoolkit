#!/bin/bash

# Extract reads from the second paired FASTQ file that match the first paired
# (filtered) FASTQ file. 
# Usage:
#   ./filter_match_paired_fastq.sh filtered_fastq_1_file to_filter_fastq_2_file




# Assign arguments to variables
filtered=$1
to_filter=$2

DIR="$(dirname "$(readlink -f "$0")")"
source "$DIR/script_tools.sh"

# Extract the directory path from the file
dir_path=$(dirname "$filtered")
if [[ "$filtered" == *.gz ]]; then
    base_name=$(basename "$filtered" .fastq.gz)
else
    base_name=$(basename "$filtered" .fastq)
fi
# Create a temporary file in the extracted directory
temp_file=$(mktemp "${dir_path}/${base_name}.tmp.XXXXXX")

# Function to clean up before exit
cleanup() {
    rm -f $"$temp_file"
}

# Trap EXIT signal to ensure cleanup runs on script exit
trap cleanup EXIT

process_paired_fastq() {
    local filtered_fastq_file=$1
    local fastq_file_to_filter=$2

    # Check if the FASTQ file is compressed and set the appropriate command to read it
    local read_command_filtered
    if [[ "$filtered_fastq_file" == *.gz ]]; then
        read_command_filtered="zcat"
    else
        read_command_filtered="cat"
    fi

    $read_command_filtered "$filtered_fastq_file" | LC_ALL=C awk -v temp="$temp_file" '
    BEGIN { ORS="@@@\n"; }
    NR % 4 == 1 {print $1 > temp}
    '

    # Check if the FASTQ file is compressed and set the appropriate command to read it
    local read_command_to_filter
    if [[ "$fastq_file_to_filter" == *.gz ]]; then
        read_command_to_filter="zcat"
    else
        read_command_to_filter="cat"
    fi

    # Use awk to subset the FASTQ file based on record numbers in the temp file
    $read_command_to_filter "$fastq_file_to_filter" | LC_ALL=C awk 'ORS=(NR%4?"\n":"@@@\n")' | \
    LC_ALL=C awk -v temp="$temp_file" 'BEGIN { 
        RS="@@@\n"; 
        FS="\n"; 
        if ((getline record < temp) > 0) {
            next_record = record
        } else {
            exit
        }
    }
    {
        split($1, arr, " ");
        first_word = arr[1];

        # Check if the current record number matches the record from the temp file
        if (first_word == next_record) {
            print $0  # Print the whole record
            if ((getline record < temp) <= 0) {
                exit # End of temp file, exit
            } else {
                next_record = record  # Update to the next record number
            }
        }
    }'
}

# Wrapper function to process the FASTQ file and capture output
process_and_capture_output() {
    local input_file_filtered=$1
    local input_file_to_filter=$2

    # Determine the output file name based on input file extension
    local output_file
    if [[ "$input_file_to_filter" == *.gz ]]; then
        output_file="${input_file_to_filter%.fastq.gz}.filtered.fastq.gz"
    else
        output_file="${input_file_to_filter%.fastq}.filtered.fastq"
    fi

    # Call the process function using command substitution and redirect output to the new file
    if [[ "$input_file_to_filter" == *.gz ]]; then
        process_paired_fastq "$input_file_filtered" "$input_file_to_filter" | gzip > "$output_file"
    else
        process_paired_fastq "$input_file_filtered" "$input_file_to_filter" > "$output_file"
    fi
}

process_and_capture_output $filtered $to_filter
