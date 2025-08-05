#!/bin/bash

# Script Description:
# This script allows for parallel processing of FASTQ files based on a filtering script.
# It supports processing either a single FASTQ file or a list of FASTQ files.
# It allows control over the number of parallel executions.
# 
# This script accepts any filtering script whose usage is $ filtering_script.sh param fastq_file.fastq
# Param may be a string, a path to a params.txt file, a list of nucleotide sequences, etc.
#
# # Usage:
#   With a single nucleotide sequence and a single FASTQ file:
#     ./parallel_extract_reads.sh --param_file_or_value param_file_or_value.txt --fastq_file my_reads.fastq --extract_script_path path [--parallel_jobs N]
#
#   With a file containing a list of nucleotide sequences and a list of FASTQ files:
#     ./parallel_extract_reads.sh --param_file_or_value param_file_or_value.txt --fastq_file_list fastq_files_list.txt --extract_script_path path [--parallel_jobs N]

# Default values
parallel_jobs=4

# Function to show usage
usage() {
    (
    echo "Usage: $0 [OPTIONS]"
    echo
    echo "Options:"
    echo "  --param_file_or_value  Parameter file."
    echo "  --fastq_file           Single FASTQ file"
    echo "  --fastq_file_list      Path to file containing list of FASTQ files"
    echo "  --extract_script_path  Path to extract_reads_from_fastq.sh script"
    echo "  --parallel_jobs        Number of parallel jobs to run (default: $parallel_jobs)"
    echo
    ) >&2
    exit 1
}

# Parse command line options
while [ "$#" -gt 0 ]; do
    case "$1" in
        --param_file_or_value)
            param_file_or_value="$2"
            shift 2
            ;;
        --fastq_file)
            fastq_file="$2"
            shift 2
            ;;
        --fastq_file_list)
            fastq_file_list="$2"
            shift 2
            ;;
        --extract_script_path)
            extract_script_path="$2"
            shift 2
            ;;
        --parallel_jobs)
            parallel_jobs="$2"
            shift 2
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage
            ;;
    esac
done

# Print the arguments being used
echo
echo "Filtering Parameters File: $param_file_or_value"
echo "FASTQ File/List: ${fastq_file:-$fastq_file_list}"
echo "Extract Script Path: $extract_script_path"
echo "Parallel Jobs: $parallel_jobs"
echo

# Check for conflicting options
if [ -n "$fastq_file" ] && [ -n "$fastq_file_list" ]; then
    echo "Error: --fastq_file and --fastq_file_list cannot be used simultaneously." >&2
    usage
fi

# Check for necessary parameters
if [ -z "$param_file_or_value" ]; then
    echo "Error: Filtering parameter file required." >&2
    usage
fi

if [ -z "$extract_script_path" ]; then
    echo "Error: Must provide path to script that contains filtering logic." >&2
    usage
fi

if [ -z "$fastq_file" ] && [ -z "$fastq_file_list" ]; then
    echo "Error: FASTQ file or FASTQ file list required." >&2
    usage
fi


# Function to run extract_reads_from_fastq.sh and redirect output to a new file
run_extraction () {
    local fastq_file=$1
    local extract_script=$2
    local parameter_file=$3

    echo "Processing $fastq_file"

    # Construct the command in a compact form
    local cmd="$extract_script ${parameter_file/NONE/} $fastq_file"

    # Print the command to stdout for informational purposes
    echo "Executing command: $cmd"

    # Execute the command
    eval $cmd
}

export -f run_extraction

# Process FASTQ files
if [ -n "$fastq_file" ]; then
    # Single FASTQ file
    run_extraction "$fastq_file" "$extract_script_path" "$param_file_or_value"
elif [ -n "$fastq_file_list" ]; then
    # List of FASTQ files
    cat "$fastq_file_list" | xargs -I {} -P "$parallel_jobs" bash -c 'run_extraction "$@"' _ {} "$extract_script_path" "$param_file_or_value"
else
    echo "Error: No valid FASTQ file or file list provided." >&2
    exit 1
fi
