#!/bin/bash

# This auxiliary function serves as an intermediate step between fasterq-dump execution and
# uploading files to s3. It compresses all .fastq files it finds within a folder, 
# excluding those that either belong to a directory that contains a fasterq... subdirectory
# (meaning fasterq-dump is in process or failed), or belong to a directory that already contains
# a .fastq.gz file (meaning gzip is in process or completed and left the original file).

# This script assumes that within a folder there's a subset of fastq files that are all either
# correctly gzipped or not (which is the main situation when running fasterq-dump first, which
# generates one folder per SRA accession).


# Function to display usage and handle flags
usage() {
    echo "Usage: $0 [-d] [-v] [-l LIMIT] <path-to-parent-directory>"
    echo "  -d  Dry run: Show what would be compressed without actually compressing anything."
    echo "  -v  Verbose mode: provide more details about script execution."
    echo "  -l  Limit the number of parallel gzip executions. Unlimited by default."
    exit 1
}

# Initialize flags and parameters
dryrun=0
verbose=0
limit=""  # Empty means no limit

# Parse command-line options
while getopts ":dvl:h" opt; do
    case "${opt}" in
        d)
            dryrun=1
            ;;
        v)
            verbose=1
            ;;
        l)
            limit=$OPTARG
            ;;
        h)
            usage
            ;;
        *)
            usage
            ;;
    esac
done

shift $((OPTIND -1))

# Check for directory argument
if [ $# -ne 1 ]; then
    echo "Error: Missing path-to-parent-directory argument."
    usage
fi

directory=$1

# Logging function with timestamp
log() {
    if [ $verbose -eq 1 ]; then
        echo "[$(date +'%Y-%m-%d %H:%M:%S')] $1"
    fi
}

# Function to check for subdirectories starting with "fasterq"
has_fasterq_subdir_or_zipped_fastq() {
    if [ $(find "$1" -maxdepth 1 -type d -name 'fasterq*' | wc -l) -gt 0 ]; then
        return 0 # true, has fasterq subdirectory
    elif [ $(find "$1" -maxdepth 1 -type f -name '*fastq.gz' | wc -l) -gt 0 ]; then 
        return 0 # true, has zipped file
    else
        return 1 # false, does not have
    fi
}

# Function to generate gzip commands
generate_gzip_cmd() {
    local file="$1"
    if [ $dryrun -eq 1 ]; then
        echo "echo 'Would compress: $file'"
    else
        echo "gzip '$file'"
    fi
}

# Prepare parallel command options
parallel_opts=()
if [ ! -z "$limit" ]; then
    parallel_opts+=("-j$limit")
fi
if [ $verbose -eq 1 ]; then
    parallel_opts+=("--verbose")
fi

export -f has_fasterq_subdir_or_zipped_fastq
export -f log
export dryrun
export verbose

# Find .fastq files and process them
find "$directory" -type f -name '*.fastq' -print0 |
while IFS= read -r -d $'\0' file; do
    if ! has_fasterq_subdir_or_zipped_fastq "$(dirname "$file")"; then
        generate_gzip_cmd "$file"
    else
        log "Skipping: $file (found 'fasterq' subdirectory)"
    fi
done | parallel "${parallel_opts[@]}"

log "Operation completed."
