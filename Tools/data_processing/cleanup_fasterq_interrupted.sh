#!/bin/bash

# Auxiliary function to clean a working directory where fasterq-dump was executed but
# did not successfully complete. As a consequence in the directory there's both a 
# .fastq file and a fasterq... directory.

# This tool cleans those incomplete .fastq files and fasterq... directories. It is meant
# to be executed after a failed run of fasterq_dump.



# Function to display usage and handle dry run flag
usage() {
    echo "Usage: $0 [-d] <path-to-parent-directory>"
    echo "  -d  Dry run: Show what would be deleted without actually deleting anything."
    exit 1
}

DRY_RUN=0
while getopts ":d" opt; do
  case ${opt} in
    d ) DRY_RUN=1 ;;
    \? ) usage ;;
  esac
done
shift $((OPTIND -1))

[ $# -eq 1 ] || usage

PARENT_DIR=$1

if [ ! -d "$PARENT_DIR" ]; then
    echo "Error: The specified directory does not exist."
    exit 1
fi

log() {
    echo "[$(date +'%Y-%m-%d %H:%M:%S')] $1"
}

perform_action() {
    if [ $DRY_RUN -eq 1 ]; then
        echo "DRY RUN: Would delete $1"
    else
        rm -rf "$1"
        echo "Deleted $1"
    fi
}

# Simplified main logic
find "$PARENT_DIR" -type d -name 'fasterq*' | while read -r fasterq_dir; do
    log "Found 'fasterq...' directory: $fasterq_dir"

    # Delete the 'fasterq...' subdirectory or display it if dry run
    perform_action "$fasterq_dir"

    # Correctly process .fastq files
    parent_dir="${fasterq_dir%/*}" # Get the parent directory of fasterq... directory
    shopt -s nullglob # Ensure globbing returns empty if no matches
    for fastq_file in "$parent_dir"/*.fastq; do
        perform_action "$fastq_file"
    done
    shopt -u nullglob # Disable nullglob option

    log "Processed directory: $parent_dir"
done

log "Script execution completed."
