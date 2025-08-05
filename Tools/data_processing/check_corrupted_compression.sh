#!/bin/bash

# Script Purpose:
# This script searches for all .gz files in a specified directory (and its subdirectories)
# and checks each file for corruption using 'gzip -t'. It outputs the process results,
# including any errors, directly to the console.

usage() {
    echo "Usage: $0 [path_to_directory]"
    echo "Example: $0 /path/to/your/folder"
    exit 1
}

# Check if the correct number of arguments is given
if [ $# -ne 1 ]; then
    usage
fi

# The first argument is the base directory to search for .gz files.
BASE_DIR="$1"

# Check if the specified directory exists
if [ ! -d "$BASE_DIR" ]; then
    echo "Error: The specified directory does not exist."
    exit 1
fi

# Custom logger function for console messages
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

# Start logging to the console
log "Starting to check .gz files in $BASE_DIR for corruption."

# Find all .gz files and check each one with gzip -t.
# Redirecting stderr to stdout to capture potential error messages.
find "$BASE_DIR" -type f -name '*.gz' -print0 | while IFS= read -r -d $'\0' file; do
    if gzip -t "$file" 2>&1; then
        log "Checked $file: OK"
    else
        log "ERROR checking $file: Possible corruption."
    fi
done

log "Finished checking .gz files."
