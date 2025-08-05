#!/bin/bash

# Usage: ./script.sh [-v] [-d] <folder>
#   -v : Verbose mode
#   -d : Dry run (only show what would be deleted, don't actually delete)
#   <folder> : Folder to recursively search

verbose=0
dry_run=0

# Function to log messages when verbose is enabled
log() {
    if [[ $verbose -eq 1 ]]; then
        echo "$@"
    fi
}

# Function to handle file deletion or dry-run display
delete_or_show() {
    file="$1"
    if [[ $dry_run -eq 1 ]]; then
        echo "[DRY-RUN] Would delete: $file"
    else
        log "Deleting: $file"
        rm "$file"
    fi
}

# Parse options
while getopts "vd" opt; do
    case $opt in
        v) verbose=1 ;;
        d) dry_run=1 ;;
        *) echo "Invalid option"; exit 1 ;;
    esac
done

# Remove processed options from positional parameters
shift $((OPTIND - 1))

# Check if folder is provided
if [ -z "$1" ]; then
    echo "Usage: $0 [-v] [-n] <folder>"
    exit 1
fi

folder="$1"

# Ensure the folder exists
if [[ ! -d "$folder" ]]; then
    echo "Error: Folder '$folder' does not exist."
    exit 1
fi

log "Searching folder: $folder"

# Find all files in the folder, including subdirectories
find "$folder" -type f | while read -r file; do
    base_name="${file%.gz}"  # Remove .gz extension for matching

    # Check if both the uncompressed and compressed versions exist
    if [[ -f "$base_name" && -f "${base_name}.gz" ]]; then
        log "Found partially compressed files: $base_name and ${base_name}.gz

        # Delete the uncompressed file
        delete_or_show $base_name"
    fi
done

log "Process complete."
