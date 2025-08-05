#!/bin/bash

# Script that generates SPLASH-compatible sample sheet by scanning a folder
# containing .fastq files and extracting pairs of (filename, filepath) 
# into an output txt file.



# Check if a folder path is provided
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <folder_path>"
    exit 1
fi

folder_path=$1
output_file="sample_sheet.txt"

# Check if the folder exists
if [ ! -d "$folder_path" ]; then
    echo "Error: Directory $folder_path does not exist."
    exit 1
fi

# Check if the output file already exists
if [ -f "$output_file" ]; then
    echo "Error: File $output_file already exists."
    exit 1
fi

# Print the folder being searched
echo "Searching for .fastq.gz files in $folder_path"

# Initialize file count
file_count=0

# Search for .fastq.gz files and write to the output file using process substitution
while read -r file; do
    filename=$(basename "$file" .fastq.gz)
    echo -e "$filename\t$(realpath "$file")" >> "$output_file"
    ((file_count++))
done < <(find "$folder_path" -maxdepth 1 -type f -name "*.fastq.gz")

# Report the total number of files found
echo "Total number of .fastq.gz files found: $file_count"
echo "File list written to $output_file"
