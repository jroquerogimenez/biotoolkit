#!/bin/bash

### Stage SRA

# FASTQ files are too large to be kept in the EC2 storage. For running tools like 
# SPLASH, it's better to provision a temporary new volume and attach it to the EC2 instance
# where we can download FASTQ files from S3, where storage is much cheaper.

# Script that takes as input a text file of the form sra_{my_experiment}.txt
# and does the following:
#  - Searches for .fastq files in s3 bucket s3://jaimemain/PublicData/{my_experiment}
#  based on their SRA accession number
#  - Downloads them to the current EC2 instance for processing.

# Use case:
# ~/Genomics/Tools/stage_SRA.sh sra_test.txt s3://jaimemain/PublicData/mm9_SC/

# Similar to the script download_SRA.sh, sra_test.txt is a list of SRA accessions like SRR17793186

# Default S3 bucket and path
default_s3_bucket_path="s3://default-bucket-name/default-path/"

# Function to check if a file exists in S3
check_file_exists() {
    if aws s3 ls "$1" > /dev/null; then
        return 0
    else
        return 1
    fi
}

# Function to download a file from S3
download_file() {
    if aws s3 ls "$1" > /dev/null; then
        echo "Downloading file: $1"
        aws s3 cp "$1" .
    else
        echo "File not found: $1"
    fi
}

# Check for minimum number of arguments
if [ "$#" -lt 1 ]; then
    echo "Usage: $0 <sample_names_file> [s3_bucket_path]"
    exit 1
fi

# Assign the arguments to variables
samples_file=$1
s3_bucket_path=${2:-$default_s3_bucket_path} # Use provided or default bucket path

# Print the initial description
echo "Starting the file download process."
echo "Sample names file: $samples_file"
echo "S3 bucket and path: $s3_bucket_path"
echo "Destination directory (EC2 instance): $(pwd)"

# Generate the list of files to download
download_list=()
while IFS= read -r sample; do
    echo "Processing sample: $sample"
    file_count=0

    file1="${s3_bucket_path}${sample}_1.fastq.gz"
    file2="${s3_bucket_path}${sample}_2.fastq.gz"

    if check_file_exists "$file1"; then
        download_list+=("$file1")
        ((file_count++))
    fi
    if check_file_exists "$file2"; then
        download_list+=("$file2")
        ((file_count++))
    fi

    echo "Found $file_count FASTQ file(s) for sample $sample"
done < "$samples_file"

# Export the download_file function
export -f download_file

# Download files in parallel using GNU Parallel
for url in "${download_list[@]}"; do
    echo "$url"
done | parallel -j 4 download_file