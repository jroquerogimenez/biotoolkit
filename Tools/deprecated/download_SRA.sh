#!/bin/bash

### Download SRA

# Script that takes as input a text file of the form sra_{my_experiment}.txt
# and does the following:
#  - Prefetches the SRA file if not present in s3 bucket s3://jaimemain/PublicData/{my_experiment}
#  - Processes the .sra files into .fastq files
#  - Uploads everything to s3 for long-term cheaper storage.

# Use case:
# $ ./download_SRA.sh sra_mm9_SC.txt

# Here, sra_mm9_SC.txt is a list of SRA accessions like SRR17793186


# # Function to extract experiment name from the file name
# extract_experiment_name() {
#     local file_name=$1
#     # Extract the part of the filename after 'sra_' and before '.txt'
#     local experiment_name="${file_name#sra_}"
#     experiment_name="${experiment_name%.txt}"
#     echo "$experiment_name"
# }

# Get the path to the SRA list file from the first argument
sra_list_file="$1"

# # Check if the SRA list file argument is provided and has the correct format
# if [[ -z "$sra_list_file" || ! $sra_list_file =~ ^sra_.+\.txt$ ]]; then
#     echo "Usage: $0 sra_list_file"
#     echo "The sra_list_file must be in the format 'sra_{my_experiment_name}.txt'"
#     exit 1
# fi

# Extract experiment name and define the S3 bucket name
# my_experiment_name=$(extract_experiment_name "$(basename "$sra_list_file")")
my_experiment_name="$2"
s3_bucket="jaimemain/PublicData/${my_experiment_name}"

echo "Uploading data to s3 bucket and folder ${s3_bucket}."

# Create a temporary directory for output files
tmp_dir=$(mktemp -d)
trap 'rm -rf "$tmp_dir"' EXIT # Ensure temporary files are cleaned up later

# Function to check if a file exists in S3
file_exists_in_s3() {
    local file_name=$1
    if aws s3 ls "s3://$s3_bucket/$file_name" ; then
        return 0 # File exists
    else
        return 1 # File does not exist
    fi
}

# Function to upload a file to S3
upload_to_s3() {
    local file_path=$1
    local file_name=$(basename "$file_path")
    if aws s3 cp "$file_path" "s3://$s3_bucket/$file_name"; then
        echo "Uploaded $file_name to S3."
        rm "$file_path"
        echo "Deleted local file: $file_name"
    else
        echo "Failed to upload $file_name to S3."
    fi
}

# Function to prefetch SRA files
prefetch_sra() {
    local sra_accessions=("$@")
    for sra_accession in "${sra_accessions[@]}"; do
        local sra_file_name="$sra_accession.sra"
        echo "Prefetching SRA file: $sra_accession"
        if prefetch "$sra_accession"; then
            echo "Prefetched $sra_accession successfully"
            echo "$sra_file_name" > "${tmp_dir}/${sra_accession}.txt"
        else
            echo "Failed to prefetch $sra_accession"
        fi
    done
}

# Function to process each .sra file
process_sra() {
    local sra_file=$1
    local base_name=$(basename "$sra_file" .sra)
    local folder="./${base_name}"

    # Check if corresponding .fastq.gz files already exist in S3
    if file_exists_in_s3 "${base_name}_1.fastq.gz" || file_exists_in_s3 "${base_name}_2.fastq.gz"; then
        echo "Skipping processing for $sra_file as corresponding .fastq.gz files already exist in S3."
        return
    fi

    echo "Processing file: $sra_file"

    # Convert .sra to .fastq and compress it
    fastq-dump --gzip --split-files "${folder}/$sra_file" -O "${folder}"

    # Find all generated .fastq.gz files
    local fastq_files=("${folder}/${base_name}"_*.fastq.gz)
    
    # Count the number of generated .fastq.gz files
    local num_fastq_files=${#fastq_files[@]}
    echo "Number of .fastq.gz files generated: $num_fastq_files"
    
    # Print the names of the generated .fastq.gz files
    echo "Generated .fastq.gz files:"
    for fastq_gz_file in "${fastq_files[@]}"; do
        echo "  - $fastq_gz_file"
    done

    # Upload the .sra file to S3
    upload_to_s3 "${folder}/${sra_file}"

    # Upload all generated .fastq.gz files
    for fastq_gz_file in "${fastq_files[@]}"; do
        upload_to_s3 "$fastq_gz_file"
    done

}


export -f prefetch_sra
export -f process_sra
export -f file_exists_in_s3
export -f upload_to_s3
export s3_bucket
export tmp_dir

# Read the SRA accession numbers and check if they exist in S3
sra_accessions_to_prefetch=()
sra_accessions_not_to_prefetch=()

while read -r sra_accession; do
    if file_exists_in_s3 "$sra_accession.sra"; then
        echo "SRA file $sra_accession.sra already exists in S3, skipping prefetch."
        sra_accessions_not_to_prefetch+=("$sra_accession")
    else
        sra_accessions_to_prefetch+=("$sra_accession")
    fi
done < "$sra_list_file"

echo "There are ${#sra_accessions_to_prefetch[@]} SRA files to be prefetched and ${#sra_accessions_not_to_prefetch[@]} already in s3, that won't be prefetched."
if [ ${#sra_accessions_to_prefetch[@]} -eq 0 ]; then
    echo "There are no SRA accessions to prefetch."
    exit 0
else
    echo "List of SRA files to be prefetched: ${sra_accessions_to_prefetch[@]}"
fi

# Prefetch SRA files that are not in S3
echo "${sra_accessions_to_prefetch[@]}" | tr ' ' '\n' | parallel -j 8 --line-buffer prefetch_sra

# Create list of files successfully prefetched and ready to process.
# If all works properly, this should be the same list as sra_accessions_to_prefetch
sra_files_to_process=()
for file in "${tmp_dir}"/*.txt; do
    if [[ -f "$file" ]]; then
        sra_files_to_process+=("$(<"$file")")
    fi
done

echo "There are ${#sra_files_to_process[@]} SRA files to be processed."
if [ ${#sra_files_to_process[@]} -eq 0 ]; then
    echo "There are no SRA files to process."
    exit 0
else
    echo "List of SRA files to be processed: ${sra_files_to_process[@]}"
fi


# Run process_sra for each downloaded .sra file in parallel
echo "${sra_files_to_process[@]}" | tr ' ' '\n' | parallel -j 8 --line-buffer process_sra
