#!/bin/bash


# Script that extracts (sample,anchor,target,count) entries
# from a folder containing consecutive .satc files
# obtained from a SPLASH run. Need to provide a list of anchors and
# the sample_id to sample_name mappings.


# Usage example: ./satc_dump_folder.sh --satc_folder /path/to/folder --anchor_file anchor_file.txt [--sample_name_to_id sample_name_to_id.txt] [--output_filename output_file.txt]


# Default values
output_filename="output_satc_dump.txt"
sample_name_to_id="sample_name_to_id.mapping.txt"  # Default value for sample_name_to_id

# Display help message
display_help() {
    (
    echo "Usage: $0 --satc_folder PATH --anchor_file FILE [--sample_name_to_id FILE] [--output_filename FILE]"
    echo
    echo "This script processes a specified folder to find files ending in .satc,"
    echo "checks if their names are in the form bin{number}.satc with consecutive integer numbers,"
    echo "and executes the satc_dump command with these files."
    echo
    echo "   --satc_folder PATH      Specify the folder to process (mandatory)."
    echo "   --anchor_file FILE      Specify the anchor list file for satc_dump (mandatory)."
    echo "   --sample_name_to_id FILE Specify the sample names file for satc_dump (default: sample_name_to_id.mapping.txt)."
    echo "   --output_filename FILE  Specify the output file name for satc_dump (default: output_satc_dump.txt)."
    echo "   --help                  Display this help and exit."
    echo
    ) >&2
}

# Parse arguments
while [[ $# -gt 0 ]]; do
    key="$1"
    case $key in
        --satc_folder)
        satc_folder="$2"
        shift # past argument
        shift # past value
        ;;
        --anchor_file)
        anchor_file="$2"
        shift # past argument
        shift # past value
        ;;
        --sample_name_to_id)
        sample_name_to_id="$2"
        shift # past argument
        shift # past value
        ;;
        --output_filename)
        output_filename="$2"
        shift # past argument
        shift # past value
        ;;
        --help)
        display_help
        exit 1
        ;;
        *)    # unknown option
        echo "Error: Unknown option: $1"
        display_help
        exit 1
        ;;
    esac
done

# Validate mandatory arguments and the existence of default sample_name_to_id file
if [[ -z "$satc_folder" ]] || [[ -z "$anchor_file" ]]; then
    echo "Error: Both --satc_folder and --anchor_file arguments are required." >&2
    display_help
    exit 1
fi

if [[ ! -f "$sample_name_to_id" ]]; then
    echo "Error: The sample names file '$sample_name_to_id' does not exist." >&2
    exit 1
fi

short_hash=$(head -c 4 /dev/urandom | od -An -tx1 | tr -d ' \n')
folder_path=$(dirname "$output_filename")
temp_bin_list="${folder_path}/temp_bin_list_$short_hash.txt"

# Function to clean up before exit
cleanup() {
    rm -f $temp_bin_list
}

# Trap EXIT signal to ensure cleanup runs on script exit
trap cleanup EXIT

# Function to check if a number is an integer
is_integer() {
    [[ $1 =~ ^-?[0-9]+$ ]]
}

echo "----------------------------------"
echo "Executing satc_dump_folder script."
echo ""

# Initialize variables
prev_number=-1
consecutive=true
file_paths=()  # Array to store file paths

# Read files into an array and sort them numerically
readarray -t sorted_files < <(find "$satc_folder" -maxdepth 1 -name 'bin*.satc' | sort -V)

# Loop through sorted .satc files
for file in "${sorted_files[@]}"; do
    # Extract the number part from the filename
    number=$(basename "$file" .satc | sed -e 's/bin//')

    # Check if the extracted part is an integer
    if ! is_integer "$number"; then
        echo "Error: Non-integer filename detected: $file" >&2
        exit 1
    fi

    # Check for consecutive numbering
    if (( prev_number != -1 && prev_number + 1 != number )); then
        consecutive=false
        break
    fi
    prev_number=$number

    # Store the file path for later use
    file_paths+=("$(realpath "$file")")
done

# Check if files are found and consecutive
if [ ${#file_paths[@]} -eq 0 ]; then
    echo "Error: No .satc files found in the specified folder." >&2
    exit 1
elif ! $consecutive; then
    echo "Error: Files are not consecutively numbered." >&2
    exit 1
else
    # Write file paths to temporary bin list file
    printf "%s\n" "${file_paths[@]}" > $temp_bin_list
    echo "Absolute paths of .satc files saved in $temp_bin_list"
    # Count number of bins:
    # --n_bins is set to the number of .satc files found
    num_bins=${#file_paths[@]}

    # Construct and execute the satc_dump command
    satc_dump_command="satc_dump \
    --anchor_list $anchor_file \
    --sample_names $sample_name_to_id \
    --n_bins $num_bins \
    $temp_bin_list \
    $output_filename"

    # Display the full command and parameters
    # satc_dump incorrectly sends stdout to stderr. Need to redirect.
    echo "Preparing to execute satc_dump with the following command:"
    echo "$satc_dump_command"
    echo "Parameters:"
    echo "  --anchor_list: $anchor_file"
    echo "  --sample_names: $sample_name_to_id"
    echo "  --n_bins: $num_bins"
    echo "  Input bins:"
    printf "    %s\n" "${file_paths[@]}"
    echo "  Output file: $output_filename"

    echo "Executing command: $satc_dump_command"
    echo ""
    eval "$satc_dump_command 2>&1"

fi

