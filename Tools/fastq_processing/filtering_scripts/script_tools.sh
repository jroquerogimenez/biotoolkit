
# Function to check the FASTQ file format and extension
check_fastq_format() {
    local fastq_file=$1

    # Check if the file has the correct extension
    if [[ ! "$fastq_file" =~ \.fastq(\.gz)?$ ]]; then
        echo "Error: File does not have a .fastq or .fastq.gz extension." >&2
        exit 1
    fi

    # Check the first four lines of the file
    local first_lines
    if [[ "$fastq_file" == *.gz ]]; then
        first_lines=$(zcat "$fastq_file" | head -4)
    else
        first_lines=$(head -4 "$fastq_file")
    fi

    # Check if the file is not empty and has at least four lines
    local line_count=$(echo "$first_lines" | wc -l)
    if [[ "$line_count" -lt 4 ]]; then
        echo "Error: FASTQ file has less than four lines." >&2
        exit 1
    fi

    # Check if the first line starts with '@'
    if [[ "$line_count" -ge 1 ]]; then
        local first_char
        if [[ "$fastq_file" == *.gz ]]; then
            first_char=$(zcat "$fastq_file" | head -1 | cut -c1)
        else
            first_char=$(head -1 "$fastq_file" | cut -c1)
        fi

        if [[ "$first_char" != "@" ]]; then
            echo "Error: FASTQ file does not start with '@'." >&2
            exit 1
        fi
    fi
}

# Function to check file existence and compression consistency
check_paired_files() {
    local file1="$1"
    local file2="$2"

    # Check if both files exist
    if [[ ! -f "$file1" ]] || [[ ! -f "$file2" ]]; then
        echo "Error: One or both files do not exist." >&2
        exit 1
    fi

    check_fastq_format $file1
    check_fastq_format $file2

    # Check if both files are either compressed or uncompressed
    if [[ "${file1: -3}" == ".gz" ]] && [[ "${file2: -3}" != ".gz" ]]; then
        echo "Error: Files are not both compressed or uncompressed." >&2
        exit 1
    elif [[ "${file1: -3}" != ".gz" ]] && [[ "${file2: -3}" == ".gz" ]]; then
        echo "Error: Files are not both compressed or uncompressed." >&2
        exit 1
    fi
}

# Function to determine the name of the paired file
get_paired_filename() {
    local file=$1
    local extension=""
    local base_name=""
    local dirname_file=""

    absolute_path=$(realpath "$file")

    if [[ $absolute_path == *_1* ]]; then
        pair_absolute_path="${absolute_path/_1/_2}"
    elif [[ $absolute_path == *_2* ]]; then
        pair_absolute_path="${absolute_path/_2/_1}"
    else
        echo "The paired FASTQ file $absolute_path does not conform to _1 / _2 naming for paired FASTQ files." >&2
        exit 1
    fi
}

# Revised function to find FASTQ file pairs without repetitions
find_fastq_pairs() {
    local pattern="$1"
    declare -A seen  # Associative array to track seen files

    for file in $pattern*.fastq.gz; do
        if [[ ! ${seen["$file"]} ]]; then
            local pair=$(get_paired_filename "$file")
            if [[ -f "$pair" ]] && [[ ! ${seen["$pair"]} ]]; then
                # Mark both files as seen
                seen["$file"]=1
                seen["$pair"]=1
                # Output the pair
                echo "$file $pair"
            fi
        fi
    done
}


