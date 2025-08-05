import logging
from typing import List, Tuple

base_logger = logging.getLogger("string_reconstruction")


def remove_hyphens(s: str) -> Tuple[str, List[int]]:
    """
    Removes hyphens from a string and records their positions.

    Args:
        s (str): The input string possibly containing hyphens.

    Returns:
        Tuple[str, List[int]]: A tuple containing the string without hyphens
        and a list of positions where hyphens were.
    """
    positions = [i for i, char in enumerate(s) if char == "-"]
    cleaned_str = s.replace("-", "")
    return cleaned_str, positions


def add_hyphens_back(s: str, positions: List[int]) -> str:
    """
    Adds hyphens back into a string at specified positions.

    Args:
        s (str): The string without hyphens.
        positions (List[int]): The positions where hyphens should be added back.

    Returns:
        str: The string with hyphens added back.
    """
    s_list = list(s)
    for pos in sorted(positions):
        if pos <= len(s_list):
            s_list.insert(pos, "-")
    return "".join(s_list)


def find_overlap(str1: str, str2: str) -> Tuple[int, bool]:
    """
    Find the overlap between two strings where one may be a suffix or
    entirely contained within the other.

    Args:
        str1 (str): The first string.
        str2 (str): The second string.

    Returns:
        Tuple[int, bool]: A tuple containing the length of the overlap and a
        boolean indicating whether the first string should be placed before
        the second string.
    """
    if str1 in str2:
        return len(str2) - len(str1), False
    elif str2 in str1:
        return len(str1) - len(str2), True

    max_overlap = min(len(str1), len(str2))

    for i in range(max_overlap, 0, -1):
        if str1.endswith(str2[:i]):
            return i, True
        if str2.endswith(str1[:i]):
            return i, False

    return 0, True  # No overlap, default to str1 followed by str2


def reconstruct_string(str1: str, str2: str) -> str:
    """
    Reconstruct the original string from two substrings,
    removing any hyphens, and then restoring them in the final string.

    Args:
        str1 (str): The first substring, potentially containing '-'.
        str2 (str): The second substring, potentially containing '-'.

    Returns:
        str: The reconstructed original string with '-' restored.
    """
    # Remove hyphens and store their positions
    cleaned_str1, hyphen_positions1 = remove_hyphens(str1)
    cleaned_str2, hyphen_positions2 = remove_hyphens(str2)

    # Check if one string is entirely contained within the other
    if cleaned_str1 in cleaned_str2:
        # str1 is contained within str2, return str2 with its hyphens
        return add_hyphens_back(cleaned_str2, hyphen_positions2)
    elif cleaned_str2 in cleaned_str1:
        # str2 is contained within str1, return str1 with its hyphens
        return add_hyphens_back(cleaned_str1, hyphen_positions1)

    # Find the overlap between the cleaned strings and determine the order
    overlap_length, str1_first = find_overlap(cleaned_str1, cleaned_str2)

    if str1_first:
        if overlap_length >= len(cleaned_str2):
            # str2 is entirely within str1, return str1
            reconstructed_cleaned = cleaned_str1
            combined_positions = hyphen_positions1
        else:
            # Merge str1 and str2 with overlap
            reconstructed_cleaned = cleaned_str1 + cleaned_str2[overlap_length:]
            adjusted_hyphen_positions2 = [
                pos + len(cleaned_str1) - overlap_length for pos in hyphen_positions2
            ]
            combined_positions = hyphen_positions1 + adjusted_hyphen_positions2
    else:
        if overlap_length >= len(cleaned_str1):
            # str1 is entirely within str2, return str2
            reconstructed_cleaned = cleaned_str2
            combined_positions = hyphen_positions2
        else:
            # Merge str2 and str1 with overlap
            reconstructed_cleaned = cleaned_str2 + cleaned_str1[overlap_length:]
            adjusted_hyphen_positions1 = [
                pos + len(cleaned_str2) - overlap_length for pos in hyphen_positions1
            ]
            combined_positions = hyphen_positions2 + adjusted_hyphen_positions1

    # Add hyphens back to the reconstructed string
    final_string = add_hyphens_back(reconstructed_cleaned, combined_positions)

    return final_string


# Test Cases

tests = [
    # No overlap
    ("abcdef", "ghijkl", "abcdefghijkl"),
    ("ghijkl", "abcdef", "ghijklabcdef"),
    # One contained within the other
    ("abcdef", "cde", "abcdef"),
    ("cde", "abcdef", "abcdef"),
    ("abc-def", "c-d", "abc-def"),
    ("c-d", "abc-def", "abc-def"),
    # Partial overlap
    ("abcdef", "cdefgh", "abcdefgh"),
    ("cdefgh", "abcdef", "abcdefgh"),
    # Overlapping and adding hyphens
    ("abc--def", "defghij", "abc--defghij"),
    ("defghij", "abc--def", "abc--defghij"),
    ("abc--def", "bcdefghij", "abc--defghij"),
    ("bcdefghij", "abc--def", "abc--defghij"),
    ("abc--def", "efghij", "abc--defghij"),
    ("efghij", "abc--def", "abc--defghij"),
    ("abcde", "cde---fghi", "abcde---fghi"),
    ("cde---fghi", "abcde", "abcde---fghi"),
    # The user-provided example
    ("CATGCCTT", "CATGCCTTACATG", "CATGCCTTACATG"),
    ("CATGCCTTACATG", "CATGCCTT", "CATGCCTTACATG"),
    # ("cde---fgh", "abcdefghi", "abcde---fghi"),
]

logger = logging.Logger(name="localLogger", level=40)

# Running the tests
for str1_test, str2_test, expected in tests:
    try:
        result = reconstruct_string(str1_test, str2_test)
    except Exception:
        logger.error(f"Test failed for: reconstruct_string('{str1_test}', '{str2_test}')")

    if expected != result:
        logger.error(f"ERROR - Expected: '{expected}', but got: '{result}'")
        raise ValueError
    else:
        logger.info(
            f"Test passed for: reconstruct_string('{str1_test}', '{str2_test}') = '{result}'"
        )
