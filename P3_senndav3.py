"""P3: Calculate a matrix of pairwise Jukes-Cantor distances."""

# Chat-bot disclosure (course rule: queries must be logged as comments).
# Tool: Claude (Claude Code, model Claude Fable 5.1). Date: 5 Dec 2026.
# Query 1: "Please assess the scripts P1_senndav3 and P4_senndav3 determine how
#   they could be best split into helper functions without unnecessary addition
#   of complexity. Please log the prompt in the scripts."
# Query 2: "How could the maintanability of the scripts be improved? Which variables could be renamed to improve clarity, consistency and could be defined once at the beginning?"
# Outcome: MALFORMED_INPUT, GAP, NUCLEOTIDES, MATCH_SCORES and SATURATED_DISTANCE were defined once at the beginning of the script.
# # Query 2: "Please assess the scripts and determine how they could be best split into
#              helper functions without unnecessary addition of complexity.
#               Please log the prompt in the scripts."
# Outcome: Split of the original single prototype function into the helper functions below.
#  The logic is unchanged.
# Query 2: "Please assess the script P3_senndav3 and determine more edge cases that should be tested for the function ComputeDistMatrix. Please log the prompt in the script."
#   Outcome: isinstance(j, bool) was added to the input validation for the function ComputeDistMatrix to prevent True/False being accepted as int. The logic is unchanged; the original code was written by the authors.)
# 

import math

MALFORMED_INPUT = "malformed input"
GAP = "-"
SATURATED_DISTANCE = 30.0


def ComputeDistMatrix(alignments):
    """Calculate the symmetric distance matrix from pairwise alignments."""
    if not isinstance(alignments, dict):
        raise ValueError(MALFORMED_INPUT)

    for key, alignment in alignments.items():
        if not (isinstance(key, tuple) and len(key) == 2):
            raise ValueError(MALFORMED_INPUT)

        i, j = key
        if (not isinstance(i, int) or isinstance(i, bool) or i < 0 or
                not isinstance(j, int) or isinstance(j, bool) or j <= i): # isinstance(j, bool) is to prevent True/False being accepted as int
            raise ValueError(MALFORMED_INPUT)

        if not (isinstance(alignment, tuple) and len(alignment) == 2):
            raise ValueError(MALFORMED_INPUT)

        first, second = alignment
        if not isinstance(first, str) or not isinstance(second, str):
            raise ValueError(MALFORMED_INPUT)
        if len(first) != len(second):
            raise ValueError(MALFORMED_INPUT)

        for character in (first + second).upper():
            if character not in "ACGT-":
                raise ValueError(MALFORMED_INPUT)

    if len(alignments) == 0:
        number_of_sequences = 1
    else:
        number_of_sequences = max(j for i, j in alignments) + 1
        expected_pairs = number_of_sequences * (number_of_sequences - 1) // 2
        if len(alignments) != expected_pairs:
            raise ValueError(MALFORMED_INPUT)

    distances = [[0.0] * number_of_sequences
                 for _ in range(number_of_sequences)]

    for (i, j), (first, second) in alignments.items():
        p = p_distance(first, second)
        distance = jukes_cantor_distance(p)
        distances[i][j] = distance
        distances[j][i] = distance

    return distances


def p_distance(first, second):
    """Calculate the proportion of differing sites, ignoring gap columns."""
    compared = 0
    differences = 0

    for a, b in zip(first.upper(), second.upper()):
        if a == GAP or b == GAP:
            continue
        compared += 1
        if a != b:
            differences += 1

    if compared == 0:
        return None

    return differences / compared


def jukes_cantor_distance(p):
    """Convert p-distance into a Jukes-Cantor evolutionary distance."""
    if p is None or p >= 0.75:
        return SATURATED_DISTANCE

    return -0.75 * math.log(1 - (4 / 3) * p)
