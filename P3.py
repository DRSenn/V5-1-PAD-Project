"""P3: Calculate a matrix of pairwise Jukes-Cantor distances."""

# AI use (queries logged as required by the project rules)
# - Claude, 5 Dec 2026: "Please assess the scripts P1_senndav3 - P4_senndav3
#   determine how they could be best split into helper functions ..."
#   -> p_distance and jukes_cantor_distance split off; logic unchanged.
# - Claude: "How could the maintanability of the scripts be improved? ..."
#   -> MALFORMED_INPUT, GAP and SATURATED_DISTANCE defined once at the top.
# - Claude: "...determine more edge cases that should be tested for the
#   function ComputeDistMatrix..." -> True/False rejected as indices.
# - ChatGPT (Summary): "Review the scripts and suggest improvements.", then
#   Claude: "What are the minimal changes which we still should implement?"
#   -> validation moved into its own functions validate_alignments and
#   count_sequences; logic unchanged.
# Claude was also used to explain and test the code; those queries did not
# change it.

import math

MALFORMED_INPUT = "malformed input"
GAP = "-"
SATURATED_DISTANCE = 30.0


def ComputeDistMatrix(alignments):
    """Calculate the symmetric distance matrix from pairwise alignments."""
    validate_alignments(alignments)
    number_of_sequences = count_sequences(alignments)

    distances = [[0.0] * number_of_sequences
                 for _ in range(number_of_sequences)]

    for (i, j), (first, second) in alignments.items():
        p = p_distance(first, second)
        distance = jukes_cantor_distance(p)
        distances[i][j] = distance
        distances[j][i] = distance

    return distances


def validate_alignments(alignments):
    """Raise ValueError("malformed input") unless alignments has the P2 format."""
    if not isinstance(alignments, dict):
        raise ValueError(MALFORMED_INPUT)

    for key, alignment in alignments.items():
        if not (isinstance(key, tuple) and len(key) == 2):
            raise ValueError(MALFORMED_INPUT)

        i, j = key
        # bool is a subclass of int, so True/False must be excluded explicitly
        if (not isinstance(i, int) or isinstance(i, bool) or i < 0 or
                not isinstance(j, int) or isinstance(j, bool) or j <= i):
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


def count_sequences(alignments):
    """Return the number of sequences; raise ValueError if a pair is missing."""
    if len(alignments) == 0:
        # {} comes from a single sequence (P2 has no pairs to align)
        return 1

    number_of_sequences = max(j for i, j in alignments) + 1
    expected_pairs = number_of_sequences * (number_of_sequences - 1) // 2
    if len(alignments) != expected_pairs:
        raise ValueError(MALFORMED_INPUT)

    return number_of_sequences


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
