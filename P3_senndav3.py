"""P3: Calculate a matrix of pairwise Jukes-Cantor distances."""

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
