"""P4: Cluster sequences using WPGMA."""

# Chat-bot disclosure (course rule: queries must be logged as comments).
# Tool: Claude (Claude Code, model Claude Fable 5.1). Date: 5 Dec 2026.
# Query 1: "Please assess the scripts P1_senndav3 - P4_senndav3 determine how
#           they could be best split into helper functions without unnecessary addition
#           of complexity. Please log the prompt in the scripts."
# Outcome: a review, then (on request) the split of the original single
#          function into the helper functions below. The logic is unchanged; the
#          original code was written by the authors.
# Query 2: "How could the maintanability of the scripts be improved? Which variables could be 
#           renamed to improve clarity, consistency and could be defined once at the beginning?"
# Outcome: MALFORMED_INPUT, GAP, NUCLEOTIDES, MATCH_SCORES and SATURATED_DISTANCE were defined
#          once at the beginning of the script.
# Query 3: "Please assess the validate_inputs function and determine more edge cases that should
#           be tested for the function Cluster. Please log the prompt in the script."
# Outcome: isinstance(j, bool) was added to the input validation to prevent True/False from being
#          accepted as integers.
#          math.isclose was used to compare floating point numbers instead of == to avoid false
#          negatives due to rounding errors.
#          Section which checks for 0 on the diagonal was added to the input validation to ensure
#          that the distance matrix is valid.
#          math.isfinite was used to check for NaN and infinity values in the distance matrix.


import math

MALFORMED_INPUT = "malformed input"


def Cluster(distance_matrix, labels):
    """Cluster the sequences with WPGMA and return the tree as nested parentheses."""
    validate_inputs(distance_matrix, labels)

    distances = build_distance_table(distance_matrix)
    trees = dict(enumerate(labels))

    while len(trees) > 1:
        first, second = closest_pair(distances)
        merge_clusters(distances, first, second)
        trees[first] = "(" + trees[first] + "," + trees.pop(second) + ")"

    return list(trees.values())[0]


def validate_inputs(distance_matrix, labels):
    """Raise ValueError("malformed input") unless the arguments are valid.

    Valid means: a list of non-empty label strings and a square list of lists
    of finite, non-negative numbers of the same size, symmetric, with zeros
    on the diagonal.
    """
    if not isinstance(labels, list) or len(labels) == 0:
        raise ValueError(MALFORMED_INPUT)

    for label in labels:
        if not isinstance(label, str) or label == "":
            raise ValueError(MALFORMED_INPUT)

    if not isinstance(distance_matrix, list):
        raise ValueError(MALFORMED_INPUT)

    n = len(distance_matrix)
    if n != len(labels):
        raise ValueError(MALFORMED_INPUT)

    for row in distance_matrix:
        if not isinstance(row, list) or len(row) != n:
            raise ValueError(MALFORMED_INPUT)

        for value in row:
            if (isinstance(value, bool) or
                    not isinstance(value, (int, float)) or
                    not math.isfinite(value) or value < 0):
                raise ValueError(MALFORMED_INPUT)

    for i in range(n):
        if not math.isclose(distance_matrix[i][i], 0,
                            rel_tol=1e-9, abs_tol=1e-12):
            raise ValueError(MALFORMED_INPUT)

        for j in range(i + 1, n):
            if not math.isclose(distance_matrix[i][j], distance_matrix[j][i],
                                rel_tol=1e-9, abs_tol=1e-12):
                raise ValueError(MALFORMED_INPUT)


def build_distance_table(distance_matrix):
    """Copy the matrix into a dict of dicts, distances[i][j], without the diagonal."""
    n = len(distance_matrix)
    distances = {}

    for i in range(n):
        distances[i] = {}
        for j in range(n):
            if i != j:
                distances[i][j] = distance_matrix[i][j]

    return distances


def closest_pair(distances):
    """Return the pair (i, j) with i < j that currently has the smallest distance."""
    best_pair = None
    smallest_distance = math.inf

    for i in distances:
        for j in distances[i]:
            if i < j and distances[i][j] < smallest_distance:
                smallest_distance = distances[i][j]
                best_pair = (i, j)

    return best_pair


def merge_clusters(distances, first, second):
    """Merge cluster `second` into cluster `first` (WPGMA step).

    The distance from the merged cluster to every other cluster is the mean
    of the two old distances. Modifies `distances` in place.
    """
    second_row = distances.pop(second)
    first_row = distances[first]

    del first_row[second]

    for other in first_row:
        new_distance = (first_row[other] + second_row[other]) / 2
        first_row[other] = new_distance
        distances[other][first] = new_distance
        del distances[other][second]
