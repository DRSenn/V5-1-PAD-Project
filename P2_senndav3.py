"""P2: Pairwise global alignment using dynamic programming."""

MALFORMED_INPUT = "malformed input"
NUCLEOTIDES = "ACGT"
GAP = "-"

MATCH_SCORE = 5
MISMATCH_SCORE = -2
GAP_PENALTY = -6


def AlignByDP(sequences):
    """Align every pair of sequences and return the alignments in a dictionary."""
    if not isinstance(sequences, list):
        raise ValueError(MALFORMED_INPUT)

    for record in sequences:
        if not (isinstance(record, tuple) and len(record) == 2):
            raise ValueError(MALFORMED_INPUT)

        label, sequence = record
        if not isinstance(label, str) or not isinstance(sequence, str):
            raise ValueError(MALFORMED_INPUT)

        for base in sequence.upper():
            if base not in NUCLEOTIDES:
                raise ValueError(MALFORMED_INPUT)

    sequences = [sequence.upper() for label, sequence in sequences]
    alignments = {}

    for i in range(len(sequences)):
        for j in range(i + 1, len(sequences)):
            x = sequences[i]
            y = sequences[j]
            score = fill_score_matrix(x, y)
            alignments[(i, j)] = trace_back(score, x, y)

    return alignments


def fill_score_matrix(x, y):
    """Build the dynamic programming score matrix."""
    rows = len(x) + 1
    columns = len(y) + 1
    score = [[0] * columns for _ in range(rows)]

    for i in range(1, rows):
        score[i][0] = i * GAP_PENALTY
    for j in range(1, columns):
        score[0][j] = j * GAP_PENALTY

    for i in range(1, rows):
        for j in range(1, columns):
            if x[i - 1] == y[j - 1]:
                substitution = MATCH_SCORE
            else:
                substitution = MISMATCH_SCORE

            score[i][j] = max(
                score[i - 1][j - 1] + substitution,
                score[i - 1][j] + GAP_PENALTY,
                score[i][j - 1] + GAP_PENALTY
            )

    return score


def trace_back(score, x, y):
    """Reconstruct an optimal alignment from the score matrix."""
    aligned_x = []
    aligned_y = []
    i = len(x)
    j = len(y)

    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if x[i - 1] == y[j - 1]:
                substitution = MATCH_SCORE
            else:
                substitution = MISMATCH_SCORE
        else:
            substitution = None

        if (i > 0 and j > 0 and
                score[i][j] == score[i - 1][j - 1] + substitution):
            aligned_x.append(x[i - 1])
            aligned_y.append(y[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and score[i][j] == score[i - 1][j] + GAP_PENALTY:
            aligned_x.append(x[i - 1])
            aligned_y.append(GAP)
            i -= 1
        else:
            aligned_x.append(GAP)
            aligned_y.append(y[j - 1])
            j -= 1

    return ("".join(reversed(aligned_x)), "".join(reversed(aligned_y)))
