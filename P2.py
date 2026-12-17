"""P2: Align every pair of sequences by dynamic programming."""

# AI use (queries logged as required by the project rules)
# - ChatGPT, 05 Dec 2026 (query summary): "I'm adapting a YouTube tutorial to solve P2,
#   but I'm struggling with the traceback implementation."
#   -> assisted with traceback implementation, indexing and debugging,
#   and provided guidance on other parts of the algorithm.
# - Claude, 14 Dec 2026: "...test if these scripts together would fulfill the
#   project expectations and work together?", "How big of a change would the fix
#   of the recursion limit be?" and "Does the P2 script need the alphabet check?"
#   -> trace_back rewritten as a loop (letters at the matrix border were dropped;
#   recursion limit at about 800 nt), print removed, alphabet check added.
# - ChatGPT, 17 Dec 2026: "<Lorena's prompt>", then Claude: "What are the minimal
#   changes which we still should implement?" -> sequences upper-cased in
#   AlignByDP so that lowercase input is scored correctly.
# Claude was also used to explain and test the code; those queries did not change it.

MATCH = 5
MISMATCH = -2
GAP = -6


def validate_input(sequences):
    '''Validate the input format and raise ValueError if malformed.'''

    if not isinstance(sequences, list):
        raise ValueError('malformed input')

    for sequence in sequences:
        if not isinstance(sequence, tuple):
            raise ValueError('malformed input')
        if len(sequence) != 2:
            raise ValueError('malformed input')

        for element in sequence:
            if not isinstance(element, str):
                raise ValueError('malformed input')

        for nucleotide in sequence[1].upper():
            if nucleotide not in 'ACGT':
                raise ValueError('malformed input')


def calculate_score(x, y):
    '''Return the score for a match or mismatch.'''

    if x == y:
        return MATCH

    return MISMATCH


def trace_back(S, x, y, m, n):
    '''Reconstruct the aligned sequences by walking back through S.'''

    aligned_x = ''
    aligned_y = ''

    # Walk from the bottom-right corner (m, n) to the top-left corner (0, 0).
    # Each step prepends one column to the alignment.
    while m > 0 or n > 0:

        if m == 0:
            # Only letters of y are left: align them against gaps.
            aligned_x = '-' + aligned_x
            aligned_y = y[n-1] + aligned_y
            n -= 1

        elif n == 0:
            # Only letters of x are left: align them against gaps.
            aligned_x = x[m-1] + aligned_x
            aligned_y = '-' + aligned_y
            m -= 1

        else:
            score = calculate_score(x[m-1], y[n-1])

            horizontal = S[m][n-1] + GAP
            diagonal = S[m-1][n-1] + score
            vertical = S[m-1][n] + GAP

            best_choice = max(horizontal, diagonal, vertical)

            if best_choice == horizontal:
                aligned_x = '-' + aligned_x
                aligned_y = y[n-1] + aligned_y
                n -= 1

            elif best_choice == diagonal:
                aligned_x = x[m-1] + aligned_x
                aligned_y = y[n-1] + aligned_y
                m -= 1
                n -= 1

            else:
                aligned_x = x[m-1] + aligned_x
                aligned_y = '-' + aligned_y
                m -= 1

    return aligned_x, aligned_y


def alignment(x, y):
    '''Construct the DP matrix and return the aligned sequences.'''

    m = len(x)
    n = len(y)

    S = [[0 for j in range(n+1)]for i in range(m+1)]

    for i in range(1, m+1):
        S[i][0] = i * GAP

    for j in range(1, n+1):
        S[0][j] = j * GAP

    for i in range(1, m+1):
        for j in range(1, n+1):

            score = calculate_score(x[i-1], y[j-1])

            diagonal = S[i-1][j-1] + score
            vertical = S[i-1][j] + GAP
            horizontal = S[i][j-1] + GAP

            S[i][j] = max(diagonal, vertical, horizontal)

    return trace_back(S, x, y, m, n)


def AlignByDP(sequences):
    '''Align every unique pair of input sequences.'''

    validate_input(sequences)

    alignments = {}

    for first_tuple_index in range(len(sequences)):
        for second_tuple_index in range(first_tuple_index + 1, len(sequences)):

            x = sequences[first_tuple_index][1].upper()
            y = sequences[second_tuple_index][1].upper()

            alignments[(first_tuple_index, second_tuple_index)
                       ] = alignment(x, y)

    return alignments
