# ---------------------------------------------------------------------------
# Copy of P2_lorqrz.py with two changes, marked "CHANGE 1" and "CHANGE 2".
#
# Chat-bot disclosure (course rule: queries must be logged as comments).
# Tool: Claude (Claude Code, model Claude Fable 5.1). Date: 14 Dec 2026.
# Query: "Check the scripts P1_lorqrz, P2_lorqrz, P3_senndav3 and
#   P4_senndav3 and test if these scripts together would fulfill the project
#   expectations and work together?" followed by "What would be the smallest
#   changes required ... to make the pipeline work consistently?" and
#   "How big of a change would the fix of the recursion limit be?"
# Outcome: the review found three problems in trace_back, listed under
#   CHANGE 2. The scoring, the matrix fill and AlignByDP are unchanged.
#
# CHANGE 1: validate_input no longer prints "Input is valid". A library
#   function should not write to the screen.
#
# CHANGE 2: trace_back is now a while loop instead of a recursive function.
#   The walk through the matrix and the tie-breaking order (horizontal,
#   then diagonal, then vertical) are exactly the same. The loop fixes:
#   (a) The old first line  "if m == 0 or n == 0: return '', ''"  stopped as
#       soon as the walk reached the first row OR the first column, so the
#       remaining letters of the other sequence were silently dropped
#       (for example 'A' vs 'GA' returned ('A', 'A') instead of ('-A', 'GA')).
#       The two branches meant to handle those cases were never reached.
#   (b) One of those unreachable branches used  x[m+1]  instead of  x[m-1],
#       which would have raised an IndexError once it became reachable.
#   (c) One recursive call per alignment column hit Python's recursion limit
#       for sequences longer than about 800 nucleotides.
#   The original recursive function is kept in a comment at the end of the
#   file for comparison; delete it before handing in.
# ---------------------------------------------------------------------------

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

    # CHANGE 1: removed   print('Input is valid')


def calculate_score(x, y):
    '''Return the score for a match or mismatch.'''

    if x == y:
        return MATCH

    return MISMATCH


# CHANGE 2: iterative version of trace_back (see header for the reasons).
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

            x = sequences[first_tuple_index][1]
            y = sequences[second_tuple_index][1]

            alignments[(first_tuple_index, second_tuple_index)
                       ] = alignment(x, y)

    return alignments


# ---------------------------------------------------------------------------
# ORIGINAL trace_back from P2_lorqrz.py, for comparison only.
# The lines marked (a) and (b) are the two bugs described under CHANGE 2.
# Delete this block before handing in.
# ---------------------------------------------------------------------------
# def trace_back(S, x, y, m, n):
#     '''Reconstruc the aligned sequences recursively.'''
#
#     if m == 0 or n == 0:                                   # (a) should be "and"
#         return '', ''
#
#     if m == 0:
#         aligned_x, aligned_y = trace_back(S, x, y, m, n-1)
#         return aligned_x + '-', aligned_y + y[n-1]
#
#     if n == 0:
#         aligned_x, aligned_y = trace_back(S, x, y, m-1, n)
#         return aligned_x + x[m+1], aligned_y + '-'          # (b) should be x[m-1]
#
#     score = calculate_score(x[m-1], y[n-1])
#
#     horizontal = S[m][n-1] + GAP
#     diagonal = S[m-1][n-1] + score
#     vertical = S[m-1][n] + GAP
#
#     best_choice = max(horizontal, diagonal, vertical)
#
#     if best_choice == horizontal:
#         aligned_x, aligned_y = trace_back(S, x, y, m, n-1)
#         return aligned_x + '-', aligned_y + y[n-1]
#
#     elif best_choice == diagonal:
#         aligned_x, aligned_y = trace_back(S, x, y, m-1, n-1)
#         return aligned_x + x[m-1], aligned_y + y[n-1]
#
#     elif best_choice == vertical:
#         aligned_x, aligned_y = trace_back(S, x, y, m-1, n)
#         return aligned_x + x[m-1], aligned_y + '-'
