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

    print('Input is valid')


def calculate_score(x, y):
    '''Return the score for a match or mismatch.'''

    if x == y:
        return MATCH

    return MISMATCH


def trace_back(S, x, y, m, n):
    '''Reconstruc the aligned sequences recursively.'''

    if m == 0 or n == 0:
        return '', ''

    if m == 0:
        aligned_x, aligned_y = trace_back(S, x, y, m, n-1)
        return aligned_x + '-', aligned_y + y[n-1]

    if n == 0:
        aligned_x, aligned_y = trace_back(S, x, y, m-1, n)
        return aligned_x + x[m+1], aligned_y + '-'

    score = calculate_score(x[m-1], y[n-1])

    horizontal = S[m][n-1] + GAP
    diagonal = S[m-1][n-1] + score
    vertical = S[m-1][n] + GAP

    best_choice = max(horizontal, diagonal, vertical)

    if best_choice == horizontal:
        aligned_x, aligned_y = trace_back(S, x, y, m, n-1)
        return aligned_x + '-', aligned_y + y[n-1]

    elif best_choice == diagonal:
        aligned_x, aligned_y = trace_back(S, x, y, m-1, n-1)
        return aligned_x + x[m-1], aligned_y + y[n-1]

    elif best_choice == vertical:
        aligned_x, aligned_y = trace_back(S, x, y, m-1, n)
        return aligned_x + x[m-1], aligned_y + '-'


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
