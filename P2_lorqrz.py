sequences = []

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

alingments = {}

for first_index in range(len(sequences)):
    for second_index in range(first_index + 1, len(sequences)):

        x = sequences[first_index][1]
        y = sequences[second_index][1]


match = 5
mismatch = -2
gap = -6

M = len(x)
N = len(y)