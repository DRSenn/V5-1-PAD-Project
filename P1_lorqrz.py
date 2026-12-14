# ChatGPT query:
# How can I improve my ParseSeqFile implementation?

def ParseSeqFile(filename):
    """Read and parse a file with nucleotide sequences."""

    sequences = []

    with open(filename, 'r', encoding='utf-8') as data:

        for line in data:

            if line != '\n':
                valid_sequence = parse_line(line)
                sequences.append(valid_sequence)

    return sequences


def parse_line(line):
    '''Validate and parse an individual nucleotide sequence line.'''
    if not (line.startswith('>')):
        raise ValueError('malformed input')

    line = line[1:]
    parts = line.split()

    if len(parts) < 2:
        raise ValueError('malformed input')

    label = parts[0]
    nucleotide_sequence = ''.join(parts[1:])

    for nucleotide in nucleotide_sequence:
        if nucleotide.upper() not in 'ACGT':
            raise ValueError('malformed input')

    return (label, nucleotide_sequence)
