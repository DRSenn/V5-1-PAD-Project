"""P1: Parse a sequence file into (label, sequence) pairs."""

# AI use (queries logged as required by the project rules)
# - ChatGPT, 10 Dec 2026: "How can I improve my ParseSeqFile implementation?"
#    -> validation separated into a helper function.
# - Claude, 14 Dec 2026: "...check the scripts P1_lorqrz, P2_lorqrz, P3_senndav3
#   and P4_senndav3 and test if these scripts together would fulfill the project
#   expectations and work together?" -> sequence upper-cased, because P2 compares
#   characters case-sensitively.
# Claude was also used to explain and test the code; those queries did not change it.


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
    nucleotide_sequence = ''.join(parts[1:]).upper()

    for nucleotide in nucleotide_sequence:
        if nucleotide not in 'ACGT':
            raise ValueError('malformed input')

    return (label, nucleotide_sequence)
