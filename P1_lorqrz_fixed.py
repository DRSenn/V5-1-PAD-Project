# ChatGPT query:
# How can I improve my ParseSeqFile implementation?

# ---------------------------------------------------------------------------
# Copy of P1_lorqrz.py with one change, marked "CHANGE 1" below.
#
# Chat-bot disclosure (course rule: queries must be logged as comments).
# Tool: Claude (Claude Code, model Claude Fable 5.1). Date: 14 Dec 2026.
# Query: "Check the scripts P1_lorqrz, P2_lorqrz, P3_senndav3 and
#   P4_senndav3 and test if these scripts together would fulfill the project
#   expectations and work together?" followed by "What would be the smallest
#   changes required to P1_lorqrz and P2_lorqrz in order to make the pipeline
#   work consistently?"
# Outcome: the review found that lower case letters (allowed by the
#   assignment) were passed through unchanged, while P2 compares characters
#   case-sensitively, so 'a' against 'A' counted as a mismatch.
#
# CHANGE 1: the sequence is upper-cased before it is returned, so every
#   later module sees one consistent alphabet. The label keeps its case.
# ---------------------------------------------------------------------------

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
    # CHANGE 1: was   nucleotide_sequence = ''.join(parts[1:])
    nucleotide_sequence = ''.join(parts[1:]).upper()

    for nucleotide in nucleotide_sequence:
        if nucleotide not in 'ACGT':
            raise ValueError('malformed input')

    return (label, nucleotide_sequence)
