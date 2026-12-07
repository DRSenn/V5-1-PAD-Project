"""P1: Parse a sequence file into (label, sequence) pairs."""

# Chat-bot disclosure (course rule: queries must be logged as comments).
# Tool: Claude (Claude Code, model Claude Fable 5.1). Date: 5 Dec 2026.
# Query 1: "Could you please go through the P1 - P4 scripts in the
#   V5-1-PAD-Project folder and check if they fulfill the projects requirements
#   and if they align with the methods tought in the module?"
# Query 2: "Please assess the scripts P1_senndav3 and P4_senndav3 determine how
#   they could be best split into helper functions without unnecessary addition
#   of complexity. Please log the prompt in the scripts."
# Outcome: a review, then (on request) the split of the original single
#   function into the helper functions below. The logic is unchanged; the
#   original code was written by the authors.

import os

MALFORMED_INPUT = "malformed input"


def ParseSeqFile(file_path):
    """Read sequence records and return (label, sequence) tuples."""
    if not isinstance(file_path, (str, os.PathLike)):
        raise ValueError(MALFORMED_INPUT)

    records = []

    try:
        with open(file_path) as sequence_file:
            for line in sequence_file:
                if line.strip() == "":
                    continue

                records.append(parse_record(line))

    except UnicodeDecodeError:
        raise ValueError(MALFORMED_INPUT)

    return records


def parse_record(line):
    """Turn one non-empty data line into a (label, sequence) tuple.

    Raises ValueError("malformed input") if the line does not start with '>',
    has no sequence, or contains characters other than A, C, G, T.
    """
    if not line.startswith(">"):
        raise ValueError(MALFORMED_INPUT)

    fields = line[1:].split()
    if len(fields) < 2:
        raise ValueError(MALFORMED_INPUT)

    label = fields[0]
    sequence = "".join(fields[1:]).upper()

    if any(base not in "ACGT" for base in sequence):
        raise ValueError(MALFORMED_INPUT)

    return label, sequence
