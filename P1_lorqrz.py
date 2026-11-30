def ParseSeqFile(filename):
    """Read and validate a file with nucleotide sequences."""
    valid_sequences = []

    with open(filename, 'r', encoding='utf-8') as data:

        for line in data:      
            if not (line.startswith('>') or line == '\n'):
                raise ValueError('malformed input')
            else:
                valid_sequences.append(line)

    raw_sequences = []

    for line in valid_sequences:
        if line.startswith('>'):
            raw_sequences.append(line[1:])

    sequences = []

    for line in raw_sequences:
        parts = line.split()
        if len(parts) < 2:
            raise ValueError('malformed input')
        else:
            label = parts[0]
            nucleotide_sequence = ''.join(parts[1:])

        for nucleotide in nucleotide_sequence:
            if nucleotide.upper() not in 'ACGT':
                raise ValueError('malformed input')
        
        sequences.append((label,nucleotide_sequence))

    return sequences

print(ParseSeqFile('sequences.txt'))