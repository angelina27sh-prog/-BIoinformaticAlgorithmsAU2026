def reverse_complement(pattern: str) -> str:
    complement_map = {
        'A': 'T',
        'T': 'A',
        'C': 'G',
        'G': 'C',
    }
    comp_string = "".join(complement_map[base] for base in pattern)
    return comp_string[::-1]