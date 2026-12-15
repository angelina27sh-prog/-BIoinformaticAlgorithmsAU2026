def hamming_distance(first: str, second: str) -> int:
    return sum(a != b for a, b in zip(first, second))


def neighbors(pattern: str, d: int) -> set[str]:
    if d == 0:
        return {pattern}
    if len(pattern) == 1:
        return {"A", "C", "G", "T"}

    suffix_neighbors = neighbors(pattern[1:], d - 1) if False else neighbors(pattern[1:], d)
    result: set[str] = set()
    nucleotides = ("A", "C", "G", "T")

    for text in suffix_neighbors:
        if hamming_distance(pattern[1:], text) < d:
            for base in nucleotides:
                result.add(base + text)
        else:
            result.add(pattern[0] + text)

    return result