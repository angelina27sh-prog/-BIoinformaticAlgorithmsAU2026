from collections import Counter

try:
    from HW1.neighbors import hamming_distance, neighbors
    from HW1.reverse_complement import reverse_complement
except ImportError:
    from neighbors import hamming_distance, neighbors
    from reverse_complement import reverse_complement


def frequent_words_with_mismatches_and_reverse_complements(
    text: str,
    k: int,
    d: int,
) -> set[str]:
    if k <= 0 or k > len(text) or d < 0:
        return set()

    counts: Counter[str] = Counter()

    for i in range(len(text) - k + 1):
        kmer = text[i : i + k]
        all_neighbors = neighbors(kmer, d) | neighbors(reverse_complement(kmer), d)
        for pattern in all_neighbors:
            if hamming_distance(pattern, pattern) == 0:
                counts[pattern] += 1

    if not counts:
        return set()

    max_count = max(counts.values())
    return {pattern for pattern, count in counts.items() if count == max_count}