from __future__ import annotations

import sys

CANONICAL_PAIRS = {
    ("A", "U"),
    ("U", "A"),
    ("G", "C"),
    ("C", "G"),
}
MIN_HAIRPIN_LOOP = 3


def is_canonical_pair(base1: str, base2: str) -> bool:
    return (base1.upper(), base2.upper()) in CANONICAL_PAIRS


def build_nussinov_table(seq: str) -> list[list[int]]:
    rna = seq.strip().upper()
    n = len(rna)
    dp = [[0] * n for _ in range(n)]

    min_span = MIN_HAIRPIN_LOOP + 1

    for span in range(min_span, n):
        for i in range(n - span):
            j = i + span
            best = max(dp[i + 1][j], dp[i][j - 1])

            if is_canonical_pair(rna[i], rna[j]):
                best = max(best, dp[i + 1][j - 1] + 1)

            for k in range(i + 1, j):
                split_score = dp[i][k] + dp[k + 1][j]
                if split_score > best:
                    best = split_score

            dp[i][j] = best

    return dp


def traceback_pairs(seq: str, dp: list[list[int]], i: int, j: int, pairs: list[tuple[int, int]]) -> None:
    rna = seq.strip().upper()
    min_span = MIN_HAIRPIN_LOOP + 1

    if i >= j or (j - i) < min_span:
        return

    if is_canonical_pair(rna[i], rna[j]) and dp[i][j] == dp[i + 1][j - 1] + 1:
        pairs.append((i + 1, j + 1))
        traceback_pairs(seq, dp, i + 1, j - 1, pairs)
        return

    if dp[i][j] == dp[i + 1][j]:
        traceback_pairs(seq, dp, i + 1, j, pairs)
        return

    if dp[i][j] == dp[i][j - 1]:
        traceback_pairs(seq, dp, i, j - 1, pairs)
        return

    for k in range(i + 1, j):
        if dp[i][j] == dp[i][k] + dp[k + 1][j]:
            traceback_pairs(seq, dp, i, k, pairs)
            traceback_pairs(seq, dp, k + 1, j, pairs)
            return


def predict_secondary_structure(seq: str) -> list[tuple[int, int]]:
    rna = seq.strip().upper()
    if not rna:
        return []
    dp = build_nussinov_table(rna)
    pairs: list[tuple[int, int]] = []
    traceback_pairs(rna, dp, 0, len(rna) - 1, pairs)
    return pairs


def format_pairs(pairs: list[tuple[int, int]]) -> str:
    return " ".join(f"{left} {right}" for left, right in pairs)


def nussinov_fold(seq: str) -> str:
    return format_pairs(predict_secondary_structure(seq))

def main() -> None:
    seq = sys.stdin.read().strip()
    print(nussinov_fold(seq))


if __name__ == "__main__":
    main()