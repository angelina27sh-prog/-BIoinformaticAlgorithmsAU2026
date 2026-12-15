import random


def random_motifs(
    dna: list[str],
    k: int,
    rng: random.Random,
) -> list[str]:
    """Выбераем один случайный k-мер из каждой ДНК-последовательности"""
    motifs = []
    for seq in dna:
        start = rng.randint(0, len(seq) - k)
        motifs.append(seq[start : start + k])
    return motifs


def profile_randomly_generated_kmer(
    text: str,
    k: int,
    profile: dict[str, list[float]],
    rng: random.Random,
) -> str:
    """Выбераем k-мер с вероятностью, пропорциональной его вероятности согласно профилю"""
    kmers = []
    weights = []

    for i in range(len(text) - k + 1):
        kmer = text[i : i + k]
        prob = 1.0
        for j, base in enumerate(kmer):
            prob *= profile[base][j]
        kmers.append(kmer)
        weights.append(prob)

    if sum(weights) == 0:
        return rng.choice(kmers)

    return rng.choices(kmers, weights=weights, k=1)[0]


def gibbs_sampler(
    dna: list[str],
    k: int,
    n_iterations: int,
    rng: random.Random,
) -> list[str]:
    """Выполняем одну траекторию сэмплирования Гиббса и возвраащаем найденные в ней лучшие мотивы"""
    motifs = random_motifs(dna, k, rng)
    best_motifs = motifs.copy()

    def calc_score(motif_list: list[str]) -> int:
        score = 0
        for col in range(k):
            counts = {"A": 0, "C": 0, "G": 0, "T": 0}
            for m in motif_list:
                counts[m[col]] += 1
            best_count = max(counts.values())
            score += len(motif_list) - best_count
        return score

    best_score = calc_score(best_motifs)

    for _ in range(n_iterations):
        i = rng.randrange(len(dna))
        other_motifs = [motifs[idx] for idx in range(len(dna)) if idx != i]

        profile = {"A": [], "C": [], "G": [], "T": []}
        denom = len(other_motifs) + 4
        for col in range(k):
            counts = {"A": 1, "C": 1, "G": 1, "T": 1}
            for m in other_motifs:
                counts[m[col]] += 1
            for base in ("A", "C", "G", "T"):
                profile[base].append(counts[base] / denom)

        motifs[i] = profile_randomly_generated_kmer(dna[i], k, profile, rng)

        current_score = calc_score(motifs)
        if current_score < best_score:
            best_score = current_score
            best_motifs = motifs.copy()

    return best_motifs


def repeated_gibbs_sampler(
    dna: list[str],
    k: int,
    n_iterations: int,
    n_restarts: int,
    seed: int,
) -> tuple[list[str], list[int]]:
    """Запускаем GibbsSampler несколько раз и верните лучшие мотивы, а также все оценки"""
    rng = random.Random(seed)
    scores = []
    best_motifs = []
    best_score = None

    for _ in range(n_restarts):
        candidate = gibbs_sampler(dna, k, n_iterations, rng)

        score = 0
        for col in range(k):
            counts = {"A": 0, "C": 0, "G": 0, "T": 0}
            for m in candidate:
                counts[m[col]] += 1
            score += len(candidate) - max(counts.values())

        scores.append(score)
        if best_score is None or score < best_score:
            best_score = score
            best_motifs = candidate.copy()

    return best_motifs, scores