"""
贝能达医养康研究院 (Beinengda Institute of Medicine, Health & Wellness)
Direction C: Pepsin-Resistant Directed Mutator & NSGA-II Multi-Objective
Pareto Optimizer for Gastric Acid-Stable Anti-H. pylori AMPs.
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .features import (
    PEPSIN_SUSCEPTIBLE,
    PeptideProfile,
    compute_peptide_profile,
    validate_sequence,
)

# Synthesis-friendly, non-oxidizable, gastric-tuned alphabet (excludes C, M)
PEPSIN_SAFE_HYDROPHOBIC = ("I", "V", "A")
CATIONIC_POOL = ("K", "R", "H")
POLAR_HELIX_POOL = ("Q", "S", "T", "G", "A")
ALLOWED_MUTATION_POOL = tuple("ADEGHIKNPQRSTV")


@dataclass
class CandidatePeptide:
    sequence: str
    origin: str
    profile: PeptideProfile
    objectives: Tuple[float, float, float, float]  # (activity, pepsin_res, safety, probiotic_sparing)
    pareto_rank: int = 0
    crowding_distance: float = 0.0
    composite_score: float = 0.0


def pepsin_directed_mutate(
    sequence: str,
    rng: random.Random,
    min_len: int = 12,
    max_len: int = 25,
    pepsin_directed_prob: float = 0.65,
) -> str:
    """
    Mutate a peptide sequence with high priority on eliminating gastric Pepsin
    cleavage sites (F/W/Y/L -> I/V/A) and introducing His-based gastric pH switches.
    """
    seq_list = list(validate_sequence(sequence))
    n = len(seq_list)

    # 1. Remove synthesis-unfriendly residues (C, M) immediately if present
    for idx, aa in enumerate(seq_list):
        if aa in ("C", "M"):
            seq_list[idx] = rng.choice(PEPSIN_SAFE_HYDROPHOBIC)

    # 2. Directed elimination of Pepsin-susceptible F/W/Y/L sites
    susceptible_indices = [i for i, aa in enumerate(seq_list) if aa in PEPSIN_SUSCEPTIBLE]
    if susceptible_indices and rng.random() < pepsin_directed_prob:
        target_idx = rng.choice(susceptible_indices)
        seq_list[target_idx] = rng.choice(PEPSIN_SAFE_HYDROPHOBIC)
        return "".join(seq_list)

    # 3. Gastric pH-switch / amphipathic tuning mutation
    op = rng.random()
    if op < 0.30:
        # Introduce or tune Histidine for pH 2.0 activation / pH 7.4 attenuation
        candidates = [i for i, aa in enumerate(seq_list) if aa in ("K", "R", "Q", "S", "G", "D", "E")]
        idx = rng.choice(candidates) if candidates else rng.randrange(n)
        seq_list[idx] = "H"
    elif op < 0.65:
        # Conservative amphipathic point mutation
        idx = rng.randrange(n)
        cur = seq_list[idx]
        if cur in ("I", "V", "A", "G"):
            seq_list[idx] = rng.choice(PEPSIN_SAFE_HYDROPHOBIC)
        elif cur in ("K", "R", "H"):
            seq_list[idx] = rng.choice(CATIONIC_POOL)
        else:
            seq_list[idx] = rng.choice(ALLOWED_MUTATION_POOL)
    elif op < 0.82 and n < max_len:
        # Insert a gastric-favorable residue
        pos = rng.randrange(n + 1)
        seq_list.insert(pos, rng.choice(PEPSIN_SAFE_HYDROPHOBIC + CATIONIC_POOL))
    elif op < 0.94 and n > min_len:
        # Delete a residue (preferring pepsin-susceptible or acidic residues)
        del_candidates = [i for i, aa in enumerate(seq_list) if aa in PEPSIN_SUSCEPTIBLE or aa in ("D", "E")]
        idx = rng.choice(del_candidates) if del_candidates else rng.randrange(n)
        seq_list.pop(idx)
    else:
        # Swap two nearby positions to refine alpha-helical hydrophobic moment
        if n >= 3:
            i = rng.randrange(n - 1)
            j = min(n - 1, i + rng.choice((1, 2)))
            seq_list[i], seq_list[j] = seq_list[j], seq_list[i]

    return "".join(seq_list)


def _crossover(seq_a: str, seq_b: str, rng: random.Random, min_len: int, max_len: int) -> str:
    """Single-point crossover constrained to [min_len, max_len]."""
    cut_a = rng.randint(3, max(3, len(seq_a) - 3))
    cut_b = rng.randint(3, max(3, len(seq_b) - 3))
    child = seq_a[:cut_a] + seq_b[cut_b:]
    if len(child) > max_len:
        child = child[:max_len]
    elif len(child) < min_len:
        pad = [rng.choice(PEPSIN_SAFE_HYDROPHOBIC + CATIONIC_POOL) for _ in range(min_len - len(child))]
        child = child + "".join(pad)
    return child


def _dominates(obj_a: Tuple[float, ...], obj_b: Tuple[float, ...]) -> bool:
    """Return True if obj_a Pareto-dominates obj_b (all objectives maximized)."""
    better_or_equal = all(a >= b for a, b in zip(obj_a, obj_b))
    strictly_better = any(a > b for a, b in zip(obj_a, obj_b))
    return better_or_equal and strictly_better


def fast_non_dominated_sort(population: List[CandidatePeptide]) -> List[List[int]]:
    """Standard NSGA-II fast non-dominated sorting."""
    n = len(population)
    domination_counts = [0] * n
    dominated_sets: List[List[int]] = [[] for _ in range(n)]
    fronts: List[List[int]] = [[]]

    for p in range(n):
        for q in range(n):
            if p == q:
                continue
            if _dominates(population[p].objectives, population[q].objectives):
                dominated_sets[p].append(q)
            elif _dominates(population[q].objectives, population[p].objectives):
                domination_counts[p] += 1
        if domination_counts[p] == 0:
            population[p].pareto_rank = 0
            fronts[0].append(p)

    i = 0
    while i < len(fronts) and fronts[i]:
        next_front: List[int] = []
        for p in fronts[i]:
            for q in dominated_sets[p]:
                domination_counts[q] -= 1
                if domination_counts[q] == 0:
                    population[q].pareto_rank = i + 1
                    next_front.append(q)
        i += 1
        if next_front:
            fronts.append(next_front)

    return fronts


def assign_crowding_distance(population: List[CandidatePeptide], front: List[int]) -> None:
    """Compute NSGA-II crowding distance for indices in a single Pareto front."""
    if not front:
        return
    for idx in front:
        population[idx].crowding_distance = 0.0
    if len(front) <= 2:
        for idx in front:
            population[idx].crowding_distance = float("inf")
        return

    num_obj = len(population[front[0]].objectives)
    for m in range(num_obj):
        sorted_front = sorted(front, key=lambda idx: population[idx].objectives[m])
        population[sorted_front[0]].crowding_distance = float("inf")
        population[sorted_front[-1]].crowding_distance = float("inf")
        min_val = population[sorted_front[0]].objectives[m]
        max_val = population[sorted_front[-1]].objectives[m]
        span = max_val - min_val
        if span <= 1e-12:
            continue
        for k in range(1, len(sorted_front) - 1):
            prev_val = population[sorted_front[k - 1]].objectives[m]
            next_val = population[sorted_front[k + 1]].objectives[m]
            population[sorted_front[k]].crowding_distance += (next_val - prev_val) / span


class NSGA2PeptideOptimizer:
    """
    NSGA-II multi-objective evolutionary optimizer for gastric acid-stable,
    pepsin-resistant, low-hemolysis, probiotic-sparing anti-H. pylori AMPs.

    Maximized Objectives:
      0. Anti-H. pylori potency (mechanistic + optional ML surrogate blend)
      1. Gastric Pepsin resistance score (1.0 = zero cleavage sites)
      2. Low-hemolysis safety score (1.0 - hemolysis_risk)
      3. Gut probiotic-sparing selectivity (His-driven pH 2.0/7.4 switch)
    """

    def __init__(
        self,
        seed_peptides: Sequence[Tuple[str, str]],
        population_size: int = 80,
        generations: int = 40,
        min_len: int = 12,
        max_len: int = 25,
        pepsin_directed_prob: float = 0.65,
        crossover_rate: float = 0.60,
        seed: int = 42,
        ml_activity_fn: Optional[Callable[[str], float]] = None,
    ) -> None:
        if not seed_peptides:
            raise ValueError("seed_peptides must contain at least one (name, sequence) tuple.")
        self.seed_peptides = [(name, validate_sequence(seq)) for name, seq in seed_peptides]
        self.population_size = population_size
        self.generations = generations
        self.min_len = min_len
        self.max_len = max_len
        self.pepsin_directed_prob = pepsin_directed_prob
        self.crossover_rate = crossover_rate
        self.rng = random.Random(seed)
        self.ml_activity_fn = ml_activity_fn

    def _evaluate(self, sequence: str, origin: str) -> CandidatePeptide:
        profile = compute_peptide_profile(sequence, amidated=True)
        activity = profile.activity_score
        if self.ml_activity_fn is not None:
            ml_prob = float(self.ml_activity_fn(sequence))
            activity = 0.55 * activity + 0.45 * ml_prob

        safety = max(0.0, 1.0 - profile.hemolysis_risk)
        objectives = (
            round(activity, 4),
            round(profile.pepsin_resistance, 4),
            round(safety, 4),
            round(profile.probiotic_sparing, 4),
        )
        composite = (
            0.32 * objectives[0]
            + 0.30 * objectives[1]
            + 0.22 * objectives[2]
            + 0.16 * objectives[3]
        )
        return CandidatePeptide(
            sequence=sequence,
            origin=origin,
            profile=profile,
            objectives=objectives,
            composite_score=round(composite, 4),
        )

    def _init_population(self) -> List[CandidatePeptide]:
        seen: Dict[str, CandidatePeptide] = {}
        # Seed with directed pepsin-tuned variants of known anti-H. pylori scaffolds
        for name, seq in self.seed_peptides:
            trimmed = seq[: self.max_len]
            if len(trimmed) >= self.min_len and trimmed not in seen:
                seen[trimmed] = self._evaluate(trimmed, origin=f"seed:{name}")

        attempts = 0
        while len(seen) < self.population_size and attempts < self.population_size * 15:
            attempts += 1
            name, base_seq = self.rng.choice(self.seed_peptides)
            mutated = pepsin_directed_mutate(
                base_seq,
                self.rng,
                min_len=self.min_len,
                max_len=self.max_len,
                pepsin_directed_prob=0.80,
            )
            if self.min_len <= len(mutated) <= self.max_len and mutated not in seen:
                seen[mutated] = self._evaluate(mutated, origin=f"mut:{name}")

        return list(seen.values())

    def _tournament_select(self, pop: List[CandidatePeptide]) -> CandidatePeptide:
        a, b = self.rng.sample(pop, 2)
        if a.pareto_rank != b.pareto_rank:
            return a if a.pareto_rank < b.pareto_rank else b
        return a if a.crowding_distance >= b.crowding_distance else b

    def run(self, top_k: int = 20) -> Tuple[List[CandidatePeptide], List[Dict[str, float]]]:
        """Execute NSGA-II evolution and return (top_k unique candidates, generation history)."""
        pop = self._init_population()
        history: List[Dict[str, float]] = []

        for gen in range(self.generations):
            fronts = fast_non_dominated_sort(pop)
            for front in fronts:
                assign_crowding_distance(pop, front)

            # Record generation summary
            best_comp = max(c.composite_score for c in pop)
            mean_pepsin = sum(c.profile.pepsin_resistance for c in pop) / len(pop)
            zero_pepsin_ratio = sum(1 for c in pop if c.profile.pepsin_sites == 0) / len(pop)
            history.append(
                {
                    "generation": float(gen),
                    "best_composite": round(best_comp, 4),
                    "mean_pepsin_resistance": round(mean_pepsin, 4),
                    "zero_pepsin_ratio": round(zero_pepsin_ratio, 4),
                }
            )

            # Generate offspring
            offspring_map: Dict[str, CandidatePeptide] = {c.sequence: c for c in pop}
            attempts = 0
            target_total = len(pop) + self.population_size
            while len(offspring_map) < target_total and attempts < self.population_size * 12:
                attempts += 1
                parent_a = self._tournament_select(pop)
                if self.rng.random() < self.crossover_rate and len(pop) >= 2:
                    parent_b = self._tournament_select(pop)
                    child_seq = _crossover(
                        parent_a.sequence, parent_b.sequence, self.rng, self.min_len, self.max_len
                    )
                    origin = f"xover:{parent_a.origin.split(':')[-1]}+{parent_b.origin.split(':')[-1]}"
                else:
                    child_seq = parent_a.sequence
                    origin = parent_a.origin

                child_seq = pepsin_directed_mutate(
                    child_seq,
                    self.rng,
                    min_len=self.min_len,
                    max_len=self.max_len,
                    pepsin_directed_prob=self.pepsin_directed_prob,
                )
                if self.min_len <= len(child_seq) <= self.max_len and child_seq not in offspring_map:
                    offspring_map[child_seq] = self._evaluate(child_seq, origin=origin)

            combined = list(offspring_map.values())
            combined_fronts = fast_non_dominated_sort(combined)
            next_pop: List[CandidatePeptide] = []
            for front in combined_fronts:
                assign_crowding_distance(combined, front)
                if len(next_pop) + len(front) <= self.population_size:
                    next_pop.extend(combined[idx] for idx in front)
                else:
                    remaining = self.population_size - len(next_pop)
                    sorted_front = sorted(
                        front, key=lambda idx: combined[idx].crowding_distance, reverse=True
                    )
                    next_pop.extend(combined[idx] for idx in sorted_front[:remaining])
                    break
            pop = next_pop

        # Final ranking
        final_fronts = fast_non_dominated_sort(pop)
        for front in final_fronts:
            assign_crowding_distance(pop, front)

        # Exclude unmodified seeds from novel Top-K output unless needed
        seed_seqs = {seq for _, seq in self.seed_peptides}
        novel = [c for c in pop if c.sequence not in seed_seqs]
        ranked = sorted(
            novel if len(novel) >= top_k else pop,
            key=lambda c: (c.pareto_rank, -c.composite_score, c.profile.pepsin_sites),
        )
        return ranked[:top_k], history
