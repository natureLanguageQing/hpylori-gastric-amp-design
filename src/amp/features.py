"""
贝能达医养康研究院 (Beinengda Institute of Medicine, Health & Wellness)
Direction C: Gastric-Microenvironment Physicochemical, Pepsin-Cleavage,
Hemolysis & Probiotic-Sparing Feature Engine for 12-25 aa Anti-H. pylori AMPs.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Dict, List, Tuple

import numpy as np

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Side-chain and terminal pKa values (EMBOSS / Lehninger consensus)
PKA_POSITIVE = {
    "N_term": 8.6,
    "K": 10.8,
    "R": 12.5,
    "H": 6.0,
}
PKA_NEGATIVE = {
    "C_term": 3.6,
    "D": 3.9,
    "E": 4.1,
    "C": 8.5,
    "Y": 10.1,
}

# Eisenberg consensus normalized hydrophobicity scale (for alpha-helical hydrophobic moment)
EISENBERG_HYDROPHOBICITY = {
    "A": 0.62, "R": -2.53, "N": -0.78, "D": -0.90, "C": 0.29,
    "Q": -0.85, "E": -0.74, "G": 0.48, "H": -0.40, "I": 1.38,
    "L": 1.06, "K": -1.50, "M": 0.64, "F": 1.19, "P": 0.12,
    "S": -0.18, "T": -0.05, "W": 0.81, "Y": 0.26, "V": 1.08,
}

# Kyte-Doolittle hydropathy scale (for GRAVY)
KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Boman (2003) protein-binding potential scale (kcal/mol)
BOMAN_SCALE = {
    "L": -4.92, "I": -4.92, "V": -4.04, "F": -2.98, "M": -2.35,
    "W": -2.33, "A": -1.81, "C": -1.28, "G": -0.94, "Y": 0.14,
    "T": 2.57, "S": 3.40, "H": 4.66, "Q": 5.54, "K": 5.55,
    "N": 6.64, "E": 6.81, "D": 8.72, "R": 14.92, "P": 0.00,
}

PEPSIN_SUSCEPTIBLE = {"F", "W", "Y", "L"}


def validate_sequence(sequence: str) -> str:
    """Normalize and validate an amino-acid sequence."""
    seq = sequence.strip().upper()
    if not seq:
        raise ValueError("Peptide sequence must not be empty.")
    invalid = set(seq) - STANDARD_AA
    if invalid:
        raise ValueError(f"Invalid amino acid characters: {sorted(invalid)}")
    return seq


def compute_net_charge(sequence: str, ph: float = 7.4, amidated: bool = True) -> float:
    """Compute Henderson-Hasselbalch net charge at a given pH."""
    seq = validate_sequence(sequence)
    pos = 1.0 / (1.0 + 10.0 ** (ph - PKA_POSITIVE["N_term"]))
    for aa in ("K", "R", "H"):
        count = seq.count(aa)
        if count:
            pos += count / (1.0 + 10.0 ** (ph - PKA_POSITIVE[aa]))

    neg = 0.0 if amidated else 1.0 / (1.0 + 10.0 ** (PKA_NEGATIVE["C_term"] - ph))
    for aa in ("D", "E", "C", "Y"):
        count = seq.count(aa)
        if count:
            neg += count / (1.0 + 10.0 ** (PKA_NEGATIVE[aa] - ph))

    return float(pos - neg)


def eisenberg_hydrophobic_moment(sequence: str, angle_deg: float = 100.0) -> float:
    """Compute Eisenberg amphipathic hydrophobic moment (mu_H) for an alpha-helix (100 deg)."""
    seq = validate_sequence(sequence)
    angle_rad = math.radians(angle_deg)
    sin_sum = 0.0
    cos_sum = 0.0
    for idx, aa in enumerate(seq):
        h = EISENBERG_HYDROPHOBICITY[aa]
        theta = idx * angle_rad
        sin_sum += h * math.sin(theta)
        cos_sum += h * math.cos(theta)
    return float(math.hypot(sin_sum, cos_sum) / len(seq))


def gravy_score(sequence: str) -> float:
    """Compute Kyte-Doolittle Grand Average of Hydropathy (GRAVY)."""
    seq = validate_sequence(sequence)
    return float(sum(KYTE_DOOLITTLE[aa] for aa in seq) / len(seq))


def boman_index(sequence: str) -> float:
    """Compute Boman protein-binding potential index (kcal/mol)."""
    seq = validate_sequence(sequence)
    return float(sum(BOMAN_SCALE[aa] for aa in seq) / len(seq))


def count_pepsin_cleavage_sites(sequence: str) -> Tuple[int, float, List[int]]:
    """
    Identify gastric Pepsin (pH 1.3-3.0) cleavage sites along peptide bonds i -> i+1.

    Rules (ExPASy PeptideCutter / Keil specificity):
      - A peptide bond between P1 (index i) and P1' (index i+1) is susceptible when
        P1 in {F, W, Y, L} OR P1' in {F, W, Y, L}.
      - Proline ('P') at P1, P1', P2 (i-1), or P2' (i+2) blocks pepsin cleavage.
      - Double-aromatic/leucine hotspots where BOTH P1 and P1' are in {F, W, Y, L}
        receive a 1.5x risk weight.

    Returns:
        (cleavage_site_count, weighted_risk_sum, 1-indexed P1 bond positions)
    """
    seq = validate_sequence(sequence)
    n = len(seq)
    sites: List[int] = []
    weighted_risk = 0.0

    for i in range(n - 1):
        p1 = seq[i]
        p1_prime = seq[i + 1]
        if p1 not in PEPSIN_SUSCEPTIBLE and p1_prime not in PEPSIN_SUSCEPTIBLE:
            continue

        # Proline steric blocking at P2, P1, P1', P2'
        p2 = seq[i - 1] if i - 1 >= 0 else ""
        p2_prime = seq[i + 2] if i + 2 < n else ""
        if "P" in (p2, p1, p1_prime, p2_prime):
            continue

        sites.append(i + 1)
        if p1 in PEPSIN_SUSCEPTIBLE and p1_prime in PEPSIN_SUSCEPTIBLE:
            weighted_risk += 1.5
        else:
            weighted_risk += 1.0

    return len(sites), float(weighted_risk), sites


def pepsin_resistance_score(sequence: str) -> float:
    """
    Return gastric pepsin resistance score in [0.0, 1.0].
    1.0 indicates zero predicted pepsin cleavage sites; decays smoothly with weighted risk.
    """
    _, weighted_risk, _ = count_pepsin_cleavage_sites(sequence)
    return float(math.exp(-0.45 * weighted_risk))


def hemolysis_risk_score(sequence: str, amidated: bool = True) -> float:
    """
    Biophysics-informed hemolytic toxicity risk proxy in [0.0, 1.0] (lower is safer).
    Captures zwitterionic mammalian RBC membrane insertion driven by:
      - Positive global hydrophobicity (GRAVY)
      - Local hydrophobic lytic domains (max 10-mer sliding-window GRAVY, e.g. Melittin)
      - High aromatic anchoring fraction (F/W/Y, e.g. HPA3NT3)
      - Amphipathic moment overload when peptide is hydrophobic (GRAVY > -0.35)
    Calibrated against low-hemolysis controls (KR-12, SAMP-12aa, PGLa-AM1) vs
    high-hemolysis controls (Melittin, HPA3NT3).
    """
    seq = validate_sequence(sequence)
    n = len(seq)
    gravy = gravy_score(seq)
    mu_h = eisenberg_hydrophobic_moment(seq)
    charge_74 = compute_net_charge(seq, ph=7.4, amidated=amidated)

    # Max sliding-window hydrophobicity (captures N/C-terminal lytic segments like Melittin)
    win = min(10, n)
    max_win_gravy = max(
        sum(KYTE_DOOLITTLE[aa] for aa in seq[i : i + win]) / win
        for i in range(n - win + 1)
    )

    aromatic_frac = sum(seq.count(aa) for aa in ("F", "W", "Y")) / n
    # Amphipathic moment drives RBC hemolysis primarily when overall peptide is not hydrophilic
    mu_h_lytic = max(0.0, mu_h - 0.58) * (1.0 if gravy > -0.35 else 0.15)

    raw = (
        1.10 * max(0.0, gravy + 0.10)
        + 0.65 * max(0.0, max_win_gravy - 0.80)
        + 2.40 * max(0.0, aromatic_frac - 0.08)
        + 1.20 * mu_h_lytic
        + 0.06 * max(0.0, charge_74 - 6.0)
    )
    return float(1.0 - math.exp(-1.15 * max(0.0, raw)))


def probiotic_sparing_score(sequence: str, amidated: bool = True) -> float:
    """
    Gut probiotic (L. reuteri / Bifidobacterium) sparing selectivity proxy in [0.0, 1.0].

    Design principles:
      1. Strong gastric-to-intestinal pH charge switch (delta_Q = Q_pH2.0 - Q_pH7.4),
         driven by Histidine protonation in gastric acid and deprotonation in neutral gut.
      2. Moderate neutral-pH charge (Q_pH7.4 <= 5.5) to avoid non-specific Gram+ binding.
      3. Low aromatic membrane-anchoring fraction (W/F) to limit off-target commensal lysis.
    """
    seq = validate_sequence(sequence)
    q2 = compute_net_charge(seq, ph=2.0, amidated=amidated)
    q74 = compute_net_charge(seq, ph=7.4, amidated=amidated)
    delta_q = max(0.0, q2 - q74)

    switch_term = min(1.0, delta_q / 3.0)
    neutral_penalty = max(0.0, (q74 - 5.0) * 0.12)
    aromatic_penalty = (seq.count("W") * 1.2 + seq.count("F") * 0.8) / len(seq)

    score = 0.35 + 0.65 * switch_term - neutral_penalty - 0.60 * aromatic_penalty
    return float(max(0.0, min(1.0, score)))


def anti_hpylori_activity_score(sequence: str, amidated: bool = True) -> float:
    """
    Mechanistic Stage-1 anti-H. pylori potency proxy in [0.0, 1.0].
    Rewards gastric pH 2.0 cationic window (+5 to +9.5), optimal amphipathic mu_H (0.45-0.70),
    balanced GRAVY (-0.65 to +0.25), and 12-25 aa helical length.
    """
    seq = validate_sequence(sequence)
    n = len(seq)
    q2 = compute_net_charge(seq, ph=2.0, amidated=amidated)
    mu_h = eisenberg_hydrophobic_moment(seq)
    gravy = gravy_score(seq)
    boman = boman_index(seq)

    # Gaussian-like desirability windows
    charge_des = math.exp(-((q2 - 7.0) ** 2) / (2.0 * 2.2 ** 2))
    mu_h_des = math.exp(-((mu_h - 0.58) ** 2) / (2.0 * 0.16 ** 2))
    gravy_des = math.exp(-((gravy - (-0.15)) ** 2) / (2.0 * 0.55 ** 2))
    length_des = 1.0 if 12 <= n <= 25 else math.exp(-0.2 * min(abs(n - 12), abs(n - 25)))
    boman_des = math.exp(-((boman - 1.6) ** 2) / (2.0 * 2.0 ** 2))

    # Bonus for arginine/lysine presence (LPS electrostatic capture)
    rk_frac = (seq.count("R") + seq.count("K")) / n
    rk_des = math.exp(-((rk_frac - 0.30) ** 2) / (2.0 * 0.14 ** 2))

    score = (
        0.30 * charge_des
        + 0.28 * mu_h_des
        + 0.15 * gravy_des
        + 0.12 * rk_des
        + 0.08 * boman_des
        + 0.07 * length_des
    )
    return float(max(0.0, min(1.0, score)))


@dataclass
class PeptideProfile:
    sequence: str
    length: int
    amidated: bool
    charge_ph2: float
    charge_ph74: float
    ph_charge_delta: float
    mu_h: float
    gravy: float
    boman: float
    pepsin_sites: int
    pepsin_weighted_risk: float
    pepsin_resistance: float
    hemolysis_risk: float
    probiotic_sparing: float
    activity_score: float

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


def compute_peptide_profile(sequence: str, amidated: bool = True) -> PeptideProfile:
    """Compute complete gastric-microenvironment feature profile for a candidate AMP."""
    seq = validate_sequence(sequence)
    q2 = compute_net_charge(seq, ph=2.0, amidated=amidated)
    q74 = compute_net_charge(seq, ph=7.4, amidated=amidated)
    mu_h = eisenberg_hydrophobic_moment(seq)
    gravy = gravy_score(seq)
    boman = boman_index(seq)
    sites_cnt, weighted_risk, _ = count_pepsin_cleavage_sites(seq)
    pep_res = pepsin_resistance_score(seq)
    hemo = hemolysis_risk_score(seq, amidated=amidated)
    prob = probiotic_sparing_score(seq, amidated=amidated)
    act = anti_hpylori_activity_score(seq, amidated=amidated)

    return PeptideProfile(
        sequence=seq,
        length=len(seq),
        amidated=amidated,
        charge_ph2=round(q2, 3),
        charge_ph74=round(q74, 3),
        ph_charge_delta=round(q2 - q74, 3),
        mu_h=round(mu_h, 4),
        gravy=round(gravy, 4),
        boman=round(boman, 4),
        pepsin_sites=sites_cnt,
        pepsin_weighted_risk=round(weighted_risk, 3),
        pepsin_resistance=round(pep_res, 4),
        hemolysis_risk=round(hemo, 4),
        probiotic_sparing=round(prob, 4),
        activity_score=round(act, 4),
    )


def extract_ml_feature_vector(sequence: str, amidated: bool = True) -> np.ndarray:
    """Extract fixed-length numerical descriptor vector (29-dim) for ML surrogate models."""
    seq = validate_sequence(sequence)
    profile = compute_peptide_profile(seq, amidated=amidated)
    aa_order = "ACDEFGHIKLMNPQRSTVWY"
    aa_comp = [seq.count(aa) / len(seq) for aa in aa_order]
    phys = [
        float(profile.length),
        profile.charge_ph2,
        profile.charge_ph74,
        profile.ph_charge_delta,
        profile.mu_h,
        profile.gravy,
        profile.boman,
        float(profile.pepsin_sites),
        profile.hemolysis_risk,
    ]
    return np.asarray(aa_comp + phys, dtype=np.float32)
