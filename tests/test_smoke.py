"""
贝能达医养康研究院 (Beinengda Institute of Medicine, Health & Wellness)
Lightweight local unit & smoke tests (<5s) for Direction C Stage-1 Baseline.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

from amp.features import (
    boman_index,
    compute_net_charge,
    compute_peptide_profile,
    count_pepsin_cleavage_sites,
    eisenberg_hydrophobic_moment,
    gravy_score,
    hemolysis_risk_score,
    pepsin_resistance_score,
    probiotic_sparing_score,
)
from amp.generator import NSGA2PeptideOptimizer, pepsin_directed_mutate

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_reference_panel_loads_and_profiles():
    ref_path = REPO_ROOT / "data/reference_hpylori_amps.json"
    data = json.loads(ref_path.read_text(encoding="utf-8"))
    peptides = data["reference_peptides"]
    assert len(peptides) >= 7

    profiles = {
        p["id"]: compute_peptide_profile(p["sequence"], amidated=bool(p["c_term_amidated"]))
        for p in peptides
    }

    # TP4 (His-rich) must exhibit a strong gastric pH 2.0 -> pH 7.4 charge switch
    assert profiles["REF_TP4"].charge_ph2 > profiles["REF_TP4"].charge_ph74 + 2.5

    # SAMP-12aa (KRIVQRIKDVIR) removes KR-12's F10-L11 pepsin hotspot -> 0 sites
    assert profiles["REF_KR12"].pepsin_sites >= 2
    assert profiles["REF_SAMP12AA"].pepsin_sites == 0
    assert profiles["REF_SAMP12AA"].pepsin_resistance == 1.0

    # Melittin toxicity control must score significantly higher hemolysis risk than KR-12
    assert profiles["CTRL_MELITTIN"].hemolysis_risk > profiles["REF_KR12"].hemolysis_risk + 0.25


def test_pepsin_proline_blocking_and_hotspot_rules():
    # Classic F-L hotspot without Proline -> 3 bonds affected (K-F, F-L, L-R) with F-L weighted 1.5
    cnt_open, risk_open, _ = count_pepsin_cleavage_sites("AKFLRA")
    assert cnt_open == 3
    assert risk_open == 3.5

    # Proline adjacent to W/F blocks cleavage (like Bicarinalin Pro5-Trp6)
    cnt_blocked, _, _ = count_pepsin_cleavage_sites("KIKIPWGKVK")
    assert cnt_blocked == 0
    assert pepsin_resistance_score("KIKIPWGKVK") == 1.0


def test_physicochemical_descriptors_bounds():
    seq = "KIHHIIGGVISAGKAIHRIIR"
    q2 = compute_net_charge(seq, ph=2.0, amidated=True)
    q74 = compute_net_charge(seq, ph=7.4, amidated=True)
    assert q2 > q74 + 2.0
    assert 0.0 <= eisenberg_hydrophobic_moment(seq) <= 1.5
    assert -4.5 <= gravy_score(seq) <= 4.5
    assert isinstance(boman_index(seq), float)
    assert 0.0 <= hemolysis_risk_score(seq) <= 1.0
    assert 0.0 <= probiotic_sparing_score(seq) <= 1.0


def test_pepsin_directed_mutation_reduces_cleavage_sites():
    rng = random.Random(123)
    seq = "KRIVQRIKDFLR"  # KR-12 with F and L
    for _ in range(8):
        seq = pepsin_directed_mutate(seq, rng, pepsin_directed_prob=1.0)
    sites, _, _ = count_pepsin_cleavage_sites(seq)
    assert sites == 0
    assert 12 <= len(seq) <= 25


def test_nsga2_optimizer_smoke():
    seeds = [
        ("TP4", "FIHHIIGGLFSAGKAIHRLIRRRRR"),
        ("PGLa", "GMASKAGSVLGKVAKVALKAAL"),
        ("KR12", "KRIVQRIKDFLR"),
    ]
    opt = NSGA2PeptideOptimizer(
        seed_peptides=seeds,
        population_size=20,
        generations=5,
        seed=42,
    )
    top_cands, history = opt.run(top_k=5)
    assert len(top_cands) == 5
    assert len(history) == 5
    # Best evolved candidate should achieve strong pepsin resistance and valid length
    assert any(c.profile.pepsin_sites == 0 for c in top_cands)
    for c in top_cands:
        assert 12 <= c.profile.length <= 25
        assert 0.0 <= c.composite_score <= 1.0
