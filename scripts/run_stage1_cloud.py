#!/usr/bin/env python3
"""
贝能达医养康研究院 (Beinengda Institute of Medicine, Health & Wellness)
Direction C — Stage-1 Cloud Pipeline Runner (GitHub Actions: ubuntu-latest)

Executes:
  1. Load curated anti-H. pylori reference AMP panel + optional live DBAASP v3 fetch.
  2. Train lightweight Random Forest AMP activity surrogate (with synthetic decoy baseline).
  3. Run NSGA-II multi-objective Pepsin-Resistant AMP evolution.
  4. Optional ESM-2 zero-shot pseudo-log-likelihood plausibility scoring (cloud mode).
  5. Render academic white-background / deep-crimson (#FFFFFF / #C8102E) figures.
  6. Export Top-20 candidates CSV, JSON metrics, and STAGE1_REPORT.md.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amp.features import (  # noqa: E402
    STANDARD_AA,
    compute_peptide_profile,
    extract_ml_feature_vector,
)
from amp.generator import CandidatePeptide, NSGA2PeptideOptimizer  # noqa: E402


def load_config(config_path: Path) -> Dict[str, Any]:
    with config_path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def load_reference_panel(ref_path: Path) -> Dict[str, Any]:
    with ref_path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def fetch_dbaasp_peptides(api_url: str, limit: int = 120) -> List[str]:
    """Fetch monomer AMP sequences (12-25 aa) from DBAASP v3 REST API with graceful fallback."""
    try:
        import requests
    except ImportError:
        return []

    sequences: List[str] = []
    try:
        resp = requests.get(
            api_url,
            params={"limit": min(limit, 100)},
            headers={"Accept": "application/json"},
            timeout=15,
        )
        if resp.status_code != 200:
            return []
        payload = resp.json()
        for entry in payload.get("data", []):
            seq = (entry.get("sequence") or "").strip().upper()
            if 12 <= len(seq) <= 25 and set(seq).issubset(STANDARD_AA):
                sequences.append(seq)
            for monomer in entry.get("monomers") or []:
                mseq = (monomer.get("sequence") or "").strip().upper()
                if 12 <= len(mseq) <= 25 and set(mseq).issubset(STANDARD_AA):
                    sequences.append(mseq)
    except Exception:
        return []
    return sorted(set(sequences))


def train_surrogate_classifier(
    positive_seqs: List[str], seed: int = 42
) -> Tuple[Optional[Callable[[str], float]], Dict[str, Any]]:
    """Train a RandomForest AMP activity surrogate against non-AMP background decoys."""
    try:
        from sklearn.ensemble import RandomForestClassifier
        from sklearn.model_selection import cross_val_score
    except ImportError:
        return None, {"status": "skipped_no_sklearn"}

    rng = random.Random(seed)
    pos_unique = sorted(set(positive_seqs))
    # Construct acidic / non-amphipathic / disordered negative decoys for Stage-1 baseline
    neg_alphabet = "DEQSTNGAPVLI"
    neg_seqs: List[str] = []
    while len(neg_seqs) < max(len(pos_unique), 30):
        length = rng.randint(12, 25)
        decoy = "".join(rng.choice(neg_alphabet) for _ in range(length))
        if decoy not in pos_unique:
            neg_seqs.append(decoy)

    x_pos = [extract_ml_feature_vector(s) for s in pos_unique]
    x_neg = [extract_ml_feature_vector(s) for s in neg_seqs]
    X = np.vstack(x_pos + x_neg)
    y = np.asarray([1] * len(x_pos) + [0] * len(x_neg), dtype=np.int32)

    clf = RandomForestClassifier(n_estimators=120, max_depth=6, random_state=seed)
    cv_folds = min(5, max(2, len(x_pos) // 3))
    cv_auc = float(np.mean(cross_val_score(clf, X, y, cv=cv_folds, scoring="roc_auc")))
    clf.fit(X, y)

    def predict_prob(seq: str) -> float:
        vec = extract_ml_feature_vector(seq).reshape(1, -1)
        return float(clf.predict_proba(vec)[0, 1])

    return predict_prob, {
        "status": "trained",
        "n_positives": len(x_pos),
        "n_negatives": len(x_neg),
        "cv_roc_auc": round(cv_auc, 4),
    }


def compute_esm2_pseudo_ll(sequences: List[str], model_name: str) -> Dict[str, Optional[float]]:
    """
    Compute ESM-2 masked-marginal pseudo-log-likelihood (higher = more natural protein-like)
    for Top-K candidates. Gracefully degrades if torch/transformers are unavailable.
    """
    scores: Dict[str, Optional[float]] = {s: None for s in sequences}
    try:
        import torch
        from transformers import AutoModelForMaskedLM, AutoTokenizer
    except ImportError:
        return scores

    try:
        tokenizer = AutoTokenizer.from_pretrained(model_name)
        model = AutoModelForMaskedLM.from_pretrained(model_name)
        model.eval()
        mask_id = tokenizer.mask_token_id

        with torch.no_grad():
            for seq in sequences:
                inputs = tokenizer(seq, return_tensors="pt")
                input_ids = inputs["input_ids"]
                seq_len = input_ids.shape[1] - 2
                ll_sum = 0.0
                for pos in range(1, seq_len + 1):
                    masked = input_ids.clone()
                    true_tok = int(masked[0, pos].item())
                    masked[0, pos] = mask_id
                    logits = model(masked).logits[0, pos]
                    log_probs = torch.log_softmax(logits, dim=-1)
                    ll_sum += float(log_probs[true_tok].item())
                scores[seq] = round(ll_sum / max(1, seq_len), 4)
    except Exception:
        return scores
    return scores


def render_academic_figures(
    top_candidates: List[CandidatePeptide],
    ref_profiles: List[Dict[str, Any]],
    history: List[Dict[str, float]],
    fig_dir: Path,
    plot_cfg: Dict[str, Any],
) -> List[str]:
    """Render white-background + academic crimson (#FFFFFF / #C8102E) Stage-1 figures."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []

    fig_dir.mkdir(parents=True, exist_ok=True)
    bg = plot_cfg.get("background_color", "#FFFFFF")
    crimson = plot_cfg.get("primary_color", "#C8102E")
    slate = plot_cfg.get("secondary_color", "#2B2D42")
    light_red = plot_cfg.get("accent_light", "#F4D0D6")
    dpi = int(plot_cfg.get("dpi", 300))

    plt.rcParams.update(
        {
            "figure.facecolor": bg,
            "axes.facecolor": bg,
            "savefig.facecolor": bg,
            "axes.edgecolor": slate,
            "axes.labelcolor": slate,
            "xtick.color": slate,
            "ytick.color": slate,
            "text.color": slate,
            "font.size": 10,
        }
    )

    saved: List[str] = []

    # Figure 1: Pareto Front (Anti-H. pylori Activity vs Pepsin Resistance, colored by Safety)
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    ref_x = [r["profile"]["pepsin_resistance"] for r in ref_profiles]
    ref_y = [r["profile"]["activity_score"] for r in ref_profiles]
    ax.scatter(ref_x, ref_y, c=slate, marker="s", s=55, alpha=0.85, label="Classic Reference AMPs")
    for r in ref_profiles:
        ax.annotate(
            r["name"].split(" ")[0],
            (r["profile"]["pepsin_resistance"], r["profile"]["activity_score"]),
            textcoords="offset points",
            xytext=(5, 4),
            fontsize=8,
            color=slate,
        )

    cand_x = [c.profile.pepsin_resistance for c in top_candidates]
    cand_y = [c.objectives[0] for c in top_candidates]
    ax.scatter(
        cand_x,
        cand_y,
        c=crimson,
        edgecolors="#FFFFFF",
        linewidths=0.8,
        s=95,
        zorder=5,
        label="AI-Designed Top-20 Gastric AMPs",
    )
    ax.set_xlabel("Gastric Pepsin Resistance Score (1.0 = Zero Cleavage Sites)")
    ax.set_ylabel("Anti-H. pylori Potency Score")
    ax.set_title("Stage-1 Pareto Optimization: Pepsin Resistance vs Anti-H. pylori Potency")
    ax.grid(True, linestyle="--", alpha=0.25, color=slate)
    ax.legend(frameon=True, facecolor=bg, edgecolor=crimson)
    fig1_path = fig_dir / "fig1_pareto_pepsin_vs_activity.png"
    fig.tight_layout()
    fig.savefig(fig1_path, dpi=dpi)
    plt.close(fig)
    saved.append(str(fig1_path.relative_to(REPO_ROOT)))

    # Figure 2: Gastric pH 2.0 vs Intestinal pH 7.4 Charge Switch (Top-10 vs Reference)
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    top10 = top_candidates[:10]
    labels = [f"BND-AMP-{i+1:02d}" for i in range(len(top10))]
    q2_vals = [c.profile.charge_ph2 for c in top10]
    q74_vals = [c.profile.charge_ph74 for c in top10]
    x = np.arange(len(labels))
    width = 0.36
    ax.bar(x - width / 2, q2_vals, width, color=crimson, label="Gastric pH 2.0 Net Charge")
    ax.bar(x + width / 2, q74_vals, width, color=light_red, edgecolor=crimson, label="Intestinal pH 7.4 Net Charge")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.set_ylabel("Net Charge (+e)")
    ax.set_title("Gastric Acid Activation vs Intestinal Probiotic-Sparing Charge Switch (Top-10)")
    ax.grid(True, axis="y", linestyle="--", alpha=0.25, color=slate)
    ax.legend(frameon=True, facecolor=bg, edgecolor=crimson)
    fig2_path = fig_dir / "fig2_ph_charge_switch.png"
    fig.tight_layout()
    fig.savefig(fig2_path, dpi=dpi)
    plt.close(fig)
    saved.append(str(fig2_path.relative_to(REPO_ROOT)))

    # Figure 3: Evolutionary Convergence Curve
    if history:
        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        gens = [h["generation"] for h in history]
        best_comp = [h["best_composite"] for h in history]
        zero_pep = [h["zero_pepsin_ratio"] for h in history]
        ax.plot(gens, best_comp, color=crimson, linewidth=2.2, label="Best Composite Score")
        ax.plot(gens, zero_pep, color=slate, linewidth=1.8, linestyle="--", label="Zero-Pepsin-Site Fraction")
        ax.set_xlabel("NSGA-II Generation")
        ax.set_ylabel("Score / Population Fraction")
        ax.set_title("NSGA-II Multi-Objective Convergence (Beinengda Institute)")
        ax.set_ylim(0.0, 1.05)
        ax.grid(True, linestyle="--", alpha=0.25, color=slate)
        ax.legend(frameon=True, facecolor=bg, edgecolor=crimson)
        fig3_path = fig_dir / "fig3_evolution_convergence.png"
        fig.tight_layout()
        fig.savefig(fig3_path, dpi=dpi)
        plt.close(fig)
        saved.append(str(fig3_path.relative_to(REPO_ROOT)))

    return saved


def write_stage1_report(
    report_path: Path,
    top_candidates: List[CandidatePeptide],
    ref_profiles: List[Dict[str, Any]],
    esm2_scores: Dict[str, Optional[float]],
    surrogate_meta: Dict[str, Any],
    dbaasp_count: int,
    figure_paths: List[str],
    smoke_mode: bool,
) -> None:
    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = [
        "# Stage-1 计算筛选报告：耐胃酸/抗胃蛋白酶幽门螺杆菌精准抗菌肽（AI-AMP）",
        "",
        "> **研究机构**：贝能达医养康研究院（Beinengda Institute of Medicine, Health & Wellness）  ",
        f"> **生成时间**：{now_str}  ",
        f"> **运行模式**：{'Smoke Test (轻量验证)' if smoke_mode else 'Cloud Full Pipeline (GitHub Actions)'}",
        "",
        "## 1. 数据与模型汇总",
        f"- 经典抗 *H. pylori* 对照肽数量：`{len(ref_profiles)}` 条（TP4、HPA3NT3、PGLa-AM1、Bicarinalin、KR-12、SAMP-12aa、Temporin-1Ta、Melittin）",
        f"- DBAASP v3 实时拉取有效短肽样本数：`{dbaasp_count}` 条",
        f"- 机器学习代理模型状态：`{json.dumps(surrogate_meta, ensure_ascii=False)}`",
        "",
        "## 2. Top-20 耐胃酸精准抗 *H. pylori* 候选抗菌肽",
        "",
        "| ID | Sequence | Len | Q(pH2.0) | Q(pH7.4) | ΔQ | μH | Pepsin Sites | Pepsin Res | Hemo Risk | Probiotic Sparing | ESM-2 PLL | Composite |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]

    for idx, c in enumerate(top_candidates, start=1):
        p = c.profile
        esm_val = esm2_scores.get(c.sequence)
        esm_str = f"{esm_val:.3f}" if esm_val is not None else "N/A"
        lines.append(
            f"| BND-AMP-{idx:02d} | `{c.sequence}` | {p.length} | {p.charge_ph2:+.2f} | "
            f"{p.charge_ph74:+.2f} | {p.ph_charge_delta:+.2f} | {p.mu_h:.3f} | "
            f"{p.pepsin_sites} | {p.pepsin_resistance:.3f} | {p.hemolysis_risk:.3f} | "
            f"{p.probiotic_sparing:.3f} | {esm_str} | **{c.composite_score:.4f}** |"
        )

    if figure_paths:
        lines.extend(["", "## 3. 学术可视化图表（白红配色 `#FFFFFF` / `#C8102E`）", ""])
        for fp in figure_paths:
            lines.append(f"![{Path(fp).stem}]({fp})")

    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage-1 Gastric AI-AMP Cloud Pipeline")
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "configs/default.yaml")
    parser.add_argument("--smoke", action="store_true", help="Run fast local smoke mode (<5s, no ESM-2/network)")
    args = parser.parse_args()

    cfg = load_config(args.config)
    ref_data = load_reference_panel(REPO_ROOT / "data/reference_hpylori_amps.json")
    ref_entries = ref_data["reference_peptides"]

    # Profile reference controls
    ref_profiles = []
    seed_peptides: List[Tuple[str, str]] = []
    positive_seqs: List[str] = []
    for entry in ref_entries:
        prof = compute_peptide_profile(entry["sequence"], amidated=bool(entry.get("c_term_amidated", True)))
        ref_profiles.append({"id": entry["id"], "name": entry["name"], "role": entry["role"], "profile": prof.to_dict()})
        if entry["role"] in ("seed_positive_control", "pepsin_resistant_benchmark"):
            seed_peptides.append((entry["id"], entry["sequence"]))
            positive_seqs.append(entry["sequence"])

    # Fetch DBAASP only in full cloud mode
    dbaasp_seqs: List[str] = []
    if not args.smoke:
        dbaasp_seqs = fetch_dbaasp_peptides(
            cfg["cloud_pipeline"]["dbaasp_api_url"],
            limit=int(cfg["cloud_pipeline"].get("dbaasp_fetch_limit", 120)),
        )
        positive_seqs.extend(dbaasp_seqs)

    # Train lightweight surrogate classifier
    ml_fn, surrogate_meta = train_surrogate_classifier(positive_seqs, seed=int(cfg["project"]["seed"]))

    # Run NSGA-II multi-objective evolution
    evo_cfg = cfg["evolution"]
    pop_size = 24 if args.smoke else int(evo_cfg["population_size"])
    generations = 6 if args.smoke else int(evo_cfg["generations"])
    top_k = 10 if args.smoke else int(evo_cfg["top_k_output"])

    optimizer = NSGA2PeptideOptimizer(
        seed_peptides=seed_peptides,
        population_size=pop_size,
        generations=generations,
        min_len=int(cfg["peptide_constraints"]["min_length"]),
        max_len=int(cfg["peptide_constraints"]["max_length"]),
        pepsin_directed_prob=float(evo_cfg["pepsin_directed_prob"]),
        crossover_rate=float(evo_cfg["crossover_rate"]),
        seed=int(cfg["project"]["seed"]),
        ml_activity_fn=ml_fn,
    )
    top_candidates, history = optimizer.run(top_k=top_k)

    # Optional ESM-2 zero-shot plausibility filter (cloud only)
    if not args.smoke and cfg["cloud_pipeline"].get("enable_esm2_filter", True):
        esm2_scores = compute_esm2_pseudo_ll(
            [c.sequence for c in top_candidates],
            model_name=str(cfg["cloud_pipeline"]["esm2_model_name"]),
        )
    else:
        esm2_scores = {c.sequence: None for c in top_candidates}

    out_dir = REPO_ROOT / cfg["cloud_pipeline"].get("output_dir", "results")
    out_dir.mkdir(parents=True, exist_ok=True)

    # Export Top-K CSV
    csv_path = out_dir / "top20_gastric_amps.csv"
    fieldnames = [
        "id", "sequence", "origin", "length", "charge_ph2", "charge_ph74",
        "ph_charge_delta", "mu_h", "gravy", "boman", "pepsin_sites",
        "pepsin_resistance", "hemolysis_risk", "probiotic_sparing",
        "activity_score", "esm2_pseudo_ll", "pareto_rank", "composite_score",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for idx, c in enumerate(top_candidates, start=1):
            row = c.profile.to_dict()
            writer.writerow(
                {
                    "id": f"BND-AMP-{idx:02d}",
                    "sequence": c.sequence,
                    "origin": c.origin,
                    "length": row["length"],
                    "charge_ph2": row["charge_ph2"],
                    "charge_ph74": row["charge_ph74"],
                    "ph_charge_delta": row["ph_charge_delta"],
                    "mu_h": row["mu_h"],
                    "gravy": row["gravy"],
                    "boman": row["boman"],
                    "pepsin_sites": row["pepsin_sites"],
                    "pepsin_resistance": row["pepsin_resistance"],
                    "hemolysis_risk": row["hemolysis_risk"],
                    "probiotic_sparing": row["probiotic_sparing"],
                    "activity_score": c.objectives[0],
                    "esm2_pseudo_ll": esm2_scores.get(c.sequence),
                    "pareto_rank": c.pareto_rank,
                    "composite_score": c.composite_score,
                }
            )

    # Render figures (skip in --smoke to stay ultra-fast locally)
    fig_paths: List[str] = []
    if not args.smoke:
        fig_paths = render_academic_figures(
            top_candidates=top_candidates,
            ref_profiles=ref_profiles,
            history=history,
            fig_dir=out_dir / "figures",
            plot_cfg=cfg["plotting"],
        )

    # Save metrics JSON
    metrics = {
        "organization": cfg["project"]["organization"],
        "smoke_mode": args.smoke,
        "dbaasp_fetched": len(dbaasp_seqs),
        "surrogate": surrogate_meta,
        "reference_profiles": ref_profiles,
        "top_k_count": len(top_candidates),
        "zero_pepsin_in_top_k": sum(1 for c in top_candidates if c.profile.pepsin_sites == 0),
        "mean_composite_top_k": round(
            sum(c.composite_score for c in top_candidates) / max(1, len(top_candidates)), 4
        ),
        "figures": fig_paths,
    }
    (out_dir / "stage1_metrics.json").write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Write Markdown report
    write_stage1_report(
        report_path=REPO_ROOT / "STAGE1_REPORT.md",
        top_candidates=top_candidates,
        ref_profiles=ref_profiles,
        esm2_scores=esm2_scores,
        surrogate_meta=surrogate_meta,
        dbaasp_count=len(dbaasp_seqs),
        figure_paths=fig_paths,
        smoke_mode=args.smoke,
    )
    print(
        f"[贝能达医养康研究院] Stage-1 pipeline complete | top_k={len(top_candidates)} "
        f"| zero_pepsin={metrics['zero_pepsin_in_top_k']} | report=STAGE1_REPORT.md"
    )


if __name__ == "__main__":
    main()
