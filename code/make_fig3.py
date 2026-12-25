"""
Figure 1: concordance between ProteinMPNN and ESM-IF on amyloid fibrils.

Panel a plots per-structure recovery for the 117 structures scored by both
models, with the Pearson correlation. Panel b reports the share of correct
predictions supplied by glycine and proline, for ProteinMPNN on the globular
reference set and for both models on the 95 fibril structures that yielded
usable sequences.

    python3 make_fig3.py --data ../data --out ../figures

The file name carries the figure number; the script name does not.
"""
import argparse
import csv
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AASET = set("ACDEFGHIKLMNPQRSTVWY")
INK, GREY = "#1a1a1a", "#8e8e8e"
BLUE, RED = "#2c5f8a", "#c0392b"

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300,
})


def usable(src):
    out = {}
    for k, v in src.items():
        if not isinstance(v, dict) or v.get("status") != "ok":
            continue
        nat, seq = v.get("nat"), v.get("seq")
        if not nat or not seq or len(nat) != len(seq):
            continue
        if set(nat) <= AASET and set(seq) <= AASET:
            out[k] = v
    return out


def gp_share(records):
    correct = gp_correct = 0
    for v in records.values():
        for pred, nat in zip(v["seq"], v["nat"]):
            if pred == nat:
                correct += 1
                if nat in "GP":
                    gp_correct += 1
    return 100.0 * gp_correct / correct


def panel_letter(ax, letter):
    ax.text(-0.14, 1.04, letter, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="bottom", ha="left")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="../data")
    ap.add_argument("--out", default="../figures")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    esm = json.load(open(os.path.join(args.data, "esmif_results.json")))
    atlas = json.load(open(os.path.join(args.data, "atlas_results.json")))
    mpnn = usable(json.load(open(os.path.join(args.data, "mpnn_sequences.json"))))
    glob = usable(json.load(open(os.path.join(args.data, "globular60.json"))))
    esm_ok = usable(esm)

    # panel a: paired per-structure recovery
    xs, ys = [], []
    for k, v in esm_ok.items():
        a = atlas.get(k) or atlas.get(k.upper())
        if not a or a.get("mpnn") is None:
            continue
        m = a["mpnn"]
        xs.append(m * 100 if m <= 1.5 else m)
        ys.append(100.0 * sum(p == n for p, n in zip(v["seq"], v["nat"])) / len(v["nat"]))
    xs, ys = np.array(xs), np.array(ys)
    r = np.corrcoef(xs, ys)[0, 1]

    # Paired difference between the two models, with both resampling units.
    # The manuscript reports the protein-clustered interval.
    keys = [k for k, v in esm_ok.items()
            if (atlas.get(k) or atlas.get(k.upper(), {})).get("mpnn") is not None]
    with open(os.path.join(args.data, "protein_map.csv"), newline="") as fh:
        proteins = {row["pdb"].upper(): row["protein"] for row in csv.DictReader(fh)}
    missing = [k for k in keys if k.upper() not in proteins]
    if missing:
        raise SystemExit(f"{len(missing)} structures are absent from "
                         f"protein_map.csv: {', '.join(sorted(missing))}. "
                         f"Run build_protein_map.py first.")
    diff = {k: xs[i] - 100 * esm_ok[k]["rec"] for i, k in enumerate(keys)}
    print(f"\npaired ProteinMPNN minus ESM-IF over {len(diff)} structures: "
          f"{np.mean(list(diff.values())):+.2f} points")
    for label, unit in (("protein", lambda k: proteins[k.upper()]),
                        ("structure", lambda k: k)):
        buckets = {}
        for k, d in diff.items():
            buckets.setdefault(unit(k), []).append(d)
        names = list(buckets)
        rng = np.random.default_rng(37)
        sims = [np.mean([d for n in rng.choice(names, len(names))
                         for d in buckets[n]]) for _ in range(10000)]
        lo, hi = np.percentile(sims, [2.5, 97.5])
        print(f"  resampling {label} ({len(names)} units): [{lo:.2f}, {hi:.2f}]")

    # panel b: Gly+Pro share of correct predictions
    both = sorted(set(esm_ok) & set(mpnn))
    share_glob = gp_share(glob)
    share_mpnn = gp_share({k: mpnn[k] for k in both})
    share_esm = gp_share({k: esm_ok[k] for k in both})

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.0, 3.7),
                                   gridspec_kw={"width_ratios": [1.1, 1]})

    lim = 70
    ax1.plot([0, lim], [0, lim], ls="--", lw=0.9, color=GREY, zorder=1)
    ax1.scatter(xs, ys, s=26, c=RED, alpha=0.55, lw=0, zorder=3)
    ax1.set_xlim(0, lim); ax1.set_ylim(0, lim)
    ax1.set_xlabel("ProteinMPNN recovery (%)")
    ax1.set_ylabel("ESM-IF recovery (%)")
    ax1.text(0.04, 0.95, f"r = {r:.3f}\nn = {len(xs)}", transform=ax1.transAxes,
             va="top", ha="left", fontsize=9, color=INK)
    panel_letter(ax1, "a")

    labels = ["ProteinMPNN\nglobular", "ProteinMPNN\namyloid", "ESM-IF\namyloid"]
    vals = [share_glob, share_mpnn, share_esm]
    bars = ax2.bar(labels, vals, color=[BLUE, RED, RED], width=0.6)
    for b, v in zip(bars, vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 1.0, f"{v:.1f}%",
                 ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax2.set_ylim(0, max(vals) * 1.28)
    ax2.set_ylabel("Glycine and proline share of\ncorrect predictions (%)")
    ax2.tick_params(axis="x", length=0)
    panel_letter(ax2, "b")

    fig.tight_layout(w_pad=3.0)
    dest = os.path.join(args.out, "Fig1_agreement.png")
    fig.savefig(dest, bbox_inches="tight")
    print(f"wrote {dest}")
    print(f"  panel a: n = {len(xs)}, r = {r:.3f}")
    print(f"  panel b: {share_glob:.1f}%  {share_mpnn:.1f}%  {share_esm:.1f}%  "
          f"over {len(both)} shared structures")


if __name__ == "__main__":
    main()
