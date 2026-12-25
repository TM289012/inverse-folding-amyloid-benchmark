"""
Macro-averaged recall and protein-clustered confidence intervals.

This script reproduces the residue-level comparison between the 127 fibril
structures and the 57 globular reference structures scored by ProteinMPNN. It
reports position-pooled recovery and the 13.3-point class difference,
macro-averaged recall across all 20 residue types (28.6% and 45.3%) and the
16.7-point difference between classes, macro-averaged recall restricted to the
18 types other than glycine and proline (21.9% and 41.7%), and recall for each
residue type individually.

Confidence intervals are estimated by resampling fibril proteins with
replacement, retaining all structures of each protein that is drawn, and
resampling the 57 globular structures individually. Intervals are reported for
the difference in the glycine and proline share of correct predictions, for the
widening of the class gap when those two residues are excluded, and for the
macro-averaged and position-pooled class differences.

Protein identity comes from protein_map.csv, which assigns each benchmark
structure to a protein; the 127 fibrils here span 28 of them. The manuscript
reports these intervals. The sampling strata in the `fam` field of
mpnn_sequences.json are a coarser scheme, with 17 groups, that was used to
select structures for ESM-IF scoring rather than to identify proteins. This
script also reports intervals under those strata, labelled as a sensitivity,
so that the two can be compared directly. The point estimates are identical
under either scheme, and only the interval endpoints move.

    python3 macro_recall_and_clustering.py --data ../data
"""
import argparse
import csv
import json
import os
from collections import Counter

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
AASET = set(AA)
DRAWS = 10000
SEED = 37


def load(path):
    """Keep only records with a usable native/designed sequence pair."""
    out = {}
    for k, v in json.load(open(path)).items():
        if not isinstance(v, dict) or v.get("status") != "ok":
            continue
        nat, seq = v.get("nat"), v.get("seq")
        if not nat or not seq or len(nat) != len(seq):
            continue
        if set(nat) <= AASET and set(seq) <= AASET:
            out[k] = v
    return out


def per_residue(src, keys):
    """Native counts and correct counts, by native residue type."""
    n, hit = Counter(), Counter()
    for k in keys:
        v = src[k]
        for pred, nat in zip(v["seq"], v["nat"]):
            n[nat] += 1
            hit[nat] += pred == nat
    return n, hit


def micro(n, hit):
    return 100.0 * sum(hit.values()) / sum(n.values())


def macro(n, hit, types=AA):
    rates = [hit[c] / n[c] for c in types if n[c]]
    return 100.0 * sum(rates) / len(rates), len(rates)


def shares(n, hit):
    """Gly+Pro share of correct predictions, and recovery excluding them."""
    correct = sum(hit.values())
    gp_correct = hit["G"] + hit["P"]
    gp_n = n["G"] + n["P"]
    other_n = sum(n.values()) - gp_n
    other_correct = correct - gp_correct
    return (
        100.0 * gp_correct / correct,
        100.0 * gp_n / sum(n.values()),
        100.0 * other_correct / other_n,
    )


def contrasts(fib_keys, glo_keys, fib, glo):
    """The four statistics whose intervals we report."""
    nf, hf = per_residue(fib, fib_keys)
    ng, hg = per_residue(glo, glo_keys)
    gp_share_f, _, excl_f = shares(nf, hf)
    gp_share_g, _, excl_g = shares(ng, hg)
    pooled_gap = micro(ng, hg) - micro(nf, hf)
    excl_gap = excl_g - excl_f
    return (
        gp_share_f - gp_share_g,          # +20.5 points
        excl_gap - pooled_gap,            # +5.6 points, the widening
        macro(ng, hg)[0] - macro(nf, hf)[0],
        pooled_gap,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="../data")
    args = ap.parse_args()

    fib = load(os.path.join(args.data, "mpnn_sequences.json"))
    glo = load(os.path.join(args.data, "globular60.json"))

    with open(os.path.join(args.data, "protein_map.csv"), newline="") as fh:
        mapped = {r["pdb"].upper(): r["protein"] for r in csv.DictReader(fh)}
    missing = [k for k in fib if k.upper() not in mapped]
    if missing:
        raise SystemExit(f"{len(missing)} fibril structures are absent from "
                         f"protein_map.csv: {', '.join(sorted(missing))}. "
                         f"Run build_protein_map.py first.")

    schemes = {}
    for label, key in (("protein", lambda k: mapped[k.upper()]),
                       ("stratum", lambda k: fib[k].get("fam") or "solo:" + k)):
        buckets = {}
        for k in fib:
            buckets.setdefault(key(k), []).append(k)
        schemes[label] = buckets

    nf, hf = per_residue(fib, list(fib))
    ng, hg = per_residue(glo, list(glo))

    print(f"fibril structures   {len(fib)} in "
          f"{len(schemes['protein'])} proteins "
          f"({len(schemes['stratum'])} sampling strata)")
    print(f"globular structures {len(glo)}\n")

    print("position-pooled recovery")
    print(f"  amyloid  {micro(nf, hf):.1f}%")
    print(f"  globular {micro(ng, hg):.1f}%")
    print(f"  difference {micro(ng, hg) - micro(nf, hf):+.1f} points\n")

    ma, ka = macro(nf, hf)
    mg, kg = macro(ng, hg)
    print("macro-averaged recall, all 20 residue types")
    print(f"  amyloid  {ma:.1f}%  ({ka} types present)")
    print(f"  globular {mg:.1f}%  ({kg} types present)")
    print(f"  difference {mg - ma:+.1f} points\n")

    other = [c for c in AA if c not in "GP"]
    ma18 = macro(nf, hf, other)[0]
    mg18 = macro(ng, hg, other)[0]
    print("macro-averaged recall, excluding glycine and proline")
    print(f"  amyloid  {ma18:.1f}%   globular {mg18:.1f}%   "
          f"difference {mg18 - ma18:+.1f} points\n")

    print("per-residue recall (amyloid vs globular), sorted by amyloid")
    order = sorted((c for c in AA if nf[c] and ng[c]),
                   key=lambda c: -hf[c] / nf[c])
    for c in order:
        print(f"  {c}  {100 * hf[c] / nf[c]:5.1f}% (n={nf[c]:5d})"
              f"   {100 * hg[c] / ng[c]:5.1f}% (n={ng[c]:4d})"
              f"   {100 * hf[c] / nf[c] - 100 * hg[c] / ng[c]:+6.1f}")
    print()

    point = contrasts(list(fib), list(glo), fib, glo)
    glos = list(glo)
    labels = [
        "Gly+Pro share difference (amyloid - globular)",
        "widening of the class gap on exclusion",
        "macro-recall class difference",
        "position-pooled class difference",
    ]

    for label, buckets in schemes.items():
        units = list(buckets)
        rng = np.random.default_rng(SEED)
        sims = []
        for _ in range(DRAWS):
            fk = [k for u in rng.choice(units, len(units)) for k in buckets[u]]
            gk = list(rng.choice(glos, len(glos)))
            try:
                sims.append(contrasts(fk, gk, fib, glo))
            except ZeroDivisionError:
                pass
        sims = np.asarray(sims)
        head = (f"95% intervals clustered by {label}, {len(units)} units, "
                f"{len(sims)} usable draws of {DRAWS}")
        if label == "stratum":
            head += "\n  sensitivity only; the manuscript reports the intervals above"
        print(head)
        for i, lab in enumerate(labels):
            lo, hi = np.percentile(sims[:, i], [2.5, 97.5])
            flag = "excludes zero" if lo > 0 or hi < 0 else "INCLUDES ZERO"
            print(f"  {lab:<46} {point[i]:+6.2f}  "
                  f"[{lo:+6.2f}, {hi:+6.2f}]  {flag}")
        print()


if __name__ == "__main__":
    main()
