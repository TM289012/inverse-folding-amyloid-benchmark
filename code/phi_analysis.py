"""
Backbone dihedral analysis on all eligible structures.

An earlier version of this analysis, not deposited here, ran only on those
structures whose coordinate files happened to be present in the working
directory, which made the result conditional on an undocumented selection. The
eligibility rule below is explicit and is applied to every record.

A structure is eligible when all of the following hold.
  1. The model's result record has status "ok".
  2. The native and designed strings are the same length and contain only the
     20 standard amino acids.
  3. A coordinate file is present for the entry.
  4. The native string occurs exactly once as a substring of the chain's
     residue letters, so the alignment is unambiguous.
Interior residues only contribute, since phi is undefined at the first residue
of a chain. The chain is the one recorded in the ESM-IF results, and chain A
for ProteinMPNN, which is the chain the designed string corresponds to.

Reported for each model: recovery at positive and negative phi overall and
among native non-glycines, glycine prevalence and recall in each group,
recovery standardised to the pooled native glycine frequency, the glycine
frequency at which the two groups coincide, the binary glycine confusion
matrix with its entropy and mutual information, the residues proposed at
positive-phi non-glycine positions, and bootstrap intervals clustered by
protein and by structure.

Protein identity comes from protein_map.csv. The manuscript reports the
protein-clustered intervals. The `fam` field of mpnn_sequences.json is a
coarser set of sampling strata, used to select structures for ESM-IF scoring
rather than to identify proteins, and intervals under those strata are
reported here as a labelled sensitivity. Both groupings are written to the
counts table, one column each.

    python3 fetch_structures.py --data ../data --out ../structures
    python3 phi_analysis.py --data ../data --pdb ../structures --counts ../data/phi_counts.csv
"""
import argparse
import csv
import json
import math
import os
from collections import Counter

import numpy as np

AASET = set("ACDEFGHIKLMNPQRSTVWY")
THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
DRAWS = 10000
SEED = 37
BOND_MAX = 1.8   # angstroms; longest accepted C(i-1)-N(i) peptide bond


def dihedrals(path, chain):
    """phi for every residue of one chain. None where phi is undefined."""
    bb = {}
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        if line[16] not in (" ", "A"):
            continue
        rn3 = line[17:20].strip()
        if rn3 not in THREE2ONE:
            continue
        name = line[12:16].strip()
        if name not in ("N", "CA", "C"):
            continue
        bb.setdefault(int(line[22:26]), {"aa": THREE2ONE[rn3]})[name] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])

    def tor(p0, p1, p2, p3):
        b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
        b1n = b1 / np.linalg.norm(b1)
        v = b0 - np.dot(b0, b1n) * b1n
        w = b2 - np.dot(b2, b1n) * b1n
        return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))

    out, rs = [], sorted(bb)
    for i, r in enumerate(rs):
        c, phi = bb[r], None
        if all(k in c for k in ("N", "CA", "C")) and i > 0 and "C" in bb[rs[i - 1]]:
            # phi is defined only across a real peptide bond. Residue numbering
            # can jump over a disordered segment, in which case the preceding
            # stored residue is not bonded to this one and the angle would be
            # meaningless. BOND_MAX matches Biopython's PPBuilder cutoff.
            if np.linalg.norm(bb[rs[i - 1]]["C"] - c["N"]) <= BOND_MAX:
                phi = tor(bb[rs[i - 1]]["C"], c["N"], c["CA"], c["C"])
        out.append((c["aa"], phi))
    return out


def collect(results_path, pdb_dir, default_chain=None):
    """Per-structure (phi, native, predicted) rows, with the eligibility rule."""
    data = json.load(open(results_path))
    per, skipped = {}, Counter()
    for pdb, v in sorted(data.items()):
        if not isinstance(v, dict) or v.get("status") != "ok":
            skipped["not ok"] += 1
            continue
        nat, seq = v.get("nat"), v.get("seq")
        if not nat or not seq or len(nat) != len(seq):
            skipped["length mismatch"] += 1
            continue
        if not (set(nat) <= AASET and set(seq) <= AASET):
            skipped["non-standard residue"] += 1
            continue
        path = os.path.join(pdb_dir, f"{pdb}.pdb")
        if not os.path.exists(path):
            skipped["no coordinate file"] += 1
            continue
        chain = v.get("chain", default_chain or "A")
        try:
            dh = dihedrals(path, chain)
        except Exception:
            skipped["parse failure"] += 1
            continue
        letters = "".join(a for a, _ in dh)
        if letters.count(nat) != 1:
            skipped["ambiguous or absent alignment"] += 1
            continue
        idx = letters.index(nat)
        rows = [(phi, aa, seq[k])
                for k, (aa, phi) in enumerate(dh[idx:idx + len(nat)])
                if phi is not None]
        if rows:
            per[pdb] = rows
        else:
            skipped["no defined phi"] += 1
    return per, skipped


def tally(rows):
    """posG, posGhit, posOther, posOtherHit, negG, negGhit, negOther, negOtherHit"""
    c = [0] * 8
    for phi, nat, pred in rows:
        base = 0 if phi > 0 else 4
        off = 0 if nat == "G" else 2
        c[base + off] += 1
        c[base + off + 1] += pred == nat
    return c


def summarise(counts):
    a = [sum(x) for x in zip(*counts)]
    pGn, pGh, pOn, pOh, nGn, nGh, nOn, nOh = a
    if min(pGn, pOn, nGn, nOn) == 0:
        raise ZeroDivisionError
    rgp, rop, rgn, ron = pGh / pGn, pOh / pOn, nGh / nGn, nOh / nOn
    w = (pGn + nGn) / sum(a[::2])
    raw = (pGh + pOh) / (pGn + pOn) - (nGh + nOh) / (nGn + nOn)
    std = (w * rgp + (1 - w) * rop) - (w * rgn + (1 - w) * ron)
    return a, 100 * (rop - ron), 100 * std, 100 * raw, 100 * w, (rgp, rop, rgn, ron)


def interval(per_struct, groups, draws=DRAWS, seed=SEED):
    """Intervals over bootstrap draws of the units in `groups`.

    `groups` maps each PDB id to its unit. Passing the identity map resamples
    individual structures.
    """
    buckets = {}
    for pdb, c in per_struct.items():
        buckets.setdefault(groups.get(pdb, pdb), []).append(c)
    names = list(buckets)
    rng = np.random.default_rng(seed)
    d, s = [], []
    for _ in range(draws):
        pick = [c for n in rng.choice(names, len(names)) for c in buckets[n]]
        try:
            _, dd, ss, _, _, _ = summarise(pick)
            d.append(dd); s.append(ss)
        except ZeroDivisionError:
            pass
    return np.percentile(d, [2.5, 97.5]), np.percentile(s, [2.5, 97.5]), len(names)


def proline_counts(path, model):
    """Native proline counts and exact matches at each sign of phi."""
    if not os.path.exists(path):
        return {}
    with open(path, newline="") as fh:
        return {r["pdb"]: [int(r[c]) for c in
                           ("posP", "posPhits", "negP", "negPhits")]
                for r in csv.DictReader(fh) if r["model"] == model}


def pro_interval(res, groups, draws=DRAWS, seed=SEED):
    """Interval for the non-glycine, non-proline recovery difference."""
    buckets = {}
    for pdb, c in res.items():
        buckets.setdefault(groups.get(pdb, pdb), []).append(c)
    names = list(buckets)
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(draws):
        t = [sum(x) for x in zip(*(c for n in rng.choice(names, len(names))
                                   for c in buckets[n]))]
        if t[0] and t[2]:
            out.append(100 * (t[1] / t[0] - t[3] / t[2]))
    return np.percentile(out, [2.5, 97.5]), len(names)


def info_bits(table):
    rows = [sum(r) for r in table]
    cols = [sum(c) for c in zip(*table)]
    n = sum(rows)
    mi = sum(x / n * math.log2(n * x / (rows[i] * cols[j]))
             for i, row in enumerate(table) for j, x in enumerate(row) if x)
    ent = -sum(r / n * math.log2(r / n) for r in rows if r)
    return ent, mi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="../data")
    ap.add_argument("--pdb", default="../structures")
    ap.add_argument("--counts", default="../data/phi_counts.csv")
    args = ap.parse_args()

    with open(os.path.join(args.data, "protein_map.csv"), newline="") as fh:
        proteins = {r["pdb"].upper(): r["protein"] for r in csv.DictReader(fh)}
    fam_src = json.load(open(os.path.join(args.data, "mpnn_sequences.json")))
    strata = {k: (v.get("fam") or "solo:" + k) for k, v in fam_src.items()
              if isinstance(v, dict)}

    out_rows = []
    for label, fn, dch in (("ESM-IF", "esmif_results.json", None),
                           ("ProteinMPNN", "mpnn_sequences.json", "A")):
        per, skipped = collect(os.path.join(args.data, fn), args.pdb, dch)
        if skipped["no coordinate file"]:
            raise SystemExit(
                f"{label}: {skipped['no coordinate file']} eligible records have no "
                f"coordinate file in {args.pdb}. Run fetch_structures.py first. "
                f"Refusing to write a partial counts table.")
        if not per:
            raise SystemExit(f"{label}: no eligible structures.")
        tl = {k: tally(v) for k, v in per.items()}
        a, deficit, std, raw, w, (rgp, rop, rgn, ron) = summarise(list(tl.values()))
        pGn, pGh, pOn, pOh, nGn, nGh, nOn, nOh = a
        npos, nneg = pGn + pOn, nGn + nOn

        # residues proposed where the native residue is not glycine
        prop_pos = Counter(p for v in per.values() for phi, nat, p in v
                           if phi > 0 and nat != "G")
        hit_pos = Counter(p for v in per.values() for phi, nat, p in v
                          if phi > 0 and nat != "G" and p == nat)
        fp_pos = prop_pos["G"]
        fp_neg = sum(1 for v in per.values() for phi, nat, p in v
                     if phi <= 0 and nat != "G" and p == "G")
        nat_asn_pos = sum(1 for v in per.values() for phi, nat, p in v
                          if phi > 0 and nat == "N")

        print(f"=== {label} | {len(per)} eligible structures, {npos + nneg} positions ===")
        print("  skipped: " + ", ".join(f"{v} {k}" for k, v in skipped.most_common()))
        print(f"  positive phi n={npos}  native Gly {pGn} ({100*pGn/npos:.1f}%)  recovery {100*(pGh+pOh)/npos:.1f}%")
        print(f"  negative phi n={nneg}  native Gly {nGn} ({100*nGn/nneg:.1f}%)  recovery {100*(nGh+nOh)/nneg:.1f}%")
        print(f"  glycine recall        {100*rgp:.1f}% / {100*rgn:.1f}%")
        print(f"  non-glycine recovery  {100*rop:.1f}% ({pOh}/{pOn}) / {100*ron:.1f}% ({nOh}/{nOn})")
        print(f"  non-glycine deficit   {deficit:+.2f} points")
        print(f"  raw gap {raw:+.2f}  standardised to {w:.2f}% Gly = {std:+.2f}")
        print(f"  groups tie at {100*(ron-rop)/((rgp-rgn)+(ron-rop)):.1f}% glycine")
        tp, fn_, fp, tn = pGh, pGn - pGh, fp_pos, pOn - fp_pos
        ent, mi = info_bits([[tp, fn_], [fp, tn]])
        print(f"  binary at positive phi: TP {tp} FN {fn_} FP {fp} TN {tn}")
        print(f"    accuracy {100*(tp+tn)/npos:.1f}%  majority baseline {100*max(pGn,pOn)/npos:.1f}%")
        print(f"    entropy {ent:.4f} bits  mutual information {mi:.4f} bits")
        print(f"  glycine proposed at non-glycine positions: {100*fp_pos/pOn:.1f}% positive, "
              f"{100*fp_neg/nOn:.1f}% negative")
        top = [(r, n) for r, n in prop_pos.most_common(4)]
        print("  most proposed at positive-phi non-glycine positions: " +
              ", ".join(f"{r} {n}/{pOn} (correct {hit_pos[r]})" for r, n in top))
        print(f"  native asparagine at positive phi: {nat_asn_pos} of {npos}")
        print(f"  errors among positive-phi non-glycines: {pOn - pOh}; "
              f"asparagine accounts for {prop_pos['N'] - hit_pos['N']}")
        missing = [k for k in tl if k.upper() not in proteins]
        if missing:
            raise SystemExit(
                f"{label}: {len(missing)} structures are absent from "
                f"protein_map.csv: {', '.join(sorted(missing))}. "
                f"Run build_protein_map.py first.")
        schemes = (("protein", {k: proteins[k.upper()] for k in tl}, ""),
                   ("structure", {k: k for k in tl}, ""),
                   ("sampling stratum", {k: strata.get(k, k) for k in tl},
                    "  sensitivity only"))
        for key, units, note in schemes:
            (dlo, dhi), (slo, shi), nunits = interval(tl, units)
            flag = "excludes zero" if slo > 0 or shi < 0 else "INCLUDES ZERO"
            print(f"  by {key} ({nunits} units): deficit [{dlo:+.2f}, {dhi:+.2f}]  "
                  f"standardised [{slo:+.2f}, {shi:+.2f}] {flag}{note}")

        # Sensitivity: take proline out of the non-glycine group as well, so
        # that neither residue with a distinctive phi distribution remains.
        pro = proline_counts(os.path.join(args.data, "proline_counts.csv"), label)
        if set(pro) >= set(tl):
            res = {k: [tl[k][2] - pro[k][0], tl[k][3] - pro[k][1],
                       tl[k][6] - pro[k][2], tl[k][7] - pro[k][3]] for k in tl}
            bad = [k for k, v in res.items()
                   if min(v) < 0 or v[1] > v[0] or v[3] > v[2]]
            if bad:
                raise SystemExit(f"{label}: proline counts exceed the "
                                 f"non-glycine totals for {', '.join(bad)}.")
            units = {k: proteins[k.upper()] for k in res}
            (lo, hi), n = pro_interval(res, units)
            t = [sum(x) for x in zip(*res.values())]
            d = 100 * (t[1] / t[0] - t[3] / t[2])
            flag = "excludes zero" if lo > 0 or hi < 0 else "INCLUDES ZERO"
            print(f"  excluding glycine and proline ({n} proteins): "
                  f"{d:+.2f} points [{lo:+.2f}, {hi:+.2f}] {flag}")
        print()
        for pdb, c in sorted(tl.items()):
            out_rows.append([pdb, label, proteins[pdb.upper()],
                             strata.get(pdb, "")] + c)

    models = {r[1] for r in out_rows}
    if models != {"ESM-IF", "ProteinMPNN"}:
        raise SystemExit(f"Expected both models, got {sorted(models)}. "
                         f"Leaving {args.counts} untouched.")
    tmp = args.counts + ".tmp"
    with open(tmp, "w", newline="") as fh:
        wri = csv.writer(fh)
        wri.writerow(["pdb", "model", "protein", "sampling_stratum",
                      "posG", "posGhits", "posOther", "posOtherHits",
                      "negG", "negGhits", "negOther", "negOtherHits"])
        wri.writerows(out_rows)
    os.replace(tmp, args.counts)
    print(f"wrote {args.counts} ({len(out_rows)} rows)")


if __name__ == "__main__":
    main()
