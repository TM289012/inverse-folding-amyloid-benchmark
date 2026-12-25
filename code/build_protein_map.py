"""
Build the PDB-to-protein map used for protein-clustered resampling, and
recompute the equal-protein mean recovery from it.

The Amyloid Atlas protein name is the starting point. It is not usable as a
grouping key directly, because the same protein appears under several names:
tau appears under nine Atlas names and amyloid-beta under ten. Grouping on the
raw name would treat these as independent proteins and understate the
dependence between structures.

The normalization below is a fixed, ordered list of regular expressions applied
to the lowercased Atlas name. The first rule that matches assigns the canonical
protein. Patterns are anchored at word boundaries, because plain substring
matching merges distinct proteins: "apolipoprotein a-i" is a prefix of both
"Apolipoprotein A-II" and "Apolipoprotein A-IV", which are different gene
products. Any name matching no rule keeps its own Atlas name, so it forms its
own group rather than being pooled into a catch-all. The rules and the
resulting map are both written out, so a reader can check every assignment.

One accession reaches the regular expressions with no Atlas name at all, and
the SUPERSEDED table below resolves it from the PDB record instead. See its
comment.

    python3 build_protein_map.py --data ../data --out ../data/protein_map.csv
"""
import argparse
import csv
import json
import os
import re
from collections import Counter

import numpy as np

DRAWS, SEED = 10000, 37

# (canonical protein, regular expressions identifying it), first match wins.
# Patterns are matched against the lowercased Atlas name. Word boundaries are
# required so that one protein's name cannot absorb a longer, different one.
RULES = [
    ("Tau",                      [r"microtubule-associated", r"\btau\b",
                                  r"tau-[def]\b", r"fetal-tau"]),
    ("Alpha-synuclein",          [r"synuclein"]),
    ("Amyloid-beta",             [r"amyloid-beta", r"amyloid beta", r"beta-amyloid",
                                  r"\ba4 protein\b", r"\bp3\(40\)"]),
    ("Islet amyloid polypeptide", [r"islet amyloid"]),
    ("Transthyretin",            [r"transthyretin"]),
    ("TMEM106B",                 [r"transmembrane protein 106b", r"\btmem106b\b"]),
    ("Prion protein",            [r"\bprion\b"]),
    ("TDP-43",                   [r"tar dna-binding"]),
    ("TAF15",                    [r"tata-binding protein-associated factor"]),
    ("Immunoglobulin light chain", [r"immunoglobulin light chain"]),
    ("SOD1",                     [r"superoxide dismutase"]),
    ("CHCHD10/CHCHD2",           [r"coiled-coil-helix"]),
    ("Serum amyloid A",          [r"serum amyloid a"]),
    ("RIPK",                     [r"receptor-interacting serine"]),
    ("eRF3/GSPT1",               [r"peptide chain release factor"]),
    ("Nup98",                    [r"nuclear pore complex"]),
    ("Beta-2-microglobulin",     [r"beta-2-microglobulin"]),
    ("hnRNP",                    [r"heterogeneous nuclear ribonucleoprotein"]),
    ("Apolipoprotein A-I",       [r"apolipoprotein a-i(?!i|v)\b"]),
    ("Apolipoprotein A-II",      [r"apolipoprotein a-ii\b"]),
    ("Apolipoprotein A-IV",      [r"apolipoprotein a-iv\b"]),
    ("FUS",                      [r"rna-binding protein fus"]),
]

# Accessions the RCSB PDB has made obsolete, each mapped to the entry that
# supersedes it. The Amyloid Atlas carries no protein name for an obsolete
# accession, so its entry arrives here as "?" and no rule above can match it.
# Left alone it would form a group of its own and be counted as a protein that
# appears nowhere else. 8ADE carries the record "SPRSDE 15-MAR-23 8ADE 7Z40",
# and the two entries hold the same 92-residue transthyretin chain A. Both are
# kept with their own scores, since they are separate depositions refined from
# the same specimen, but they share one group, because they are one protein.
SUPERSEDED = {"7Z40": "8ADE"}


def canonical(name):
    low = (name or "").lower()
    for protein, patterns in RULES:
        if any(re.search(pat, low) for pat in patterns):
            return protein
    return name or "unnamed"


def cohort(data_dir):
    """The 732 benchmark structures, with their Atlas names."""
    atlas = json.load(open(os.path.join(data_dir, "atlas_results.json")))
    saw = json.load(open(os.path.join(data_dir, "sawaya30_results.json")))
    keep = lambda v: (isinstance(v, dict) and v.get("mpnn") is not None
                      and v.get("npos", 0) >= 15)
    rows = []
    for src, origin in ((atlas, "atlas"), (saw, "converted")):
        for pdb, v in src.items():
            if not keep(v):
                continue
            ref = atlas.get(pdb) or atlas.get(pdb.upper()) or {}
            rec = v.get("mpnn")
            name = ref.get("prot", "")
            heir = SUPERSEDED.get(pdb.upper())
            if heir:
                heir_ref = atlas.get(heir) or atlas.get(heir.upper()) or {}
                protein = canonical(heir_ref.get("prot", ""))
            else:
                protein = canonical(name)
            rows.append({
                "pdb": pdb.upper(),
                "origin": origin,
                "atlas_name": name,
                "protein": protein,
                "recovery": rec * 100 if rec <= 1.5 else rec,
            })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="../data")
    ap.add_argument("--out", default="../data/protein_map.csv")
    args = ap.parse_args()

    rows = cohort(args.data)
    print(f"cohort: {len(rows)} structures "
          f"({sum(r['origin']=='converted' for r in rows)} converted entries)")

    groups = {}
    for r in rows:
        groups.setdefault(r["protein"], []).append(r["recovery"])
    print(f"distinct Atlas names: {len({r['atlas_name'] for r in rows})}")
    print(f"canonical proteins after normalization: {len(groups)}")
    by_pdb = {r["pdb"]: r for r in rows}
    for old, new in SUPERSEDED.items():
        if old in by_pdb:
            print(f"obsolete accession {old} (Atlas name "
                  f"{by_pdb[old]['atlas_name']!r}) grouped under "
                  f"{by_pdb[old]['protein']} with its successor {new}"
                  f"{'' if new in by_pdb else ', which is not in the cohort'}")

    rec = np.array([r["recovery"] for r in rows])
    print(f"\nstructure-weighted mean  {rec.mean():.2f}%  (n = {len(rec)})")
    per_protein = np.array([np.mean(v) for v in groups.values()])
    print(f"equal-protein mean       {per_protein.mean():.2f}%  "
          f"(n = {len(per_protein)} proteins)")

    # The globular references are resampled individually under both schemes,
    # since each is a different protein. Only the unit of resampling in the
    # fibril cohort changes between them.
    glo = json.load(open(os.path.join(args.data, "globular60.json")))
    ref = np.array([v["rec"] * 100 for v in glo.values()])
    print(f"globular references      {ref.mean():.2f}%  (n = {len(ref)})")
    print(f"class difference         {ref.mean() - rec.mean():+.2f} points")

    names = list(groups)

    def draw(unit):
        """95% intervals for the fibril mean and the class difference."""
        rng = np.random.default_rng(SEED)
        means, gaps = [], []
        for _ in range(DRAWS):
            if unit == "structures":
                m = rng.choice(rec, len(rec)).mean()
            else:
                m = np.mean([v for n in rng.choice(names, len(names))
                             for v in groups[n]])
            means.append(m)
            gaps.append(rng.choice(ref, len(ref)).mean() - m)
        return (np.percentile(means, [2.5, 97.5]),
                np.percentile(gaps, [2.5, 97.5]))

    (ms, gs), (mp, gp) = draw("structures"), draw("proteins")
    print(f"\n{'':24}{'fibril mean':>22}{'class difference':>24}")
    for label, m, g in (("resampling structures", ms, gs),
                        ("resampling proteins", mp, gp)):
        print(f"  {label:<22}{f'[{m[0]:.2f}, {m[1]:.2f}]':>22}"
              f"{f'[{g[0]:.2f}, {g[1]:.2f}]':>24}")
    wm = (mp[1] - mp[0]) / (ms[1] - ms[0])
    wg = (gp[1] - gp[0]) / (gs[1] - gs[0])
    print(f"  {'widening on clustering':<22}{f'{wm:.1f} times':>22}"
          f"{f'{wg:.1f} times':>24}")

    top = Counter(r["protein"] for r in rows).most_common(8)
    print("\nlargest groups:")
    for p, n in top:
        print(f"   {n:4}  {p}")
    two = sum(n for p, n in top[:2])
    print(f"the two largest account for {two} of {len(rows)} "
          f"({100*two/len(rows):.1f}%)")

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pdb", "origin", "atlas_name", "protein", "recovery_percent"])
        for r in sorted(rows, key=lambda r: r["pdb"]):
            w.writerow([r["pdb"], r["origin"], r["atlas_name"], r["protein"],
                        f"{r['recovery']:.4f}"])
    print(f"\nwrote {args.out} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
