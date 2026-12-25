"""
Download the coordinate files required by the dihedral analysis.

Structures are not redeposited in this repository, as they are publicly
available from the RCSB PDB. This script retrieves only the entries that the
dihedral analysis requires, currently 149 files, and writes them to
../structures/. The exact count is derived from the result files rather than
fixed here, and is printed before the downloads begin.

Each downloaded file is compared against the MD5 checksum recorded in
data/atlas_results.json, so a reader can confirm that a freshly retrieved entry
matches the one scored in the manuscript. The Atlas records a checksum for 708
of the 732 benchmark entries, and the 24 entries converted from mmCIF carry
none, so a few downloads are reported as unverified rather than as matching.
Entries available only in mmCIF format are reported and skipped, consistent
with the inclusion criteria.

An entry revised at the RCSB since the manuscript was scored will download
cleanly and report a changed MD5. That is a real difference in the coordinates,
not a fault in the download, and the reported recovery for such an entry may
not reproduce exactly.

    python3 fetch_structures.py --data ../data --out ../structures
"""
import argparse
import hashlib
import json
import os
import time
import urllib.error
import urllib.request

AASET = set("ACDEFGHIKLMNPQRSTVWY")
URL = "https://files.rcsb.org/download/{}.pdb"


def wanted(data_dir):
    """PDB IDs with a usable native/designed pair in either model's results."""
    ids = set()
    for fn in ("esmif_results.json", "mpnn_sequences.json"):
        path = os.path.join(data_dir, fn)
        if not os.path.exists(path):
            continue
        for pdb, v in json.load(open(path)).items():
            if not isinstance(v, dict) or v.get("status") != "ok":
                continue
            nat, seq = v.get("nat"), v.get("seq")
            if not nat or not seq or len(nat) != len(seq):
                continue
            if set(nat) <= AASET and set(seq) <= AASET:
                ids.add(pdb.upper())
    return sorted(ids)


def md5_table(data_dir):
    path = os.path.join(data_dir, "atlas_results.json")
    if not os.path.exists(path):
        return {}
    return {k.upper(): v["md5"]
            for k, v in json.load(open(path)).items()
            if isinstance(v, dict) and v.get("md5")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="../data")
    ap.add_argument("--out", default="../structures")
    ap.add_argument("--pause", type=float, default=0.4,
                    help="seconds between requests, to be polite to RCSB")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    ids = wanted(args.data)
    known = md5_table(args.data)
    print(f"{len(ids)} entries needed\n")

    got = missing = mismatched = unchecked = 0
    for pdb in ids:
        dest = os.path.join(args.out, f"{pdb}.pdb")
        if os.path.exists(dest):
            cached = hashlib.md5(open(dest, "rb").read()).hexdigest()
            if pdb not in known:
                print(f"  {pdb}  already present, no recorded checksum")
                unchecked += 1
            elif known[pdb] != cached:
                print(f"  {pdb}  cached copy MD5 DIFFERS from the manuscript")
                mismatched += 1
            else:
                print(f"  {pdb}  already present, checksum verified")
            got += 1
            continue
        try:
            with urllib.request.urlopen(URL.format(pdb), timeout=60) as r:
                blob = r.read()
        except urllib.error.HTTPError as e:
            print(f"  {pdb}  NOT AVAILABLE as PDB ({e.code}); "
                  f"mmCIF-only entries are excluded by the manuscript's "
                  f"criteria")
            missing += 1
            time.sleep(args.pause)
            continue
        except Exception as e:
            print(f"  {pdb}  failed: {e}")
            missing += 1
            time.sleep(args.pause)
            continue

        with open(dest, "wb") as fh:
            fh.write(blob)
        digest = hashlib.md5(blob).hexdigest()
        if pdb not in known:
            print(f"  {pdb}  downloaded, no recorded checksum to compare")
            unchecked += 1
        elif known[pdb] != digest:
            print(f"  {pdb}  downloaded, MD5 DIFFERS from the manuscript "
                  f"(entry may have been revised since)")
            mismatched += 1
        else:
            print(f"  {pdb}  downloaded")
        got += 1
        time.sleep(args.pause)

    print(f"\n{got} available, {missing} unavailable, "
          f"{mismatched} with a changed MD5, {unchecked} with none recorded")
    print(f"Now run:  python3 phi_analysis.py --data {args.data} "
          f"--pdb {args.out} --counts {args.data}/phi_counts.csv")


if __name__ == "__main__":
    main()
