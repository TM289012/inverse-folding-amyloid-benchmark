# =============================================================================
# Symmetric homo-oligomer control for the recovery benchmark
#
# Question: how much of the 9.81-point amyloid-globular gap is fold class, and
# how much is assembly context? Fibrils are many identical chains in register,
# scored all-chains-designed. The globular reference is 52 monomers and 8
# multi-chain structures that were never selected as a control.
#
# This runs ProteinMPNN on symmetric homo-oligomers under the identical
# configuration and reports where they land.
#
# IMPORTANT: the candidate list below is a guess. The script VERIFIES that each
# structure really is a symmetric homo-oligomer before using it, and silently
# drops the ones that are not, so a wrong guess costs nothing. Aim is 15 that
# pass; ~30 candidates are listed so that is comfortable.
#
# Runtime: CPU is fine. Expect 10-20 minutes.
# =============================================================================

# ---- CELL 1 : setup -------------------------------------------------------
!git clone -q https://github.com/dauparas/ProteinMPNN.git 2>/dev/null || true
!pip -q install biopython 2>&1 | tail -1
import os, json, warnings
warnings.filterwarnings("ignore")
os.makedirs("oligo_pdb", exist_ok=True)
os.makedirs("oligo_out", exist_ok=True)
print("ok")


# ---- CELL 2 : download and verify ----------------------------------------
import urllib.request, collections
from Bio.PDB import PDBParser, PPBuilder

# Candidates: small symmetric homo-oligomers, none of them in the existing 60.
CANDIDATES = [
    "2ZTA", "1ROP", "1ARR", "1IL8", "1HHP", "2WRP", "1UTG", "1TNF",
    "1SLT", "1MSB", "2CRO", "1COI", "1BBH", "1AQ5", "1B8Z", "1QGK",
    "1A6S", "1JKZ", "1KHM", "1M6T", "1OSP", "1PHO", "1QFE", "1SMT",
    "1T3Q", "1VQB", "1XY1", "2HHM", "3SSI", "1CZT",
]

EXISTING_60 = set("""1UBQ 1CRN 2GB1 1PGB 5PTI 1BPI 1SHG 2CI2 1ENH 3CHY 1MJC 2LZM 1LYZ
1CSP 1FKB 1HRC 1IGD 1PIN 1TEN 1TIT 1VII 2ACY 1AKI 1BDD 1CBS 1DIV 1E0L 1FNA 1IFC
1L2Y 1MBA 1NYF 1OPD 1PHT 1POH 1PRB 1QYS 1RNB 1SRL 1TIG 1WIT 1YCC 256B 2ABD 2PTL
2RN2 2TRX 3EBX 5CYT 1A2P 1AEY 1LMB 1RA9 1STN 1TTG 1URN 2AIT 4ICB 1BEB 1HZ6""".split())

parser, ppb = PDBParser(QUIET=True), PPBuilder()
kept, rejected = [], []

for pdb in CANDIDATES:
    if pdb in EXISTING_60:
        rejected.append((pdb, "already in the 60")); continue
    path = f"oligo_pdb/{pdb}.pdb"
    if not os.path.exists(path):
        try:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb}.pdb", path)
        except Exception as e:
            rejected.append((pdb, f"download failed")); continue
    try:
        model = next(parser.get_structure(pdb, path).get_models())
    except Exception:
        rejected.append((pdb, "parse failed")); continue

    seqs = {}
    for ch in model:
        s = "".join(str(pp.get_sequence()) for pp in ppb.build_peptides(ch))
        if s: seqs[ch.id] = s
    if len(seqs) < 2:
        rejected.append((pdb, f"only {len(seqs)} chain(s)")); continue
    uniq = set(seqs.values())
    if len(uniq) != 1:
        rejected.append((pdb, f"{len(uniq)} distinct chain sequences, not homomeric")); continue
    L = len(next(iter(uniq)))
    if L < 15:
        rejected.append((pdb, f"chain only {L} residues")); continue
    if L * len(seqs) > 1500:
        rejected.append((pdb, f"{L*len(seqs)} residues, over the 1500 cap")); continue
    kept.append(dict(pdb=pdb, nchains=len(seqs), chain_len=L, total=L*len(seqs)))

print(f"VERIFIED SYMMETRIC HOMO-OLIGOMERS: {len(kept)}")
for k in kept:
    print(f"   {k['pdb']}  {k['nchains']} identical chains x {k['chain_len']} res = {k['total']}")
print(f"\nrejected ({len(rejected)}):")
for p, why in rejected:
    print(f"   {p}: {why}")

if len(kept) < 10:
    print("\n!! fewer than 10 passed. Add more candidates before running CELL 3.")


# ---- CELL 3 : run ProteinMPNN, identical configuration -------------------
# Matches the paper exactly: v_48_002, greedy (temp 1e-4), one sequence per
# target, seed 37, ALL chains designed, no --pdb_path_chains.
import shutil
shutil.rmtree("oligo_in", ignore_errors=True); os.makedirs("oligo_in")
for k in kept:
    shutil.copy(f"oligo_pdb/{k['pdb']}.pdb", "oligo_in/")

!python ProteinMPNN/helper_scripts/parse_multiple_chains.py \
    --input_path=oligo_in --output_path=oligo_parsed.jsonl

!python ProteinMPNN/protein_mpnn_run.py \
    --jsonl_path oligo_parsed.jsonl \
    --out_folder oligo_out \
    --model_name v_48_002 \
    --sampling_temp 0.0001 \
    --num_seq_per_target 1 \
    --seed 37 \
    --batch_size 1
print("done")


# ---- CELL 4 : score and compare ------------------------------------------
import glob, re, numpy as np

def read_fa(path):
    """ProteinMPNN writes the native as record 0 and the design as record 1."""
    recs, cur = [], None
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            cur = []; recs.append(cur)
        elif cur is not None:
            cur.append(line)
    return ["".join(r) for r in recs]

rows = []
for fa in sorted(glob.glob("oligo_out/seqs/*.fa")):
    pdb = os.path.basename(fa).split(".")[0].upper()
    seqs = read_fa(fa)
    if len(seqs) < 2: continue
    nat, des = seqs[0].replace("/", ""), seqs[1].replace("/", "")
    L = min(len(nat), len(des))
    pairs = [(nat[i], des[i]) for i in range(L) if nat[i] not in "X-" and des[i] not in "X-"]
    if len(pairs) < 15: continue
    tot = len(pairs)
    cor = sum(1 for a, b in pairs if a == b)
    gp_pos = sum(1 for a, _ in pairs if a in "GP")
    gp_cor = sum(1 for a, b in pairs if a in "GP" and a == b)
    meta = next(k for k in kept if k["pdb"] == pdb)
    rows.append(dict(pdb=pdb, nchains=meta["nchains"], n=tot, rec=cor / tot,
                     gp_frac=gp_pos / tot, gp_share=gp_cor / cor if cor else float("nan"),
                     rec_excl=(cor - gp_cor) / (tot - gp_pos) if tot > gp_pos else float("nan")))

print(f"{'PDB':6} {'chains':>6} {'pos':>5} {'recovery':>9} {'Gly+Pro share':>14}")
for r in sorted(rows, key=lambda x: -x["rec"]):
    print(f"{r['pdb']:6} {r['nchains']:6d} {r['n']:5d} {100*r['rec']:8.2f}% {100*r['gp_share']:13.1f}%")

rec = np.array([r["rec"] for r in rows])
print(f"\n{'='*58}\nHOMO-OLIGOMER CONTROL   n = {len(rows)}")
print(f"  mean recovery              {100*rec.mean():.2f}%   (sd {100*rec.std(ddof=1):.2f})")
print(f"  excluding Gly and Pro      {100*np.nanmean([r['rec_excl'] for r in rows]):.2f}%")
print(f"  Gly+Pro share of correct   {100*np.nanmean([r['gp_share'] for r in rows]):.2f}%")
print(f"\nAGAINST THE PAPER'S NUMBERS")
print(f"  globular monomers (n=52)       45.66%")
print(f"  globular, all 60               46.81%")
print(f"  >> this control                {100*rec.mean():.2f}%")
print(f"  amyloid fibrils (n=732)        37.00%")
print(f"\nREAD IT LIKE THIS")
print(f"  near 45-47%  -> assembly context is not inflating recovery.")
print(f"                  The 9.81-point gap is fold class. Put this in Results")
print(f"                  as a declared control.")
print(f"  well above    -> part of the gap is context, not fold. Narrow the")
print(f"                  claim: the comparison shows the confound is larger on")
print(f"                  fibrils than on the class these methods are normally")
print(f"                  evaluated on, without isolating fold as the cause.")
print(f"  below 40%     -> unexpected. Do not write anything until we work out why.")

json.dump(rows, open("oligomer_control_results.json", "w"), indent=1)
print("\nsaved oligomer_control_results.json  (download it and send it to me)")
