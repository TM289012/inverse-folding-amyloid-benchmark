# =============================================================================
# Rebuild the two analyses whose raw outputs are no longer in the folder.
#
#   A. The checkpoint comparison that justifies your configuration.
#      Paper: v_48_002 greedy beats v_48_020 at T=0.1 by 3.68 points,
#      t = 3.09, better on 21 of 27.
#
#   B. The environment-sensitivity result, currently written as a PyTorch
#      version change across 28 structures. See the note at CELL B before you
#      run it: this rebuilds it as CPU against GPU, which tests the same thing
#      and is reproducible in one session, but it is NOT the same experiment
#      and the text has to change to match.
#
# The 27 structures are a declared random sample, numpy default_rng(37) over
# the sorted 732. You can state that rule in Methods, which is cleaner than
# the original undeclared 27.
#
# Runtime: A is ~10 min on CPU. B needs a GPU runtime.
# =============================================================================

SAMPLE = ["2LMQ","6N37","6N3C","6W0O","7NCG","7P6B","7QKH","7QWL","7SAS","7UMQ",
          "7YKW","8H03","8OL2","8Q8Y","8RQM","8X5H","9AXZ","9B4M","9BXO","9BXQ",
          "9HC7","9JHG","9JHH","9K8T","9LIY","9R2F","9TKI"]

# ---- CELL 0 : setup -------------------------------------------------------
!git clone -q https://github.com/dauparas/ProteinMPNN.git 2>/dev/null || true
import os, json, glob, shutil, urllib.request, math
import numpy as np
import torch
print("torch", torch.__version__, "| cuda available:", torch.cuda.is_available())

os.makedirs("ck_pdb", exist_ok=True)
got, missing = [], []
for p in SAMPLE:
    f = f"ck_pdb/{p}.pdb"
    if not os.path.exists(f):
        try: urllib.request.urlretrieve(f"https://files.rcsb.org/download/{p}.pdb", f)
        except Exception: missing.append(p); continue
    got.append(p)
print(f"downloaded {len(got)} of {len(SAMPLE)}")
if missing: print("  missing (mmCIF-only, drop them and say so):", missing)

!python ProteinMPNN/helper_scripts/parse_multiple_chains.py \
    --input_path=ck_pdb --output_path=ck_parsed.jsonl
print("parsed")


# ---- CELL A : checkpoint comparison --------------------------------------
def run(tag, model, temp, seed=37, force_cpu=False):
    """ProteinMPNN has no --device flag; it takes cuda:0 if torch sees a GPU.
    Hiding the GPU with CUDA_VISIBLE_DEVICES is the way to force CPU."""
    out = f"ck_out_{tag}"
    shutil.rmtree(out, ignore_errors=True)
    env = 'CUDA_VISIBLE_DEVICES="" ' if force_cpu else ""
    cmd = (f"{env}python ProteinMPNN/protein_mpnn_run.py "
           f"--jsonl_path ck_parsed.jsonl --out_folder {out} "
           f"--model_name {model} --sampling_temp {temp} "
           f"--num_seq_per_target 1 --seed {seed} --batch_size 1")
    code = os.system(cmd + " > /tmp/mpnn.log 2>&1")
    if code != 0 or not glob.glob(f"{out}/seqs/*.fa"):
        print(f"  !! run '{tag}' produced nothing. Last lines of /tmp/mpnn.log:")
        print("".join(open("/tmp/mpnn.log").readlines()[-12:]))
    return out

def score(folder):
    """per-structure recovery from ProteinMPNN's fasta output"""
    res = {}
    for fa in sorted(glob.glob(f"{folder}/seqs/*.fa")):
        pdb = os.path.basename(fa).split(".")[0].upper()
        recs, cur = [], None
        for line in open(fa):
            line = line.rstrip()
            if line.startswith(">"): cur = []; recs.append(cur)
            elif cur is not None: cur.append(line)
        seqs = ["".join(r).replace("/", "") for r in recs]
        if len(seqs) < 2: continue
        nat, des = seqs[0], seqs[1]
        L = min(len(nat), len(des))
        pairs = [(nat[i], des[i]) for i in range(L)
                 if nat[i] not in "X-" and des[i] not in "X-"]
        if len(pairs) < 15: continue
        res[pdb] = sum(1 for a, b in pairs if a == b) / len(pairs)
    return res

print("running v_48_002 greedy ...");      a = score(run("002g", "v_48_002", "0.0001"))
print("running v_48_020 at T = 0.1 ...");  b = score(run("020t", "v_48_020", "0.1"))

common = sorted(set(a) & set(b))
x = np.array([a[k] for k in common]); y = np.array([b[k] for k in common])
d = x - y
t = d.mean() / (d.std(ddof=1) / math.sqrt(len(d)))
print(f"\n{'='*60}\nCHECKPOINT COMPARISON   n = {len(common)}")
print(f"  v_48_002 greedy     {100*x.mean():.2f}%")
print(f"  v_48_020 at T=0.1   {100*y.mean():.2f}%")
print(f"  difference          {100*d.mean():+.2f} points   (paper: +3.68)")
print(f"  paired t            {t:.2f}                (paper: 3.09)")
print(f"  002 better on       {int((d>0).sum())} of {len(d)}   (paper: 21 of 27)")
json.dump({"per_structure": {k: [a[k], b[k]] for k in common},
           "diff": float(d.mean()), "t": float(t),
           "better_on": int((d > 0).sum()), "n": len(d)},
          open("checkpoint_comparison.json", "w"), indent=1)
print("saved checkpoint_comparison.json")


# ---- CELL B : environment sensitivity ------------------------------------
# NOTE BEFORE RUNNING. The paper currently claims a PyTorch *version* change.
# Rebuilding that needs two runtimes with two torch versions and a restart in
# between, and the original outputs are gone either way. This runs the same
# structures on CPU and on GPU instead, with every other input identical.
# It tests the same proposition, that greedy decoding is not bit-stable across
# environments, and it is reproducible in one session. If it shows drift you
# must rewrite the subsection to describe a CPU/GPU comparison, not a version
# change. If it shows none, cut the subsection: you cannot support the claim.
# Needs a GPU runtime (Runtime > Change runtime type > T4).

if not torch.cuda.is_available():
    print("No GPU. Switch the runtime to T4 and re-run this cell.")
else:
    print("running on CPU ..."); cpu = score(run("cpu", "v_48_002", "0.0001", force_cpu=True))
    print("running on GPU ..."); gpu = score(run("gpu", "v_48_002", "0.0001"))
    common = sorted(set(cpu) & set(gpu))
    if not common:
        raise SystemExit("Both runs produced nothing. Check /tmp/mpnn.log above.")
    dd = np.array([100 * (gpu[k] - cpu[k]) for k in common])
    print(f"\n{'='*60}\nENVIRONMENT SENSITIVITY, CPU vs GPU   n = {len(common)}")
    print(f"  identical on            {int((dd == 0).sum())} of {len(dd)} structures")
    print(f"  largest shift           {np.abs(dd).max():.2f} points   (paper: 8.6)")
    print(f"  mean shift              {dd.mean():+.2f} points   (paper: -1.09)")
    print(f"  moved by > 2 points     {int((np.abs(dd) > 2).sum())} of {len(dd)}   (paper: 13 of 28)")
    json.dump({k: [cpu[k], gpu[k]] for k in common},
              open("environment_sensitivity.json", "w"), indent=1)
    print("saved environment_sensitivity.json")
    if (dd == 0).all():
        print("\n  >> No drift. The subsection is not supportable as written. Cut it.")
