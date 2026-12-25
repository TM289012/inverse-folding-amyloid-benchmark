# ==========================================================================
# RE-RUN ProteinMPNN, SAVING THE DESIGNED SEQUENCES
#
# The original run stored only the recovery number. To test whether MPNN
# shows the same backbone-reading behaviour as ESM-IF (glycine 77%, proline
# 83%, everything else near chance), we need the actual sequences.
#
# Runs on the SAME 154-structure stratified subsample as the ESM-IF run
# (<=10 per family, seed 37), so the two methods are compared on identical
# structures. Fast: greedy, 1 sequence per target, CPU is fine.
#
# RESUMABLE. Re-run until ALL DONE.
# ==========================================================================

MAX_MINUTES = 40
PER_FAMILY  = 10
SEED        = 37

import os, sys, json, time, random, re, subprocess, urllib.request
T0 = time.time()
os.chdir('/content')

SAVE = '/content/mpnn_sequences.json'
BASE = '/content/atlas_results.json'
try:
    from google.colab import drive
    if not os.path.isdir('/content/drive'):
        drive.mount('/content/drive')
    dd = '/content/drive/MyDrive/amyloid_benchmark'
    os.makedirs(dd, exist_ok=True)
    SAVE, BASE = f'{dd}/mpnn_sequences.json', f'{dd}/atlas_results.json'
except Exception:
    print('Drive not mounted (progress lost on runtime reset)')

if not os.path.exists(BASE):
    sys.exit(f'need {BASE} first')
base = json.load(open(BASE))

if not os.path.isdir('/content/ProteinMPNN'):
    subprocess.run(['git', 'clone', 'https://github.com/dauparas/ProteinMPNN.git'], check=True)
MPNN = '/content/ProteinMPNN/protein_mpnn_run.py'
assert os.path.exists(MPNN), 'ProteinMPNN did not clone'

# ---------- identical subsample rule to the ESM-IF run ----------
def fam(p):
    s = (p or '').lower()
    for key, name in [('tau','Tau'),('microtubule-associated','Tau'),('synuclein','a-syn'),
                      ('amyloid-beta','Abeta'),('amyloid beta','Abeta'),('beta-amyloid','Abeta'),
                      ('a4 protein','Abeta'),('p3(40)','Abeta'),('islet amyloid','IAPP'),
                      ('serum amyloid a','SAA'),('amyloid protein a','SAA'),('transthyretin','TTR'),
                      ('prion','Prion'),('microglobulin','b2m'),('tar dna-binding','TDP43'),
                      ('transmembrane protein 106','TMEM106B'),('tmem106','TMEM106B'),
                      ('immunoglob','IgLC'),('light chain','IgLC'),('superoxide dismutase','SOD1'),
                      ('heterogeneous nuclear','hnRNP'),('tata-binding','TAF15'),
                      ('apolipoprotein','ApoA'),('lysozyme','Lysozyme'),
                      ('receptor-interacting','RIPK')]:
        if key in s:
            return name
    return 'other'

allk = sorted(k for k, v in base.items()
              if v.get('status') == 'ok' and v.get('npos', 0) >= 15)
by = {}
for k in allk:
    by.setdefault(fam(base[k]['prot']), []).append(k)
rng = random.Random(SEED)
targets = []
for f in sorted(by):
    g = sorted(by[f]); rng.shuffle(g)
    targets += g[:PER_FAMILY]
targets = sorted(targets)
print(f'stratified subsample: {len(targets)} structures across {len(by)} families '
      f'(same rule and seed as the ESM-IF run)')

out = json.load(open(SAVE)) if os.path.exists(SAVE) else {}
todo = [p for p in targets if p not in out]
print(f'done {len([k for k in out if k in targets])}   remaining {len(todo)}\n')
os.makedirs('/content/atlas_pdb', exist_ok=True)
OD = '/content/mpnn_seq_out'

n = 0
for pdb in todo:
    if (time.time()-T0)/60 > MAX_MINUTES:
        print(f'\n--- {MAX_MINUTES} min mark. RE-RUN THIS CELL. ---'); break
    path = f'/content/atlas_pdb/{pdb}.pdb'
    try:
        if not (os.path.exists(path) and os.path.getsize(path) > 5000):
            urllib.request.urlretrieve(f'https://files.rcsb.org/download/{pdb}.pdb', path)
        # NOTE: no --pdb_path_chains. All chains designed, same as the original run.
        subprocess.run(['python', MPNN, '--pdb_path', path, '--out_folder', OD,
                        '--num_seq_per_target', '1', '--sampling_temp', '0.0001',
                        '--model_name', 'v_48_002', '--seed', '37', '--batch_size', '1'],
                       capture_output=True, text=True)
        fa = f'{OD}/seqs/{pdb}.fa'
        if not os.path.exists(fa):
            out[pdb] = {'status': 'failed'}
        else:
            txt = open(fa).read()
            lines = [l.strip() for l in txt.splitlines() if l.strip()]
            # line 0: header for native, line 1: native seq, line 2: sample header, line 3: design
            native = lines[1] if len(lines) > 1 else ''
            design = lines[3] if len(lines) > 3 else ''
            m = re.search(r'seq_recovery=([0-9.]+)', txt)
            rec = float(m.group(1)) if m else None
            # fibrils are symmetric: MPNN emits chains joined by '/', take the first
            nat1 = native.split('/')[0]
            des1 = design.split('/')[0]
            out[pdb] = {'status': 'ok', 'rec': rec, 'fam': fam(base[pdb]['prot']),
                        'nat_full': native, 'seq_full': design,
                        'nat': nat1, 'seq': des1,
                        'nchains': native.count('/')+1}
    except Exception as e:
        out[pdb] = {'status': 'error', 'why': f'{type(e).__name__}: {str(e)[:70]}'}
    json.dump(out, open(SAVE, 'w'))
    n += 1
    v = out[pdb]
    if v.get('status') == 'ok':
        agree = 'OK' if (v['rec'] is not None and
                         abs(v['rec']-base[pdb]['mpnn']) < 0.02) else 'MISMATCH vs original run'
        print(f"[{len([k for k in out if k in targets]):3d}/{len(targets)}] {pdb} "
              f"rec {v['rec']*100:5.1f}%  len {len(v['nat']):3d}  chains {v['nchains']:2d}  {agree}")
    else:
        print(f"[{len([k for k in out if k in targets]):3d}/{len(targets)}] {pdb} {v.get('status')}")

done = [k for k in targets if k in out]
ok = {k: out[k] for k in done if out[k].get('status') == 'ok'}
print(f'\n{"="*58}\nprocessed {len(done)}/{len(targets)}   usable {len(ok)}')
print('*** ALL DONE ***' if len(done) >= len(targets) else 'RE-RUN THIS CELL.')

# ---------- quick look: does MPNN show the same backbone-reading pattern? ----------
if len(ok) > 20:
    from collections import Counter
    AA = set('ACDEFGHIKLMNPQRSTVWY')
    use = {k: v for k, v in ok.items()
           if len(v['seq']) == len(v['nat']) and set(v['seq']) <= AA and set(v['nat']) <= AA}
    def rec_on(f):
        h = t = 0
        for v in use.values():
            for a, c in zip(v['seq'], v['nat']):
                if f(c): t += 1; h += (a == c)
        return (h/t if t else 0), t
    print(f'\nInterim, n={len(use)} structures:')
    for lab, f in [('all positions', lambda c: True),
                   ('glycine', lambda c: c == 'G'),
                   ('proline', lambda c: c == 'P'),
                   ('excluding Gly and Pro', lambda c: c not in 'GP')]:
        r, t = rec_on(f)
        print(f'   {lab:24s} {r*100:5.1f}%   (n={t})')
    print('\n   ESM-IF for comparison: all 31.2%, Gly 76.6%, Pro 83.4%, excl 22.9%')

print(f'\nresults: {SAVE}')
