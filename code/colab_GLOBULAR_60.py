# ==========================================================================
# GLOBULAR REFERENCE SET, n = 60, WITH SEQUENCES SAVED
#
# Two jobs:
#
#  1. Shore up the headline. The 14.5-point amyloid/globular gap currently
#     rests on 12 structures. This takes it to ~60.
#
#  2. THE IMPORTANT ONE. Compute the Gly/Pro decomposition on globular
#     proteins. On amyloid, glycine and proline are 15.8% of positions and
#     supply 38.5% of all correct predictions. Nobody has asked what that
#     fraction is on globular proteins. If it is much smaller, the claim
#     becomes "recovery on fibrils is dominated by backbone readability in a
#     way it is not on globular proteins," which is far stronger than the
#     amyloid number alone.
#
# Same ProteinMPNN configuration as the amyloid benchmark: v_48_002, greedy,
# all chains designed, seed 37.
#
# RESUMABLE. ~20-30 min total on CPU.
# ==========================================================================

MAX_MINUTES = 40

import os, sys, json, re, time, subprocess, urllib.request
from collections import Counter
T0 = time.time()
os.chdir('/content')

# 60 well-characterised single-domain globular proteins, spread across folds
PDBS = """1UBQ 1CRN 2GB1 1PGB 5PTI 1BPI 1SHG 2CI2 1ENH 3CHY
1MJC 2LZM 1LYZ 1CSP 1FKB 1HRC 1IGD 1PIN 1TEN 1TIT
1VII 2ACY 1AKI 1BDD 1CBS 1DIV 1E0L 1FNA 1IFC 1L2Y
1MBA 1NYF 1OPD 1PHT 1POH 1PRB 1QYS 1RNB 1SRL 1TIG
1WIT 1YCC 256B 2ABD 2PTL 2RN2 2TRX 3EBX 5CYT 1A2P
1AEY 1LMB 1RA9 1STN 1TTG 1URN 2AIT 4ICB 1BEB 1HZ6""".split()

SAVE = '/content/globular60.json'
try:
    from google.colab import drive
    if not os.path.isdir('/content/drive'):
        drive.mount('/content/drive')
    dd = '/content/drive/MyDrive/amyloid_benchmark'
    os.makedirs(dd, exist_ok=True)
    SAVE = f'{dd}/globular60.json'
except Exception:
    print('Drive not mounted')

if not os.path.isdir('/content/ProteinMPNN'):
    subprocess.run(['git', 'clone', 'https://github.com/dauparas/ProteinMPNN.git'], check=True)
MPNN = '/content/ProteinMPNN/protein_mpnn_run.py'
os.makedirs('/content/glob_pdb', exist_ok=True)
OD = '/content/glob_out'

out = json.load(open(SAVE)) if os.path.exists(SAVE) else {}
todo = [p for p in PDBS if p not in out]
print(f'{len(PDBS)} targets   done {len(out)}   remaining {len(todo)}\n')

for pdb in todo:
    if (time.time()-T0)/60 > MAX_MINUTES:
        print(f'\n--- {MAX_MINUTES} min mark. RE-RUN THIS CELL. ---'); break
    path = f'/content/glob_pdb/{pdb}.pdb'
    try:
        if not (os.path.exists(path) and os.path.getsize(path) > 3000):
            urllib.request.urlretrieve(f'https://files.rcsb.org/download/{pdb}.pdb', path)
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
            native = lines[1] if len(lines) > 1 else ''
            design = lines[3] if len(lines) > 3 else ''
            m = re.search(r'seq_recovery=([0-9.]+)', txt)
            out[pdb] = {'status': 'ok',
                        'rec': float(m.group(1)) if m else None,
                        'nat': native.split('/')[0],
                        'seq': design.split('/')[0],
                        'nchains': native.count('/')+1}
    except Exception as e:
        out[pdb] = {'status': 'error', 'why': f'{type(e).__name__}: {str(e)[:60]}'}
    json.dump(out, open(SAVE, 'w'))
    v = out[pdb]
    if v.get('status') == 'ok':
        print(f"[{len(out):2d}/{len(PDBS)}] {pdb}  rec {v['rec']*100:5.1f}%  len {len(v['nat']):4d}")
    else:
        print(f"[{len(out):2d}/{len(PDBS)}] {pdb}  {v.get('status')}  {v.get('why','')[:40]}")

ok = {k: v for k, v in out.items() if v.get('status') == 'ok'}
print(f'\n{"="*58}\nprocessed {len(out)}/{len(PDBS)}   usable {len(ok)}')
print('*** ALL DONE ***' if len(out) >= len(PDBS) else 'RE-RUN THIS CELL.')

# ---------- the analysis that matters ----------
if len(ok) > 15:
    import numpy as np
    AA = set('ACDEFGHIKLMNPQRSTVWY')
    use = {k: v for k, v in ok.items()
           if len(v['seq']) == len(v['nat']) and set(v['seq']) <= AA and set(v['nat']) <= AA}
    r = np.array([v['rec'] for v in ok.values() if v['rec'] is not None])
    print(f'\nProteinMPNN on globular: {r.mean()*100:.2f}%  (n={len(r)}, sd {r.std(ddof=1)*100:.2f})')
    print(f'   amyloid, same configuration: 36.95%  ->  gap {r.mean()*100-36.95:.2f} points')

    def rec_on(f):
        h = t = 0
        for v in use.values():
            for a, c in zip(v['seq'], v['nat']):
                if f(c): t += 1; h += (a == c)
        return (h/t if t else 0), t
    def chance_on(f):
        n = d = 0.0
        for v in use.values():
            comp = Counter(v['seq']); L = len(v['seq'])
            for c in v['nat']:
                if f(c): n += comp[c]/L; d += 1
        return n/d if d else 0

    print(f'\nGLY/PRO DECOMPOSITION ON GLOBULAR  (n={len(use)} structures)')
    print(f'{"position set":24s} {"n":>6s} {"recovery":>9s} {"chance":>8s} {"enrich":>8s}')
    for lab, f in [('all', lambda c: True), ('glycine', lambda c: c == 'G'),
                   ('proline', lambda c: c == 'P'), ('excluding Gly/Pro', lambda c: c not in 'GP')]:
        rr, t = rec_on(f); ch = chance_on(f)
        print(f'{lab:24s} {t:6d} {rr*100:8.1f}% {ch*100:7.1f}% {rr/ch if ch else 0:7.2f}x')

    gp = sum(1 for v in use.values() for c in v['nat'] if c in 'GP')
    tot = sum(len(v['nat']) for v in use.values())
    hgp = sum(1 for v in use.values() for a, c in zip(v['seq'], v['nat']) if c in 'GP' and a == c)
    hall = sum(1 for v in use.values() for a, c in zip(v['seq'], v['nat']) if a == c)
    print(f'\n   Gly+Pro share of positions        {gp/tot*100:5.1f}%   (amyloid: 15.8%)')
    print(f'   Gly+Pro share of correct predictions {hgp/hall*100:5.1f}%   (amyloid: 38.5%)')
    print('\n   If that second number is much lower than 38.5%, backbone readability')
    print('   dominates recovery on fibrils in a way it does not on globular proteins.')
    print('   That is the paper.')

print(f'\nresults: {SAVE}')
