"""
Regenerates Figures 2 and 3 of the benchmark paper.

Figure 1 comes from make_fig3.py and Figure 4 from make_fig2.py. A per-residue
figure that duplicated make_fig2.py was removed from this file, since having
two scripts write the same image let two different copies circulate.

Figure 3 needs the coordinate files; run fetch_structures.py first.

Everything is recomputed from the raw design outputs and structures rather than
typed in, so the figures cannot drift out of step with the text.

    python3 make_paper_figs.py
"""
import os, json, math, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'figures')
os.makedirs(OUT, exist_ok=True)
SEARCH = [os.path.join(HERE, '..', 'data'), os.path.join(HERE, '..', 'structures'),
          HERE, os.path.join(HERE, '..', 'figures')]

AA = set('ACDEFGHIKLMNPQRSTVWY')
THREE2ONE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
             'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
             'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
             'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}

INK, GREY, PALE = '#1a1a1a', '#8e8e8e', '#dcdcdc'
BLUE, RED, GOLD = '#2c5f8a', '#c0392b', '#d98c1f'

plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9,
                     'axes.linewidth': 0.8, 'axes.spines.top': False,
                     'axes.spines.right': False, 'figure.dpi': 300})

def panel_letter(ax, letter):
    """Bold panel letter at the top left, with no title text."""
    ax.text(-0.14, 1.04, letter, transform=ax.transAxes,
            fontsize=11, fontweight='bold', va='bottom', ha='left')



def find(n):
    for b in SEARCH:
        p = os.path.join(b, n)
        if os.path.exists(p):
            return p
    raise SystemExit(f'missing {n}')


def load(path):
    out = {}
    for k, v in json.load(open(path)).items():
        if not isinstance(v, dict) or v.get('status') != 'ok':
            continue
        nat, seq = v.get('nat'), v.get('seq')
        if nat and seq and len(nat) == len(seq) and set(nat) <= AA and set(seq) <= AA:
            out[k] = (nat, seq)
    return out


G = load(find('globular60.json'))
A = load(find('mpnn_sequences.json'))


def rates(D, pred):
    hit = tot = 0
    for nat, seq in D.values():
        for d, c in zip(seq, nat):
            if pred(c):
                tot += 1
                hit += (d == c)
    return (hit / tot * 100 if tot else 0.0), tot


def share(D):
    gp = sum(1 for nat, _ in D.values() for c in nat if c in 'GP')
    tot = sum(len(nat) for nat, _ in D.values())
    hgp = sum(1 for nat, seq in D.values()
              for d, c in zip(seq, nat) if c in 'GP' and d == c)
    hall = sum(1 for nat, seq in D.values()
               for d, c in zip(seq, nat) if d == c)
    return gp / tot * 100, hgp / hall * 100


# ------------------------------------------------------------------ Figure 1
def fig2_decomposition():
    sets = [('all', lambda c: True), ('gly', lambda c: c == 'G'),
            ('pro', lambda c: c == 'P'), ('excl', lambda c: c not in 'GP')]
    gv = [rates(G, f)[0] for _, f in sets]
    av = [rates(A, f)[0] for _, f in sets]
    gpos, gcorr = share(G)
    apos, acorr = share(A)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(9.0, 3.5), gridspec_kw={'width_ratios': [1.75, 1]})

    x = np.arange(4)
    w = 0.36
    ax1.bar(x - w / 2, gv, w, color=BLUE, zorder=3)
    ax1.bar(x + w / 2, av, w, color=RED, zorder=3)
    for i in range(4):
        ax1.text(i - w / 2, gv[i] + 1.6, f'{gv[i]:.0f}', ha='center',
                 fontsize=8.5, color=BLUE, fontweight='bold')
        ax1.text(i + w / 2, av[i] + 1.6, f'{av[i]:.0f}', ha='center',
                 fontsize=8.5, color=RED, fontweight='bold')

    # The deficit is drawn as a vertical measure between the two bar tops it
    # describes, set to the right of the pair so it touches neither bar.
    gap = gv[3] - av[3]
    bracket = 3 + w / 2 + 0.26
    ax1.annotate('', xy=(bracket, gv[3]), xytext=(bracket, av[3]),
                 arrowprops=dict(arrowstyle='<->', color=INK, lw=0.9))
    ax1.text(bracket + 0.1, (gv[3] + av[3]) / 2, f'{gap:.1f} pt\ndeficit',
             ha='left', va='center', fontsize=8, color=INK, linespacing=1.3)
    ax1.set_xlim(-0.6, 3.95)

    ax1.set_xticks(x)
    ax1.set_xticklabels(['All\npositions', 'Glycine', 'Proline',
                         'Excluding\nGly + Pro'], fontsize=8.5)
    ax1.tick_params(axis='x', length=0, pad=5)
    ax1.set_ylabel('Native sequence recovery (%)')
    ax1.set_ylim(0, 118)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.grid(axis='y', color=PALE, lw=0.6, zorder=0)
    ax1.set_axisbelow(True)
    ax1.legend([plt.Rectangle((0, 0), 1, 1, color=BLUE),
                plt.Rectangle((0, 0), 1, 1, color=RED)],
               [f'Globular (n = {len(G)})', f'Amyloid (n = {len(A)})'],
               loc='upper left', frameon=False, fontsize=8,
               handlelength=1.1, handleheight=0.9, ncol=2,
               bbox_to_anchor=(0.0, 1.02))
    panel_letter(ax1, 'a')

    x2 = np.arange(2)
    ax2.bar(x2 - w / 2, [gpos, gcorr], w, color=BLUE, zorder=3)
    ax2.bar(x2 + w / 2, [apos, acorr], w, color=RED, zorder=3)
    for i, (a, b) in enumerate([(gpos, apos), (gcorr, acorr)]):
        ax2.text(i - w / 2, a + 0.9, f'{a:.1f}', ha='center', fontsize=8.5,
                 color=BLUE, fontweight='bold')
        ax2.text(i + w / 2, b + 0.9, f'{b:.1f}', ha='center', fontsize=8.5,
                 color=RED, fontweight='bold')
    ax2.set_xticks(x2)
    ax2.set_xticklabels(['of all\npositions', 'of all correct\npredictions'],
                        fontsize=8.5)
    ax2.tick_params(axis='x', length=0, pad=5)
    ax2.set_ylabel('Glycine + proline (%)')
    ax2.set_ylim(0, 50)
    ax2.grid(axis='y', color=PALE, lw=0.6, zorder=0)
    ax2.set_axisbelow(True)
    panel_letter(ax2, 'b')

    fig.tight_layout(w_pad=2.5)
    fig.savefig(f'{OUT}/Fig2_decomposition.png', bbox_inches='tight')
    plt.close(fig)
    print(f'Fig2_decomposition.png   excl-GlyPro {gv[3]:.1f} vs {av[3]:.1f}, '
          f'gap {gap:.1f}')


# ------------------------------------------------------------------ Figure 3
def dihedrals(path, chain):
    """phi, psi and residue letter for interior residues of one chain."""
    bb = {}
    for line in open(path):
        if line.startswith('ENDMDL'):
            break
        if not line.startswith('ATOM') or line[21] != chain:
            continue
        if line[16] not in (' ', 'A'):
            continue
        rn3 = line[17:20].strip()
        if rn3 not in THREE2ONE:
            continue
        name = line[12:16].strip()
        if name not in ('N', 'CA', 'C'):
            continue
        r = int(line[22:26])
        bb.setdefault(r, {'aa': THREE2ONE[rn3]})[name] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])

    def tor(p0, p1, p2, p3):
        b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
        b1n = b1 / np.linalg.norm(b1)
        v = b0 - np.dot(b0, b1n) * b1n
        w = b2 - np.dot(b2, b1n) * b1n
        return math.degrees(math.atan2(
            np.dot(np.cross(b1n, v), w), np.dot(v, w)))

    # every residue is returned, so the letter string matches the deposited
    # sequence exactly; phi is undefined at the first residue and psi at the
    # last, and those are returned as None
    out = []
    rs = sorted(bb)
    BOND_MAX = 1.8   # angstroms; longest accepted peptide bond
    for i, r in enumerate(rs):
        c = bb[r]
        phi = psi = None
        if all(k in c for k in ('N', 'CA', 'C')):
            if i > 0 and 'C' in bb[rs[i - 1]]:
                if np.linalg.norm(bb[rs[i - 1]]['C'] - c['N']) <= BOND_MAX:
                    phi = tor(bb[rs[i - 1]]['C'], c['N'], c['CA'], c['C'])
            if i < len(rs) - 1 and 'N' in bb[rs[i + 1]]:
                if np.linalg.norm(bb[rs[i + 1]]['N'] - c['C']) <= BOND_MAX:
                    psi = tor(c['N'], c['CA'], c['C'], bb[rs[i + 1]]['N'])
        out.append((r, c['aa'], phi, psi))
    return out


def fig3_mechanism():
    esm = json.load(open(find('esmif_results.json')))
    pts, hits, used = [], [], []
    for pdb, v in sorted(esm.items()):
        if not isinstance(v, dict) or v.get('status') != 'ok':
            continue
        nat, seq, ch = v.get('nat'), v.get('seq'), v.get('chain', 'A')
        if not nat or not seq or len(nat) != len(seq):
            continue
        path = None
        for b in SEARCH:
            for nm in (f'{pdb}.pdb', f'{pdb}-residue.pdb'):
                q = os.path.join(b, nm)
                if os.path.exists(q):
                    path = q
                    break
            if path:
                break
        if not path:
            continue
        try:
            dh = dihedrals(path, ch)
        except Exception:
            continue
        letters = ''.join(d[1] for d in dh)
        idx = letters.find(nat)
        if idx < 0:
            continue
        nstruct = 0
        for k, (r, aa, phi, psi) in enumerate(dh[idx:idx + len(nat)]):
            if phi is None:
                continue
            hits.append((phi, aa, seq[k] == aa))
            nstruct += 1
            if psi is not None:
                pts.append((phi, psi, aa == 'G'))
        if nstruct:
            used.append(pdb)

    if len(pts) < 200:
        print('Fig4: not enough dihedral data, skipped')
        return

    pos = [h for h in hits if h[0] > 0]
    neg = [h for h in hits if h[0] <= 0]
    pos_ng = [h for h in pos if h[1] != 'G']
    r_pos = np.mean([h[2] for h in pos]) * 100
    r_neg = np.mean([h[2] for h in neg]) * 100
    r_png = np.mean([h[2] for h in pos_ng]) * 100 if pos_ng else 0
    r_all = np.mean([h[2] for h in hits]) * 100

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(9.0, 3.7), gridspec_kw={'width_ratios': [1.25, 1]})

    ph = np.array([p[0] for p in pts])
    ps = np.array([p[1] for p in pts])
    gl = np.array([p[2] for p in pts])
    ax1.scatter(ph[~gl], ps[~gl], s=7, c=PALE, alpha=0.75, lw=0, zorder=2)
    ax1.scatter(ph[gl], ps[gl], s=9, c=GOLD, alpha=0.85, lw=0, zorder=3)
    ax1.axvline(0, color=GREY, lw=0.8, zorder=1)
    ax1.set_xlim(-180, 180)
    ax1.set_ylim(-180, 180)
    ax1.set_xticks([-180, -90, 0, 90, 180])
    ax1.set_yticks([-180, -90, 0, 90, 180])
    ax1.set_xlabel('phi (deg)')
    ax1.set_ylabel('psi (deg)')
    # legend outside the point cloud
    ax1.legend([plt.Line2D([], [], marker='o', ls='', ms=5, color=PALE),
                plt.Line2D([], [], marker='o', ls='', ms=5, color=GOLD)],
               ['other residues', 'native glycine'],
               loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2,
               frameon=False, fontsize=8, handletextpad=0.3)
    # The count goes above the axes rather than inside the cloud, where the
    # old "positive phi" label sat among the points at the top edge.
    ax1.text(1.0, 1.015, f'n = {len(pts)} positions carrying both angles',
             transform=ax1.transAxes, fontsize=7.6, color=GREY,
             ha='right', va='bottom')
    panel_letter(ax1, 'a')

    neg_ng = [h for h in neg if h[1] != 'G']
    r_nng = np.mean([h[2] for h in neg_ng]) * 100 if neg_ng else 0
    vals = [r_neg, r_pos, r_nng, r_png]
    ns = [len(neg), len(pos), len(neg_ng), len(pos_ng)]
    cols = [GREY, GOLD, GREY, RED]
    ax2.bar(range(4), vals, color=cols, width=0.58, zorder=3)
    # Every label sits above its bar in black. Nothing goes inside a bar, and
    # the overall-recovery line is gone: it ran through the first bar's label,
    # and the caption carries that number instead.
    for i, v in enumerate(vals):
        ax2.text(i, v + 1.6, f'{v:.1f}%', ha='center', va='bottom',
                 fontsize=9, fontweight='bold', color=INK, zorder=5)
    ax2.set_xticks(range(4))
    # Short lines, and every label has four rows so the counts align.
    ax2.set_xticklabels([f'phi < 0\n\n\nn = {ns[0]:,}', f'phi > 0\n\n\nn = {ns[1]:,}',
                         f'phi < 0\nexcluding\nGly\nn = {ns[2]:,}',
                         f'phi > 0\nexcluding\nGly\nn = {ns[3]:,}'],
                        fontsize=8.0, linespacing=1.45)
    ax2.tick_params(axis='x', length=0, pad=7)
    ax2.set_ylabel('ESM-IF recovery (%)')
    ax2.set_ylim(0, max(vals) * 1.19)
    ax2.grid(axis='y', color=PALE, lw=0.6, zorder=0)
    ax2.set_axisbelow(True)
    panel_letter(ax2, 'b')

    fig.tight_layout(w_pad=2.5)
    fig.savefig(f'{OUT}/Fig3_mechanism.png', bbox_inches='tight')
    plt.close(fig)
    print(f'Fig3_mechanism.png   phi<0 {r_neg:.1f} (n={len(neg)})  '
          f'phi>0 {r_pos:.1f} (n={len(pos)})  '
          f'phi>0 no-Gly {r_png:.1f} (n={len(pos_ng)})  overall {r_all:.1f}')
    ng = sum(1 for h in pos if h[1] == 'G')
    print(f'    {len(hits)} positions across {len(used)} structures; '
          f'{ng/len(pos)*100:.0f}% of positive-phi positions are native glycine')


if __name__ == '__main__':
    fig2_decomposition()
    fig3_mechanism()
