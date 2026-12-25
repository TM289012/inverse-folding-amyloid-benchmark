"""
Regenerates Figure 4 of the benchmark paper, the per-residue comparison.

This is the only script that writes the figure. An earlier version was also
embedded in make_paper_figs.py, which let two different copies circulate.

The figure reports recovery and nothing else. The asparagine callout and the
"backbone-determined" legend entry carried by earlier versions are gone, since
both stated an interpretation the figure does not itself support. Gold marks
glycine and proline so that the two residues the text follows can be picked
out, and the caption says so. The class-mean labels sit in a clear margin to
the right of the last bar rather than over the bars.

Numbers are recomputed here from the raw design outputs, not typed in.
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'figures')
SEARCH = [os.path.join(HERE, '..', 'data'), os.path.join(HERE, '..', 'structures'),
          HERE, os.path.join(HERE, '..', 'figures')]

AA = set('ACDEFGHIKLMNPQRSTVWY')
INK, GREY, PALE = '#1a1a1a', '#9a9a9a', '#d8d8d8'
BLUE, RED, GOLD = '#2c5f8a', '#c0392b', '#d98c1f'


def find(n):
    for b in SEARCH:
        p = os.path.join(b, n)
        if os.path.exists(p):
            return p
    raise SystemExit(f'missing {n}')


def load(path):
    out = {}
    for k, v in json.load(open(path)).items():
        if v.get('status') != 'ok':
            continue
        nat, seq = v.get('nat'), v.get('seq')
        if nat and seq and len(nat) == len(seq) and set(nat) <= AA and set(seq) <= AA:
            out[k] = (nat, seq)
    return out


def per_residue(D):
    tot, hit = Counter(), Counter()
    for nat, seq in D.values():
        for d, c in zip(seq, nat):
            tot[c] += 1
            if d == c:
                hit[c] += 1
    n = sum(tot.values())
    h = sum(hit.values())
    return tot, hit, h / n * 100


G = load(find('globular60.json'))
A = load(find('mpnn_sequences.json'))
gt, gh, gmean = per_residue(G)
at, ah, amean = per_residue(A)

order = [a for a in AA if at[a] >= 40 and gt[a] >= 40]
order.sort(key=lambda a: ah[a] / at[a], reverse=True)
gv = [gh[a] / gt[a] * 100 for a in order]
av = [ah[a] / at[a] * 100 for a in order]

plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9,
                     'axes.linewidth': 0.8, 'axes.spines.top': False,
                     'axes.spines.right': False, 'figure.dpi': 300})

fig, ax = plt.subplots(figsize=(8.4, 3.5))
x = np.arange(len(order))
w = 0.4

ax.bar(x - w / 2, gv, w, color=BLUE, label='Globular (n = 57)', zorder=3)
cols = [GOLD if a in 'PG' else RED for a in order]
ax.bar(x + w / 2, av, w, color=cols, label='Amyloid (n = 127)', zorder=3)

for i, a in enumerate(order):
    if a in 'PG':
        ax.text(i + w / 2, av[i] + 1.6, f'{av[i]:.0f}', ha='center',
                fontsize=8.5, fontweight='bold', color=GOLD)

# Class means. The lines stop at the last bar and the labels sit in the margin
# beyond it, so neither can touch a bar or the other label.
RIGHT = len(order) - 0.4
ax.set_xlim(-0.7, len(order) + 1.9)
for mean, colour, text in ((gmean, BLUE, 'globular mean'),
                           (amean, RED, 'amyloid mean')):
    ax.plot([-0.7, RIGHT], [mean, mean], color=colour, lw=0.8,
            ls=(0, (4, 3)), zorder=1)
    ax.text(RIGHT + 0.25, mean, f'{text}\n{mean:.1f}%', fontsize=7.4,
            color=colour, ha='left', va='center', linespacing=1.3)

ax.set_xticks(x)
ax.set_xticklabels(order, fontsize=9)
ax.set_xlabel('Native residue')
ax.set_ylabel('Recovery (%)')
ax.set_ylim(0, 108)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.grid(axis='y', color=PALE, lw=0.6, zorder=0)
ax.set_axisbelow(True)

handles = [plt.Rectangle((0, 0), 1, 1, color=BLUE),
           plt.Rectangle((0, 0), 1, 1, color=RED),
           plt.Rectangle((0, 0), 1, 1, color=GOLD)]
ax.legend(handles, [f'Globular (n = {len(G)})', f'Amyloid (n = {len(A)})',
                    'Glycine and proline'],
          loc='upper right', bbox_to_anchor=(1.0, 1.03), frameon=False,
          fontsize=8, ncol=3, handlelength=1.1, handleheight=0.9,
          columnspacing=1.4, handletextpad=0.5)

# panel title removed; the caption carries the description

fig.tight_layout()
fig.savefig(f'{OUT}/Fig4_per_residue.png', bbox_inches='tight')
print(f'Fig4_per_residue.png   globular mean {gmean:.2f}%   amyloid mean {amean:.2f}%')
print(f'residues plotted (n>=40 both classes): {"".join(order)}')
