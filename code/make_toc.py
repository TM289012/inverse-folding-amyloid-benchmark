"""TOC graphic for the benchmark paper. ACS: no larger than 3.25 x 1.75 inches.

Values are read from data/phi_counts.csv so the graphic cannot drift out of
step with the analysis. Run phi_analysis.py first.

    python3 make_toc.py
"""
import csv
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, os

INK, GREY       = '#1a1a1a', '#6b6b6b'
BLUE, RED       = '#2c5f8a', '#c0392b'
BLUE_D, RED_D   = '#17405f', '#86271c'        # darker, for the average lines
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'figures')
os.makedirs(OUT, exist_ok=True)
COUNTS = os.path.join(HERE, '..', 'data', 'phi_counts.csv')

def series(model):
    """all positions, positive phi, positive phi excluding native glycine."""
    rows = [r for r in csv.DictReader(open(COUNTS)) if r['model'] == model]
    if not rows:
        raise SystemExit(f'No rows for {model} in {COUNTS}. Run phi_analysis.py first.')
    g = lambda k: sum(int(r[k]) for r in rows)
    pGn, pGh, pOn, pOh = g('posG'), g('posGhits'), g('posOther'), g('posOtherHits')
    nGn, nGh, nOn, nOh = g('negG'), g('negGhits'), g('negOther'), g('negOtherHits')
    total = pGn + pOn + nGn + nOn
    return ([100*(pGh+pOh+nGh+nOh)/total, 100*(pGh+pOh)/(pGn+pOn), 100*pOh/pOn],
            100*pGn/(pGn+pOn))

labels = ['all positions', 'positive $\\phi$', 'positive $\\phi$,\nnative Gly excluded']
mpnn,  gly_mpnn  = series('ProteinMPNN')
esmif, gly_esmif = series('ESM-IF')
gly_share = (gly_mpnn + gly_esmif) / 2
print('ProteinMPNN %s' % ['%.1f' % v for v in mpnn])
print('ESM-IF      %s' % ['%.1f' % v for v in esmif])
print('native glycine share of positive phi: %.1f%%' % gly_share)

fig, ax = plt.subplots(figsize=(3.25, 1.75), dpi=300)
x = np.arange(3); w = 0.36

ax.bar(x - w/2, mpnn,  w, color=BLUE, label='ProteinMPNN', zorder=3)
ax.bar(x + w/2, esmif, w, color=RED,  label='ESM-IF',      zorder=3)
# The first group is the overall average, so its bar tops and the average
# lines are the same two numbers. Labelling both put the text under a dashed
# line, so the values are carried by the line labels and the bars go bare.
for xi, (a, b) in enumerate(zip(mpnn, esmif)):
    if xi == 0:
        continue
    ax.text(xi - w/2, a + 1.4, f'{a:.1f}', ha='center', fontsize=5.4, color=INK, zorder=4)
    ax.text(xi + w/2, b + 1.4, f'{b:.1f}', ha='center', fontsize=5.4, color=INK, zorder=4)

# method averages, in front of the bars, labelled over the short third group
for val, col in ((mpnn[0], BLUE_D), (esmif[0], RED_D)):
    ax.axhline(val, color=col, lw=1.0, ls=(0, (3, 1.8)), zorder=5)
ax.text(2.53, mpnn[0] + 2.0, f'ProteinMPNN average {mpnn[0]:.1f}%', fontsize=4.7,
        color=BLUE_D, ha='right', va='bottom', zorder=6)
ax.text(2.53, esmif[0] - 2.0, f'ESM-IF average {esmif[0]:.1f}%', fontsize=4.7,
        color=RED_D, ha='right', va='top', zorder=6)

# the middle group is high only because many of those positions really are glycine
ax.annotate('about %.0f%% of these positions\nare natively glycine' % gly_share,
            xy=(1 - w/2, mpnn[1] + 4.2), xytext=(1.0, 71), fontsize=4.9,
            color=GREY, ha='center', va='bottom', zorder=6,
            arrowprops=dict(arrowstyle='-', color=GREY, lw=0.5, shrinkA=0, shrinkB=1))

ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=5.2)
ax.set_ylabel('native sequence recovery (%)', fontsize=5.8)
ax.set_ylim(0, 82); ax.set_xlim(-0.55, 2.55)
ax.set_yticks([0, 20, 40, 60])
ax.tick_params(axis='y', labelsize=5.4); ax.tick_params(axis='x', length=0, pad=2)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.legend(fontsize=5, frameon=False, loc='upper left', handlelength=1.0,
          borderpad=0.1, labelspacing=0.25)
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(OUT, 'TOC_graphic.png'), facecolor='white')
print('wrote figures/TOC_graphic.png')
