# Where every number in the paper comes from

Last rebuilt 25 December 2026, against the manuscript titled *Residue-specific
bias in native sequence recovery across amyloid fibrils*.

The sections below link the main manuscript estimates to the underlying files
and analysis scripts. The reproducibility section identifies earlier runs for
which raw outputs were unavailable. Numbers from earlier drafts are not kept
here, and anything that is not in this file is not in the paper.

## Running everything

```
cd code
python3 build_protein_map.py --data ../data --out ../data/protein_map.csv
python3 macro_recall_and_clustering.py --data ../data
python3 make_fig3.py --data ../data --out ../figures
python3 make_fig2.py

# the dihedral analysis needs the coordinate files
python3 fetch_structures.py --data ../data --out ../structures
python3 phi_analysis.py --data ../data --pdb ../structures --counts ../data/phi_counts.csv
python3 make_paper_figs.py
python3 make_toc.py
```

`fetch_structures.py` downloads 149 entries from the RCSB PDB, so it needs
network access. Everything else runs on the deposited files alone. The two
scripts prefixed `COLAB_`, and `colab_GLOBULAR_60.py` and
`colab_MPNN_SEQUENCES.py`, are notebook cells that install and run the models;
they are the record of how the result files were produced and are not part of
the reanalysis.

## Three conventions that are easy to get wrong

**1. Structure-level recovery scores every chain; the residue-level analyses
use the first chain.** The `mpnn` field of `atlas_results.json` is a match rate
over all designed chains, and the headline 37.00% is its mean. The `nat` and
`seq` strings in `mpnn_sequences.json` and `esmif_results.json` hold the first
chain only, and every per-residue and per-position estimate is computed from
those. The two differ for the same structure. Do not compare one against the
other.

**2. The chance rate is averaged over native positions of that residue, not
over all positions.** From `colab_GLOBULAR_60.py`:

```python
def chance_on(use, f):
    n = d = 0.0
    for v in use.values():
        comp = Counter(v['seq']); L = len(v['seq'])
        for c in v['nat']:
            if f(c): n += comp[c] / L; d += 1
    return n / d if d else 0
```

For glycine this sums the designed glycine fraction once per *native glycine*
position. Structures rich in native glycine are also rich in designed glycine,
so this gives 17.1% where averaging over all positions gives 13.3%. Using the
wrong one makes every multiplier look 30 to 60% too high.

**3. Clustered intervals resample proteins, not sampling strata.** Protein
identity comes from `protein_map.csv`. The `fam` field of
`mpnn_sequences.json` is the coarser scheme used to pick structures for ESM-IF
scoring, with 18 strata over the selected sample and 17 over the 127 fibrils in
the residue comparison. `macro_recall_and_clustering.py` and `phi_analysis.py`
print intervals under both and label the stratum version a sensitivity. The
paper reports the protein version. The point estimates are the same either way
and only the interval endpoints move.

## Data files

| file | holds |
|---|---|
| `atlas_results.json` | the 800 Atlas entries. `mpnn` is the all-chain ProteinMPNN recovery used throughout. `rec` is a different quantity and is not used; substituting it gives 40.20% instead of 37.00%. `md5` is recorded for 708 of the 732 benchmark entries. |
| `sawaya30_results.json` | the 30 mmCIF-only entries converted to PDB. Inclusion needs `mpnn is not None` and `npos >= 15`; the `status` field records a stricter residue-level check and reads "excluded" for 16 entries that are in the benchmark. |
| `globular60.json` | the 60 globular references, `rec` field |
| `mpnn_sequences.json` | ProteinMPNN designed sequences for the 154 selected structures, first chain in `nat`/`seq`, all chains in `nat_full`/`seq_full` |
| `esmif_results.json` | ESM-IF for the same 154. `status` is `ok`, `skipped` or `error`. |
| `protein_map.csv` | protein identity for all 732, with the Atlas name each was derived from |
| `phi_counts.csv` | per-structure dihedral counts, both models, written by `phi_analysis.py` |
| `proline_counts.csv` | native proline counts and matches at each sign of φ, for the sensitivity that removes proline as well as glycine |
| `oligomer_control_results.json` | the ten symmetric homo-oligomers |
| `checkpoint_comparison.json` | `v_48_002` near-greedy against `v_48_020` at T = 0.1, 26 structures, single GPU |
| `environment_sensitivity.json` | the same 26 structures on CPU and on GPU |

---

# The numbers

## Benchmark and headline recovery

`build_protein_map.py`

| quantity | value |
|---|---|
| entries selected from the Atlas | 800 |
| parsed and scored | 732 |
| retaining at least 15 scored positions | 708 |
| converted entries meeting the criteria | 24 of 30 |
| benchmark total | 732 |
| proteins after normalization | 69 |
| distinct Atlas names | 96 |
| ProteinMPNN mean recovery | 37.00%, SD 9.63 |
| globular reference mean | 46.81%, SD 13.39, n = 60 |
| class difference | 9.81 points, Welch t = 5.56 |
| equal-protein mean | 31.74% |
| tau / α-synuclein structures | 187 / 179, together 366 of 732 (50.0%) |
| fibril mean, resampling structures | [36.30, 37.71] |
| fibril mean, resampling proteins | [32.30, 39.46], 5.1 times wider |
| class difference, resampling structures | [6.31, 13.10] |
| class difference, resampling proteins | [5.60, 15.52], 1.5 times wider |

**7Z40.** The RCSB PDB made this accession obsolete and records 8ADE as its
replacement, in the `SPRSDE` line of the 8ADE coordinate file. Both are in the
732 and both hold the same 92-residue transthyretin chain A. The Atlas carries
no protein name for the obsolete accession, so `build_protein_map.py` resolves
it from the PDB record through its `SUPERSEDED` table and assigns both to
transthyretin. Both scores are retained. Dropping 7Z40 as a duplicate gives a
mean of 37.01% and a Welch statistic of 5.55.

**α-synuclein.** 42.48%, SD 6.49 across the 179 under the map; 42.33%,
SD 6.55 across the 171 in the initial selection. Cross-checks against Gadhe et
al.: 6H6B 39.83% and 6XYO 50.00%.

## The two-model comparison

`make_fig3.py` reports the correlation and paired difference using
`atlas_results.json` and `esmif_results.json`. It uses `protein_map.csv`
for the primary interval. Both intervals use 10,000 bootstrap resamples
with seed 37.

| quantity | value |
|---|---|
| selected / scored by both / usable sequences for both | 154 / 117 / 95 |
| omitted for memory, errored | 35, 2 |
| sampling strata in the selected sample | 18 |
| ProteinMPNN mean over the 117 | 35.03% |
| ESM-IF mean over the 117 | 31.53% |
| difference | 3.50 percentage points |
| 95% CI resampling 26 proteins | [0.87, 5.66] |
| 95% CI resampling 117 paired structures | [2.03, 4.92] |
| ESM-IF ahead on | 32 structures |
| Pearson r | 0.720 |
| memory-omitted vs retained ProteinMPNN mean | 34.5% vs 35.0%, t = 0.28 |

The second ProteinMPNN run, recorded in `mpnn_sequences.json`, yielded
different recovery scores for 114 of the 117 structures compared with the
`mpnn` field in `atlas_results.json`. The second run gave 34.96% mean
recovery, r = 0.738 and 33 structures favouring ESM-IF.

## Residue decomposition, 95 structures

`colab_GLOBULAR_60.py` for the expectations, `make_fig3.py` panel b.

| quantity | ProteinMPNN | ESM-IF |
|---|---|---|
| positions | 6,785 | 6,814 |
| all positions | 34.9%, 4.20× | 31.8%, 3.83× |
| glycine | 83.4%, 4.86× | 76.1%, 4.81× |
| proline | 94.2%, 22.66× | 87.4%, 22.41× |
| excluding Gly and Pro | 25.5%, 3.62× | 23.2%, 3.19× |
| Gly+Pro share of correct predictions | 38.5% | 38.7% |

Gly+Pro share of positions 15.8%. Over all 117 structures, excluding only
positions of unknown identity, the shares are 36.8% and 37.7%. Expected
glycine and proline recovery under permutation, ProteinMPNN: 17.1% and 4.2%.
Combined Gly+Pro recovery 85.2% and 78.0%. Arginine 2.8% against 0.6% expected
for ProteinMPNN and 2.7% against 0.8% for ESM-IF; isoleucine 26.7% and 49.3%;
lysine 23.1% and 4.2%; methionine 8.7% and 2.2%. Match counts and expectations
for all eight cells are in Table 6 of the paper.

## Between-class comparison, 127 fibrils and 57 globular

`macro_recall_and_clustering.py`

| quantity | globular | amyloid | difference |
|---|---|---|---|
| position-pooled | 47.9% | 34.6% | +13.3 |
| glycine | 82.3%, 9.58× | 84.5%, 4.76× | −2.2 |
| proline | 72.4%, 13.88× | 93.9%, 23.75× | −21.5 |
| excluding Gly and Pro | 44.0% | 25.0% | +18.9 |
| Gly+Pro share of positions | 11.2% | 15.7% | |
| Gly+Pro share of correct | 18.5% | 39.0% | −20.5 |
| macro-averaged recall, 20 types | 45.3% | 28.6% | +16.7 |
| macro-averaged recall, 18 types | 41.7% | 21.9% | +19.9 |

Intervals over 28 fibril proteins and 57 globular structures: Gly+Pro share
difference [+13.81, +27.37]; widening on exclusion [+3.33, +8.12];
macro-recall difference [+12.53, +20.78]; pooled difference [+8.04, +18.35].
Under the 17 sampling strata instead: [+13.15, +27.71], [+3.17, +8.25],
[+12.62, +20.71], [+7.94, +18.50].

Globular proline rests on 134 correct predictions at 185 native positions.
Standardizing the combined Gly+Pro frequency to 13.44% gives 33.2% and 48.7%,
a difference of 15.4 points; 2.1 of the 5.6-point widening is attributable to
frequency and 3.5 to exclusion.

## Assembly control

`COLAB_oligomer_control.py`, `oligomer_control_results.json`. Ten symmetric
homo-oligomers, eight dimers and two trimers. Mean 45.23%, SD 15.81,
[35.6, 54.0]. Against the 52 single-chain references at 45.66%, difference
−0.42, Welch t = −0.08. Gly+Pro share of correct predictions 15.5% pooled,
197 of 1,268 matches. Without 1AQ5 the mean is 48.84%. The fibril benchmark
spans 3 to 48 chains.

## Dihedral analysis

`phi_analysis.py` calculates the counts from the coordinate files and
archived predictions. It writes `phi_counts.csv` and reads
`proline_counts.csv` for the analysis that excludes proline.

In a verification run using 149 cached PDB files, the checksums for 7TMC and
9OKA differed from the Atlas records. The resulting `phi_counts.csv` matched
the deposited file exactly across all 241 rows. Figure 3a includes 8,531
positions with both angles and Figure 3b includes 8,670 positions with φ.

| quantity | ESM-IF | ProteinMPNN |
|---|---|---|
| structures / positions / proteins | 117 / 8,670 / 26 | 124 / 8,082 / 27 |
| ineligible | 37 not "ok" | 27 non-standard, 3 ambiguous |
| positive φ, n | 1,034 | 951 |
| native glycine there | 418 (40.4%) | 403 (42.4%) |
| negative φ, n | 7,636 | 7,131 |
| native glycine there | 627 (8.2%) | 650 (9.1%) |
| recovery, +φ / −φ | 47.1% / 29.3% | 53.6% / 31.9% |
| glycine recall, +φ / −φ | 90.4% / 70.2% | 97.8% / 76.3% |
| non-glycine recovery, +φ / −φ | 17.7% (109/616) / 25.7% (1799/7009) | 21.2% (116/548) / 27.4% (1777/6481) |
| non-glycine deficit | −7.97 | −6.25 |
| deficit, resampling proteins | [−11.94, −4.10] | [−10.95, −2.59] |
| deficit, resampling structures | [−10.97, −5.00] | [−9.42, −3.16] |
| raw gap | +17.78 | +21.75 |
| pooled glycine frequency | 12.05% | 13.03% |
| standardized gap | −4.57 | −2.64 |
| standardized, resampling proteins | [−8.07, −0.94] | [−6.36, +0.72] |
| standardized, resampling structures | [−7.25, −1.85] | [−5.49, +0.13] |
| crossover glycine frequency | 28.2% | 22.6% |
| equal-weight reference and gap | 24.32%, −1.11 | 25.75%, +0.88 |

Prolines at positive φ: zero in both models. Removing proline from the
negative-φ group as well gives −5.82 [−9.81, −2.06] for ESM-IF and
−4.19 [−8.80, −0.58] for ProteinMPNN.

On the 73 structures sharing an identifier, chain and native string, the
deficits are −6.72 [−11.47, −2.24] and −4.67 [−8.77, −0.75], and both
standardized intervals include zero.

**Binary glycine discrimination at positive φ.**

| quantity | ESM-IF | ProteinMPNN |
|---|---|---|
| TP / FN / FP / TN | 378 / 40 / 15 / 601 | 394 / 9 / 36 / 512 |
| accuracy / majority baseline | 94.7% / 59.6% | 95.3% / 57.6% |
| label entropy / mutual information | 0.9734 / 0.6757 bits | 0.9832 / 0.7265 bits |
| glycine proposed at non-Gly, +φ / −φ | 2.4% / 2.2% | 6.6% / 2.3% |
| asparagine proposed at +φ non-Gly | 435/616, 51 correct | 313/548, 50 correct |
| asparagine share of +φ non-Gly errors | 384 of 507 | 263 of 432 |
| native asparagine at +φ | 61 of 1,034 | 63 of 951 |
| exact vs always-glycine | 47.1% vs 40.4%, +69 | 53.6% vs 42.4%, +107 |

The 20-class mutual information is not determined by these binary summaries and
is not reported.

## Polar-ladder residues

`macro_recall_and_clustering.py` for the pooled rates, `make_fig2.py` for the
figure.

| residue | per-structure difference | 95% CI | enrichment, amyloid vs globular |
|---|---|---|---|
| proline | +21.6 | [+10.9, +32.4] | 23.75× vs 13.88× |
| asparagine | +3.7 | [−6.5, +14.0] | 2.88× vs 8.08× |
| glycine | +3.7 | [−2.4, +9.9] | 4.76× vs 9.58× |
| glutamine | −0.1 | [−4.8, +4.7] | 3.64× vs 10.94× |

Pooled differences: proline +21.5, asparagine +7.8, glycine +2.2, glutamine
+1.8. Asparagine chance rates 14.3% in fibrils and 4.1% in globular proteins.

## Reproducibility

`checkpoint_comparison.json`. The deposited GPU run gives `v_48_002` at 34.02%
against `v_48_020` at 30.71%, a difference of +3.30 points, paired t = 2.88,
ahead on 19 of 26. Two earlier runs of the same comparison gave +4.02 on a GPU
and +5.12 on a CPU; their raw outputs were not retained. Every run favours
`v_48_002`. The sample is `numpy.random.default_rng(37)` over the sorted
benchmark, 27 drawn, 26 available in PDB format.

`environment_sensitivity.json`. Recovery differs between CPU and GPU on all 26
structures. Mean shift +0.19 points, GPU minus CPU; 13 structures move more
than 2 points; maximum 5.65. A separate session gave a mean of −0.51, so the
direction of the mean is not stable across sessions. A single additional match
in a 26-residue peptide moves recovery by 3.8 points.

Repeated runs within one session, with seed, checkpoint and temperature held
constant, returned identical sequences for all six structures tested.

## Globular reference set

60 entries, listed in the Methods. 57 pass the sequence checks used for
residue-level analysis. Three pairs share a sequence (2GB1/1PGB, 5PTI/1BPI,
1LYZ/1AKI) and 1OPD/1POH share 98% identity over 85 positions. Excluding one of
each pair gives a reference mean of 45.87% over 56 structures and a class
difference of 8.87 points. Excluding Top7 (1QYS, 44.6%) has little effect.

## Positions of unknown identity

ProteinMPNN writes X for modified or unassigned residues: 522 positions across
27 fibril structures and 27 positions across three globular structures. The
primary residue-level analyses drop any structure containing an X; the
sensitivity over all 117 drops only the affected positions.
