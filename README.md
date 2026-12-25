# Residue-specific bias in native sequence recovery across amyloid fibrils

Data and analysis code for the manuscript of the same title.

Trisha Madannavar
Miramonte High School, 750 Moraga Way, Orinda, California 94563, United States
trisha.madannavar@gmail.com

## Scope of this repository

This repository contains the result files, analysis scripts and figures needed
to reproduce every number reported in the manuscript. Coordinate files are not
redeposited here, as they are publicly available from the
[Amyloid Atlas](https://people.mbi.ucla.edu/sawaya/amyloidatlas/) and the
[RCSB PDB](https://www.rcsb.org/). The Amyloid Atlas records an MD5 checksum for 708 of the 732 benchmark
entries, in `data/atlas_results.json`; the 24 entries converted from mmCIF
carry none. `code/fetch_structures.py` retrieves the 149 entries the dihedral
analysis requires and compares each against its recorded checksum where one
exists.

## Running the analyses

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

`build_protein_map.py` writes the file the clustered intervals resample, so it
runs first. `fetch_structures.py` is the only script that needs the network.

The analyses require Python 3 and NumPy. The figure scripts additionally
require Matplotlib.

## data/

| file | contents |
|---|---|
| `atlas_results.json` | the 800 Amyloid Atlas entries. The `mpnn` field carries the all-chain ProteinMPNN recovery used throughout the manuscript. The `rec` field is a different quantity and is not used. A checksum is recorded for 708 of the 732 benchmark entries. |
| `sawaya30_results.json` | the 30 entries supplied in PDB format by M. Sawaya, of which 24 met the inclusion criteria |
| `globular60.json` | the 60 globular reference structures |
| `mpnn_sequences.json` | ProteinMPNN designed sequences for 154 structures. `nat` and `seq` hold the first chain, which the residue-level analyses use; `nat_full` and `seq_full` hold every chain. The `fam` field is the sampling stratum used to select structures for ESM-IF scoring, not a protein identity; clustered resampling uses `protein_map.csv`. |
| `esmif_results.json` | ESM-IF results for the same 154 selected structures. The `status` field is `ok`, `skipped` or `error`, and `why` records the chain count for entries that exceeded the memory limit. |
| `protein_map.csv` | protein identity for all 732 benchmark structures, with the Atlas name each was derived from. Written by `build_protein_map.py` and resampled for every clustered interval in the paper. |
| `proline_counts.csv` | native proline counts and exact matches at each sign of φ, per structure and model, used for the sensitivity that removes proline as well as glycine |
| `phi_counts.csv` | per-structure dihedral counts for both models, written by `phi_analysis.py`. The `protein` column is the clustering unit and `sampling_stratum` the coarser `fam` scheme, reported only as a sensitivity. |
| `oligomer_control_results.json` | the ten symmetric homo-oligomers used in the assembly-context control |
| `checkpoint_comparison.json` | per-structure recovery for `v_48_002` with near-greedy decoding and for `v_48_020` at a temperature of 0.1, across the declared sample of 26 structures, produced on a single GPU |
| `environment_sensitivity.json` | per-structure recovery for the same 26 structures on CPU and on GPU, with every other input identical |

## code/

| file | produces |
|---|---|
| `macro_recall_and_clustering.py` | position-pooled and macro-averaged recall for both structural classes, recall for each of the 20 residue types, and clustered intervals for the difference in the glycine and proline share of correct predictions, for the widening of the class gap on exclusion, and for both class differences. Reports the intervals under both the protein map and the sampling strata, and labels the stratum version a sensitivity. |
| `phi_analysis.py` | the dihedral analysis on every eligible structure, under the explicit eligibility rule stated in its header: recovery at each sign of φ overall and among native non-glycines, composition standardisation, the crossover frequency, the binary glycine confusion matrix with entropy and mutual information, the residues proposed at positive-φ non-glycine positions, and bootstrap intervals clustered by protein and by structure. Writes `data/phi_counts.csv`. |
| `build_protein_map.py` | the PDB-to-protein map used for clustered resampling, the equal-protein mean, the structure-level and protein-clustered intervals for the fibril mean and the class difference, and the width ratios between them. Writes `data/protein_map.csv`. |
| `fetch_structures.py` | downloads the 149 coordinate files required by `phi_analysis.py` and verifies their checksums where one is recorded |
| `make_paper_figs.py` | Figures 2 and 3, and the values quoted in their captions. Figure 3 needs the coordinate files. |
| `make_fig2.py` | Figure 4, the per-residue comparison. This is the only script that writes it. |
| `make_fig3.py` | Figure 1, the concordance between the two models |
| `make_toc.py` | the Table of Contents graphic, 3.25 × 1.75 in |
| `colab_GLOBULAR_60.py` | the globular decomposition and the composition-matched expectations |
| `colab_MPNN_SEQUENCES.py` | the ProteinMPNN designed sequences |
| `COLAB_oligomer_control.py` | the assembly-context control |
| `COLAB_rebuild_missing.py` | the checkpoint comparison and the CPU/GPU comparison |

The two files prefixed `COLAB_` are notebook cells rather than standalone
scripts. They contain shell commands that install ProteinMPNN, and they raise a
`SyntaxError` under `python3`. Both should be pasted into a Google Colab cell
with a GPU runtime. Every other script runs from the command line.

Figures are numbered in order of citation: Figure 1 is the concordance between
the two models, Figure 2 the residue decomposition across structural classes,
Figure 3 the dihedral analysis and Figure 4 the per-residue comparison. The
file names carry the figure numbers; the script names do not.

## NUMBERS.md

`NUMBERS.md` records each number in the manuscript, its source, and the command
that re-derives it.

Two conventions documented at the top of that file affect several results. The
composition-matched expectation is averaged over the native positions of the
residue in question rather than over all positions, and the dihedral analysis
aligns the designed sequence to the structure by substring search rather than
by whole-chain equality. Substituting either alternative convention yields
different estimates.

## Reproducibility

Repeated ProteinMPNN runs within a single computing environment, with the seed,
checkpoint and sampling temperature held constant, return identical sequences.
Recovery for an individual structure can nonetheless differ between CPU and GPU
runs by up to 5.65 percentage points, as reported in the manuscript. Aggregate
estimates are stable across devices, but per-structure values obtained on
different hardware are not expected to agree exactly.

## License

MIT. See `LICENSE`.
