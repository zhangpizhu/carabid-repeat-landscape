# Repeat-landscape scripts for thirteen chromosome-level carabid genomes

Python scripts accompanying the manuscript

> **Unclassified repeats dominate the repeat fraction of thirteen carabid genomes and scale with genome size**

The scripts convert RepeatMasker / parseRM output into the summary tables, statistics and
figures of the paper, and reproduce the two-convention comparison described in Section 3.5.

## Contents

| File | Purpose |
|---|---|
| `te_results_ingest.py` | Main summary: reads parseRM output (out-file convention) for the 13 species and writes Table 1, the two landscape CSV matrices, `stats.json` and the draft figures (fig1–fig5). |
| `te_phylo_correction.py` | Felsenstein phylogenetic independent contrasts (PIC) between genome size and repeat content, on the 15-tip species tree. Writes `te_phylo_pic.json`. |
| `make_figs_pub.py` | Redraws the main figures at journal page width (174 mm, 600 dpi PNG + vector PDF): Figure 1, Figure 2, Figure 3 and Figure S1 (and an alternative class-composition heatmap). |
| `fig4_phylo.py` | Draws Figure 4 (rooted species tree + heatmap of repeat-class composition) from the tree and the Table 1 CSV. |
| `te_compare_routes.py` | Compares the two divergence conventions (out-file Jukes-Cantor vs alignment CpG-adjusted Kimura), the age structure of unclassified repeats and the scaling of each class with genome size. |

## Requirements

- Python ≥ 3.9 (tested with Python 3.13)
- `numpy`
- `matplotlib`

```bash
pip install -r requirements.txt
```

## Input data

**parseRM output directory** (input to `te_results_ingest.py` and `te_compare_routes.py`;
see `example_data/parseRM_out_13species` for a ready-to-run example):
one sub-directory per species code (`PCH`, `LSP`, `CPR`, `NSA`, `CFO`, `APA`, `PNI`,
`AFU`, `PCU`, `DQU`, `PJA`, `HRU`, `OAR`), each containing:

- `<CODE>_genomic.fna.out.parseRM.summary.tab`
- `<CODE>_genomic.fna.out.landscape.Div.Rclass.tab`
- optionally `<CODE>_genomic.fna.out.parseRM.all-repeats.tab` (used to split de novo
  unmatched models from Dfam families without a class)

These are the files produced by `parseRM.pl` (`-l 50,1 -p --simple all --glen <length> --kim`)
and packed by `collect_out.sh`. The per-species parseRM summary and class-level divergence
tables used in the analysis are included in `example_data/`.

**Species tree** (input to `te_phylo_correction.py` and `fig4_phylo.py`):
a Newick tree with 15 tips: the 13 carabid species codes above plus two outgroup beetles
(`ILU` = *Ignelater luminosus*, `PPY` = *Photinus pyralis*). The tree used in the paper was
inferred with IQ-TREE from 990,160 amino-acid sites of single-copy orthologues.

Species codes:

`PCH` *Pogonus chalceus* · `LSP` *Leistus spinibarbis* · `CPR` *Carabus problematicus* ·
`NSA` *Nebria salina* · `CFO` *Clivina fossor* · `APA` *Abax parallelepipedus* ·
`PNI` *Pterostichus niger* · `AFU` *Agonum fuliginosum* · `PCU` *Poecilus cupreus* ·
`DQU` *Dromius quadrimaculatus* · `PJA` *Pheropsophus javanus* · `HRU` *Harpalus rufipes* ·
`OAR` *Ophonus ardosiacus*

## Example data (quick reproduction)

A small, self-contained subset is provided under `example_data/` so that the scripts can be
tested without downloading the full data:

```
example_data/
├── parseRM_out_13species/<CODE>/
│     <CODE>_genomic.fna.out.parseRM.summary.tab
│     <CODE>_genomic.fna.out.landscape.Div.Rclass.tab      (13 species, out-file convention)
├── species_tree_15genomes_iqtree_990160aa.nwk             (15-tip IQ-TREE Newick tree, as used for PIC)
├── species_tree_15genomes_iqtree_990160aa_Fig4display.nwk (same tree, child order changed for the
│                                                          Figure 4 layout: PJA placed next to PCH)
├── Table1_TE_per_species.csv                              (published Table 1 values)
├── landscape_pctMasked.csv
├── landscape_pctGenome.csv
└── stats.json
```

```bash
python te_results_ingest.py example_data/parseRM_out_13species _summary_example
python make_figs_pub.py example_data figures_example

# te_phylo_correction.py writes its JSON next to the Table1 CSV it reads,
# so work on a copy to keep example_data/ unchanged
cp example_data/Table1_TE_per_species.csv Table1_tmp.csv
python te_phylo_correction.py example_data/species_tree_15genomes_iqtree_990160aa.nwk Table1_tmp.csv
python fig4_phylo.py example_data/species_tree_15genomes_iqtree_990160aa_Fig4display.nwk Table1_tmp.csv figures_example
```

Notes:

- `te_results_ingest.py` on `example_data/parseRM_out_13species` reproduces every column of
  `example_data/Table1_TE_per_species.csv` **except** the four columns derived from the
  family-level table (`bp_denovo_unmatched`, `bp_dfam_unknown_class`,
  `pctMasked_denovo_unmatched`, `pctMasked_dfam_unknown`), which need
  `*parseRM.all-repeats.tab` (not included in this repository).
- `te_compare_routes.py` needs the alignment-convention parseRM outputs as well; these are
  not included in this repository (pass them as command-line arguments).
- The `*_Fig4display.nwk` tree differs from the main tree only in the order of two child clades
  (PJA moved next to PCH); topology and branch lengths are identical. Use the main `.nwk` for
  `te_phylo_correction.py` (PIC values 0.807 / 0.477 / -0.111 are those reported in the paper).

## Usage

Run from the repository root (the scripts import each other by module name):

```bash
# 1. summarise the out-file parseRM results (Table 1, landscape matrices, stats, draft figures)
python te_results_ingest.py /path/to/parseRM_out_root ./_summary

# 2. phylogenetic independent contrasts (writes te_phylo_pic.json next to Table1)
python te_phylo_correction.py species_tree.nwk ./_summary/Table1_TE_per_species.csv

# 3. publication-size figures for Figure 1, 2, 3 and Figure S1
python make_figs_pub.py ./_summary ./figures

# 4. Figure 4 (tree + class-composition heatmap)
python fig4_phylo.py species_tree.nwk ./_summary/Table1_TE_per_species.csv ./figures

# 5. two-convention comparison (Section 3.5) — needs align-convention parseRM output as well
python te_compare_routes.py /path/to/out_route /path/to/align_route ./_summary/Table1_TE_per_species.csv
```

## Outputs and correspondence with the paper

| Paper item | Produced by | File |
|---|---|---|
| Table 1 | `te_results_ingest.py` | `_summary/Table1_TE_per_species.csv` |
| Figure 1 (own y-axis per panel) | `make_figs_pub.py` | `figures/Fig1_landscape.{png,pdf}` |
| Figure 2 | `make_figs_pub.py` | `figures/Fig2_size_relations.{png,pdf}` |
| Figure 3 | `make_figs_pub.py` | `figures/Fig3_classified_only.{png,pdf}` |
| Figure 4 | `fig4_phylo.py` | `figures/Fig4_phylo_composition.{png,pdf}` |
| Figure S1 (common y-axis) | `make_figs_pub.py` | `figures/Fig1b_landscape_sharedY.{png,pdf}` |
| Section 3.1, 3.2, 3.3 numbers | `te_results_ingest.py` + `te_phylo_correction.py` | `stats.json`, `te_phylo_pic.json` |
| Section 3.5 two-convention numbers | `te_compare_routes.py` | console output + `te_route_compare.json` |

Notes:

- `make_figs_pub.py` also writes `Fig4_class_composition.{png,pdf}`, an alternative
  class-composition heatmap that was **not** used as Figure 4 in the final paper
  (Figure 4 is `Fig4_phylo_composition` from `fig4_phylo.py`).
- `make_figs_pub.py` uses `shared_y=False` for Figure 1 (each panel has its own
  vertical scale) and `shared_y=True` for Figure S1 (common vertical scale).
- `te_compare_routes.py` writes `te_route_compare.json` in the current directory.
- Colors and class ordering in the figures follow the RepeatMasker/Dfam nomenclature.

## License

- **Code** (all `*.py` files): MIT License, see [`LICENSE`](LICENSE).
- **Data** (`example_data/`): Creative Commons Attribution 4.0 International
  (CC BY 4.0), see [`example_data/LICENSE.txt`](example_data/LICENSE.txt).

## Citation

If you use these scripts or the example data, please cite the manuscript:

> Zhang, P.; Li, G. Unclassified repeats dominate the repeat fraction of thirteen
> carabid genomes and scale with genome size. *Insects*, manuscript in preparation (2026).

The GitHub repository is archived on Zenodo:

> Repository DOI: https://doi.org/10.5281/zenodo.25383514

(Replace the placeholder with the DOI minted when the GitHub release is archived.)

