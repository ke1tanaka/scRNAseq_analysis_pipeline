# Aortic Arch scRNA-seq Analysis Pipeline

Single-cell RNA-seq analysis pipeline for mouse aortic arch samples, comparing
an antibody treatment (**mAbA9**) against an isotype control (**IgG**) in male
and female mice. The pipeline covers everything from raw QC through
clustering, cell-type annotation, trajectory inference, cell-cell
communication, gene regulatory network (GRN) inference, and perturbation
(Mixscape) analysis.

## Pipeline overview

Notebooks are numbered in the order they should be run. Each notebook reads
the `.h5ad` output of the previous step and writes a new `aortic_arch_scRNAseq_after_XX.h5ad`
checkpoint file.

| Notebook | Step | Description |
|---|---|---|
| `00_QCcontrol.ipynb` | Quality control | Ambient RNA removal (SoupX), doublet detection (scDblFinder), and standard QC metric filtering (genes/counts, mito/ribo/hemoglobin content, outlier detection) |
| `01_merging_h5ad.ipynb` | Merge | Loads per-sample QC'd `.h5ad` files and concatenates them into one `AnnData` object with batch/label metadata |
| `02_normalization.ipynb` | Normalization | Size-factor normalization via `scran`, log1p transform, and Pearson residuals |
| `03_feature_selection.ipynb` | Feature selection | Highly variable gene selection using binomial deviance (`scry`) and Scanpy's HVG methods |
| `04_dimentional_reduction.ipynb` | Dimensionality reduction | PCA, neighbor graph, t-SNE, and UMAP embeddings |
| `05_clustering.ipynb` | Clustering | Leiden clustering across multiple resolutions |
| `06_01_annotation.ipynb` | Cell-type annotation | Automated annotation with CellTypist and transformer-based models, marker gene visualization |
| `06_02_further_analysis.ipynb` | Annotation refinement | Cell-cycle scoring, diffusion pseudotime, further marker analysis, and annotation merging |
| `07_01_pseudotime.ipynb` | Pseudotime | Diffusion pseudotime (DPT) analysis |
| `07_02_scFates.ipynb` | Trajectory inference | Tree-based trajectory inference and gene trend analysis with `scFates`/`palantir` |
| `08_wilcoxon_rank_test.ipynb` | Differential expression | Per-cell-type Wilcoxon rank-sum tests comparing mAbA9 vs. IgG (male, female, and combined), with and without unperturbed cells removed |
| `convert_xlsx_to_csv.ipynb` | Format conversion | Batch-converts all `wilcoxon_*.xlsx` DE result files in a folder to `.csv` for downstream plotting/analysis |
| `volcano_plots.ipynb` | Visualization | Generates volcano plots (log2FC vs. -log10 FDR) per cell type/sex from the Wilcoxon `.csv` results, labeling top up/down genes and exporting significant gene lists (`wilcoxon_*_gene_list.csv`) |
| `MA_plots.ipynb` | Visualization | Generates MA plots (mean expression vs. log2FC) per cell type/sex, merging mean expression from the `.h5ad` object with the Wilcoxon DE results |
| `GO_analysis.R` | Pathway enrichment | Over-representation analysis (ORA) on the up/down significant gene lists against GO (BP/MF/CC), KEGG, and DisGeNET gene sets using `genekitr`, with bar-plot visualization of enriched terms per cell type/sex |
| `11_cell_communication.ipynb` | Cell-cell communication | Ligand-receptor analysis using `liana` (CellPhoneDB, rank aggregate) and `decoupler` |
| `12_gene_regulatory_networks.ipynb` | GRN inference | Transcription factor regulon inference using `pySCENIC` (loom export, GRN, and cisTarget) |
| `13_perturbation_analysis.ipynb` | Perturbation analysis | Mixscape-based perturbation scoring and classification with `pertpy` |

## Setup

This pipeline mixes Python and R (called from Python via `rpy2`/`anndata2ri`),
so it's recommended to use a conda environment.

```bash
# Python dependencies
pip install -r requirements.txt

# R and Bioconductor dependencies (see bottom of requirements.txt for the list)
# e.g. via conda:
conda install -c bioconda -c conda-forge r-base bioconductor-scran \
    bioconductor-scdblfinder bioconductor-scry bioconductor-scater \
    bioconductor-biocparallel r-seurat r-soupx
```

`pySCENIC` also requires external reference files that are downloaded within
`12_gene_regulatory_networks.ipynb` (transcription factor list and cisTarget
motif databases for *mus musculus*, mm10).

## Data

Raw input is a set of per-sample `.h5ad` files, expected in an `original_data/` directory. Each notebook downstream
of `01_merging_h5ad.ipynb` expects the corresponding
`aortic_arch_scRNAseq_after_XX.h5ad` checkpoint to be present in the working
directory. Raw and intermediate `.h5ad` files are not included in this
repository due to size; only the analysis notebooks are provided.

## Per-cluster downstream analysis

`08_wilcoxon_rank_test.ipynb` writes one `wilcoxon_<cluster>_<sex>.xlsx` file
per cell-type cluster and sex comparison (`male`, `female`, `both`), each with
a `_cleaned` variant that excludes unperturbed (Mixscape "NP") cells. The
scripts below all operate on this same `<cluster>_<sex>` naming convention and
are intended to be run from the directory containing those files (e.g. the
`wilcoxon2/` output folder):

1. **`convert_xlsx_to_csv.ipynb`** — converts every `wilcoxon_*.xlsx` file in
   the folder to `.csv`.
2. **`volcano_plots.ipynb`** / **`MA_plots.ipynb`** — read the `.csv` files,
   flag genes as `mAbA9-upregulated` / `mAbA9-downregulated` /
   `non_significant` (|log2FC| > 1 and -log10(p) > 1.3), save
   `wilcoxon_<cluster>_<sex>_gene_list.csv` (separate `Up`/`Down` columns),
   and produce `.png` volcano/MA plots per cluster and sex.
3. **`GO_analysis.R`** — reads the `wilcoxon_<cluster>_<sex>_gene_list.csv`
   files produced above and runs ORA (`genekitr::genORA`) against GO
   (BP/MF/CC), KEGG, and DisGeNET gene sets for the up-, down-, and
   combined-regulated gene lists, saving enrichment tables (`.csv`) and
   bar-plot figures (`.png`) per cluster/sex/gene-set.

Cluster name abbreviations used throughout these scripts: `EC1`/`EC2`/`EC3`
(endothelial cell subtypes), `ec` (all endothelial cells merged), `Mac` (all
macrophages merged), `resident`/`resident_like`/`foamy`/`resident_foamy`/
`inflammatory_Mac`/`transitional_Mac` (macrophage subtypes), `endoMT`
(endothelial-to-mesenchymal transition cells), `cSMC_1`/`ncSMC_1` (smooth
muscle cell subtypes), `neutrophil`, `lymphoid`, and `high_PCDHGA` (cells with
high *Pcdhga* gene cluster expression).

## Notes

- `sc.settings.verbosity` is set to `0` throughout for cleaner notebook output.
- Wilcoxon DE results (`08_wilcoxon_rank_test.ipynb`) are exported to a
  `wilcoxon2/` directory as `.xlsx` files, one per cell type / sex comparison.
- `volcano_plots.ipynb` and `MA_plots.ipynb` install `adjustText` at runtime
  (`pip install adjustText`) for non-overlapping gene label placement.
- `GO_analysis.R` hardcodes an absolute output path
  (`/home/kt368/.../10_03_pathway_analysis_3/results`) — update this path
  before running in a new environment.
