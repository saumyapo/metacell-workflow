# BD Rhapsody input

Variant of steps 01 to 03 for data that comes out of the BD Rhapsody pipeline as
one Seurat `.rds` per sample instead of a Cell Ranger `filtered_feature_bc_matrix.h5`.
Everything from metacell construction onwards is the same code as the main
pipeline; only the way counts get into Python changes.

## Why an extra step

MC2 runs in Python, and Python cannot read a Seurat object. Step 00 opens each
`.rds` in R, pulls the raw RNA counts, and writes them as a standard 10x v3
matrix folder. Step 01 then loads those folders with `sc.read_10x_mtx` and
carries on exactly as it would with h5 files.

```
   per-sample Seurat .rds
        |
        v
   +--------------------------------------+
   | 00  export (R)                       |
   |     RNA counts layer, integer check, |
   |     one 10x MTX folder per sample    |
   +--------------------------------------+
        |   mtx_files/<sample_origin>/
        v
   +--------------------------------------+
   | 01  preprocess (Py)                  |
   |     dedupe genes, attach design,     |
   |     merge, per-sample QC             |
   +--------------------------------------+
        |   <DATASET_TAG>_merged_samples.h5ad
        v
   +--------------------+          +----------------------------+
   | 02  global         |          | 03  global annotation      |
   |     metacells      |--------->|     gene modules, block    |
   |     MC2 divide     |          |     heatmap, lineage calls |
   |     and conquer    |          +----------------------------+
   +--------------------+                     |  broad_label
                                              v
                                   annotated Seurat .RDS
```

| Step | File | Lang | What it does |
|:--|:--|:--|:--|
| 00 | `00_export_rds.R` | R | Read each per-sample `.rds`, take the RNA `counts` layer (joining layers if split), check counts are raw integers, write `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz` |
| 01 | `01_preprocess.py` | Py | Load the MTX folders, collapse duplicated gene symbols, suffix barcodes with the sample, attach the design, merge, write QC |
| 02 | `All_celltypes_MC_DAC_analysis.ipynb` | Py | Cell and gene QC, excluded/lateral/noisy gene lists, MC2 divide and conquer over the whole dataset |
| 03 | `All_celltypes_MC_modules_scoring.Rmd` | R | Gene-gene correlation modules, module-score heatmap, metacell blocks, lineage calls |
| run | `01_preprocess_run.sh` | sh | LSF job running 00 then 01 |

## How it differs from the main pipeline

- **Input.** One Seurat `.rds` per sample. The sample name is taken from
  `orig.ident` inside each object, so it does not depend on the file name.
- **No TCR doublet filter.** The main step 01 removes dual-TRB doublets using
  V(D)J; BD whole-transcriptome data here has no paired V(D)J, so that step is
  absent.
- **No doublet calling or downsampling.** If the per-sample objects were
  analysed elsewhere with scDblFinder or downsampled to equal cell numbers,
  neither is repeated here. MC2 outliers absorb some doublets; whether that is
  enough is a choice for the dataset (see [docs/03_preprocessing.md](../../docs/03_preprocessing.md)).
- **Design lives in the script.** The sample sheet (`SAMPLE_SHEET`) and paths
  are at the top of `01_preprocess.py`, and paths at the top of the notebook
  and Rmd, rather than in `config/`.
- **Design columns.** `condition`, `Severity`, `IBD`, `BDRissue`, `replicate`
  and `category_plot` replace the timepoint and site columns of the main design.
  `replicate` lets a repeat biopsy from the same patient stay in the metacell
  run while being dropped from between-group tests.

## Running it

1. Put the per-sample `.rds` files in `BD_rds/`. List any to skip in
   `EXCLUDE_RDS` at the top of `00_export_rds.R`.
2. Fill `SAMPLE_SHEET` in `01_preprocess.py`: one row per `orig.ident`.
3. Set the allocation and queue in `01_preprocess_run.sh`, then `bsub < 01_preprocess_run.sh`.
4. Run the notebook, then the Rmd.

`ml R` in the run script must load an R that has Seurat v5 installed, the same
one used for the Rmd.

## Things to set from this dataset, not copy

These were tuned on a 10x run several times larger and are read off
diagnostics printed in the same file:

| Parameter | Where | Set from |
|:--|:--|:--|
| `MIN_UMI_FLOOR` | notebook | Per-sample UMI percentiles in the QC workbook; low-depth BD samples lose more cells at 500 |
| `TARGET_METACELL_SIZE`, `TARGET_METACELL_UMIS` | notebook | The median-UMI printout above the divide and conquer cell |
| `inVarMean_varmeanThresh` | Rmd | `sapply(thresholds, n_genes)`, aiming for about 3k module genes |
| `column_km` | Rmd | The module heatmap; fewer cells means fewer metacells and usually fewer blocks |
| `block_label`, `MIX_BLOCKS` | Rmd | The `block_module_ranking` sheet. Left empty on purpose: the Rmd stops until every block has a label |

Parameter reasoning in [docs/06_parameters.md](../../docs/06_parameters.md),
annotation in [docs/07_annotation.md](../../docs/07_annotation.md).

## After step 03

The annotated object has the same `broad_label`, `mc_block` and per-cell
metacell fields as the main pipeline's step 03 output, so subsetting (04, 05)
works the same way. Steps 06 onwards in [`scripts/`](../) are built around a
condition by timepoint design: they take factor levels from `config/config.R`
and expect `timepoint` and `category` columns on every cell. This design has
neither, so those steps need their grouping changed to `condition`
(and `Severity` / `IBD` as covariates) before they run on this object.
