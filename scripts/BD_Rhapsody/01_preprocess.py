print("Analysis started")

import sys
print("PYTHON EXECUTABLE:", sys.executable)
print("PYTHON VERSION:", sys.version)

#-------------------------------------------

#1# Import libraries
import scanpy as sc
import anndata as ad
import metacells as mc
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt
import seaborn as sb
import os
import re

print("Libraries loaded successfully")

# --------------------------------------------

#2# Paths and sample sheet
PROJECT_DIR = "bdr"
DATASET_TAG = "BDR_V1"
data_dir    = f"{PROJECT_DIR}/mtx_files"   # written by 00_export_rds.R
BASE_DIR    = f"{PROJECT_DIR}/V1"
qc_csv_dir  = f"{BASE_DIR}/csvs/all_celltypes/qc"
h5ad_dir    = f"{PROJECT_DIR}/V1/h5ad/all_celltypes"
os.makedirs(qc_csv_dir, exist_ok=True)
os.makedirs(h5ad_dir, exist_ok=True)

# one row per library: (sample_origin = orig.ident in the RDS, patient_id, condition, Severity, IBD, BDRissue, replicate)

SAMPLE_SHEET = [
    # NC
    ("sample1",  "patient1",  "NC",  "None",     "NC", "No",    "1"),
    ("sample2",  "patient2",  "NC",  "None",     "NC", "No",    "1"),
    ("sample3",  "patient3",  "NC",  "None",     "NC", "No",    "1"),
    # Ab-
    ("sample4",  "patient4",  "Ab-", "Moderate", "UC", "Maybe", "1"),
    ("sample5",  "patient5",  "Ab-", "Severe",   "CD", "No",    "1"),
    # Ab+
    ("sample6",  "patient6",  "Ab+", "Severe",   "UC", "No",    "1"),
    ("sample7",  "patient7",  "Ab+", "Severe",   "CD", "No",    "1"),
    ("sample8",  "patient8",  "Ab+", "Severe",   "UC", "Maybe", "1"),
    ("sample9",  "patient9",  "Ab+", "Moderate", "CD", "No",    "1"),
    ("sample10", "patient10", "Ab+", "Moderate", "UC", "No",    "1"),
    ("sample11", "patient10", "Ab+", "Moderate", "UC", "No",    "2"),
    ("sample12", "patient11", "Ab+", "Moderate", "CD", "No",    "1"),
]

samples = pd.DataFrame(SAMPLE_SHEET, columns=["sample_origin", "patient_id", "condition", "Severity", "IBD", "BDRissue", "replicate"])
assert samples["sample_origin"].is_unique, "duplicate sample_origin"

condition_levels = ["NC", "Ab-", "Ab+"]
severity_levels  = ["None", "Mild", "Moderate", "Severe"]
ibd_levels       = ["NC", "UC", "CD"]
bdrissue_levels  = ["No", "Maybe"]
replicate_levels = ["1", "2"]

# category_plot = patient; replicate appended only where patient repeats
samples["category_plot"] = samples["patient_id"]
rep = samples.groupby("patient_id")["replicate"].transform("nunique") > 1
samples.loc[rep, "category_plot"] = samples.loc[rep, "category_plot"] + "_R" + samples.loc[rep, "replicate"]
assert samples["category_plot"].is_unique, "category_plot not unique"

# order: condition, then patient, then replicate
samples = (samples.assign(_c=pd.Categorical(samples["condition"], condition_levels, ordered=True))
                  .sort_values(["_c", "patient_id", "replicate"])
                  .drop(columns=["_c"]).reset_index(drop=True))

sampleNames = samples["sample_origin"].tolist()
category_plot_levels = samples["category_plot"].tolist()
sample_meta = samples.set_index("sample_origin")
print(f"{len(sampleNames)} libraries to load")
print(samples.to_string(index=False))

# fail fisrt
missing_mtx = [s for s in sampleNames if not os.path.exists(f"{data_dir}/{s}/matrix.mtx.gz")]
if missing_mtx:
    raise FileNotFoundError(f"missing mtx for: {missing_mtx} (run 00_export_rds.R)")

# QC- one row per sample
qc_rows = []
umi_pct_rows = []
PERCENTILES = [0, 1, 5, 10, 25, 50, 75, 90, 95, 99]

#------------------------------------------

#3# Load each sample's raw counts (exported from the BD Rhapsody Seurat RDS)
## BDR loads cells with numbers (e.g. 2144, 13476), not barcodes, which get read as integers, but needs to be strings like 10X barcodes are
print("Loading datasets...")
adatas = []
for sample in sampleNames:
    mtx_path = f"{data_dir}/{sample}"
    print(f"  Loading {sample} from {mtx_path}")
    # read barcodes/features as strings 
    adata = sc.read_mtx(f"{mtx_path}/matrix.mtx.gz").T
    feats = pd.read_csv(f"{mtx_path}/features.tsv.gz", sep="\t", header=None, dtype=str)
    bcs   = pd.read_csv(f"{mtx_path}/barcodes.tsv.gz", sep="\t", header=None, dtype=str)
    adata.obs_names = bcs[0].values
    adata.var_names = feats[1].values
    adata.var["gene_ids"] = feats[0].values
    adata.var["feature_types"] = feats[2].values
    adata.X = sp.csr_matrix(adata.X)
    adatas.append(adata)

print("Datasets loaded successfully")

#------------------------------------------

#4# Data distribution per sample
print("Exploring data distribution...")
for i, adata in enumerate(adatas):

    summed_expression = np.array(adata.X.sum(axis=1)).flatten()

    print(f"\nSample: {sampleNames[i]}")
    print(f"Cells: {adata.n_obs}")
    print(f"Genes: {adata.n_vars}")

    print("Min UMI:", summed_expression.min())
    print("Median UMI:", np.median(summed_expression))
    print("Max UMI:", summed_expression.max())

    values = np.percentile(summed_expression, PERCENTILES)
    print("UMI percentiles:")
    for p, v in zip(PERCENTILES, values):
        print(f"  {p:>2}% : {v:.1f}")

    qc_rows.append({
        "sample_origin": sampleNames[i],
        "n_cells_loaded": int(adata.n_obs),
        "n_genes_loaded": int(adata.n_vars),
        "umi_min": float(summed_expression.min()),
        "umi_median": float(np.median(summed_expression)),
        "umi_max": float(summed_expression.max()),
        "umi_mean": float(summed_expression.mean()),
    })
    umi_pct_rows.append(
        {"sample_origin": sampleNames[i], **{f"p{p}": float(v) for p, v in zip(PERCENTILES, values)}}
    )

#---------------------------------------

#5# Identify duplicated genes and merge them
for i in range(len(adatas)):
    adata = adatas[i].copy()
    print("Before:", adata.shape)
    gene_names = adata.var_names
    duplicated_genes = gene_names[gene_names.duplicated()].unique()
    print(f"Sample {sampleNames[i]}: {len(duplicated_genes)} duplicated genes")

    for gene in duplicated_genes:
        # gene column indices
        gene_mask = (adata.var_names == gene)
        # sum copies per cell
        summed_expression = np.array(adata[:, gene_mask].X.sum(axis=1)).flatten()
        # keep metadata of the first copy
        gene_var = adata[:, gene_mask].var.iloc[0]
        # drop all copies
        adata = adata[:, ~gene_mask]
        # add back one pooled column
        new_col = ad.AnnData(X=summed_expression[:, None], obs=adata.obs.copy(), var=pd.DataFrame(index=[gene], data=gene_var).T)

        adata = ad.concat([adata, new_col], axis=1)
    adatas[i] = adata
    print("After:", adata.shape)

# check no duplicates remain
for i in range(len(adatas)):
    adata = adatas[i]
    gene_names = adata.var_names
    duplicated_genes = gene_names[gene_names.duplicated()].unique()
    print(sampleNames[i], duplicated_genes)

#----------------------------------------

#6# Add sample suffix to barcodes
for i, sample in enumerate(sampleNames):
    adatas[i].obs_names = adatas[i].obs_names + f"_{sample}"

#----------------------------------------

#7# Per-cell metadata from the sample sheet
meta_cols = ["patient_id", "condition", "Severity", "IBD", "BDRissue", "replicate", "category_plot"]
for i, sample in enumerate(sampleNames):
    adatas[i].obs["sample_origin"] = sample
    for col in meta_cols:
        adatas[i].obs[col] = sample_meta.at[sample, col]

#8# Merge all AnnData objects into one
merged = ad.concat(adatas, merge="same")

merged.obs["sample_origin"] = pd.Categorical(merged.obs["sample_origin"], categories=sampleNames, ordered=True)
merged.obs["category_plot"] = pd.Categorical(merged.obs["category_plot"], categories=category_plot_levels, ordered=True)
merged.obs["condition"]     = pd.Categorical(merged.obs["condition"], categories=condition_levels, ordered=True)
merged.obs["Severity"]      = pd.Categorical(merged.obs["Severity"], categories=severity_levels, ordered=True)
merged.obs["IBD"]           = pd.Categorical(merged.obs["IBD"], categories=ibd_levels, ordered=True)
merged.obs["BDRissue"]      = pd.Categorical(merged.obs["BDRissue"], categories=bdrissue_levels, ordered=True)
merged.obs["replicate"]     = pd.Categorical(merged.obs["replicate"], categories=replicate_levels, ordered=True)
merged.obs["patient_id"]    = merged.obs["patient_id"].astype("category")

# catch level typos in the sample sheet
meta_check = ["condition", "Severity", "IBD", "BDRissue", "replicate"]
assert not merged.obs[meta_check].isna().any().any(), "metadata failed level matching; check SAMPLE_SHEET"

for col in ["category_plot", "patient_id", "condition", "Severity", "IBD", "BDRissue", "replicate"]:
    print(merged.obs[col].value_counts(dropna=False, sort=False))
print(pd.crosstab(merged.obs["condition"], merged.obs["IBD"]))

#--------------------------------------

#8b# QC workbook (02 appends to the same file)
qc_df = samples.merge(pd.DataFrame(qc_rows), on="sample_origin")
totals = {"sample_origin": "ALL", "n_cells_loaded": int(qc_df["n_cells_loaded"].sum())}
qc_df = pd.concat([qc_df, pd.DataFrame([totals])], ignore_index=True)

qc_xlsx = f"{qc_csv_dir}/{DATASET_TAG}_metacell_QC.xlsx"

def _write_sheets(path, sheets):
    """Create or append sheets to an .xlsx workbook."""
    mode = "a" if os.path.exists(path) else "w"
    kw = {"if_sheet_exists": "replace"} if mode == "a" else {}
    with pd.ExcelWriter(path, engine="openpyxl", mode=mode, **kw) as xw:
        for name, d in sheets.items():
            d.to_excel(xw, sheet_name=name[:31], index=False)

_write_sheets(qc_xlsx, {
    "sample_sheet": samples,
    "preprocess_qc_summary": qc_df,
    "umi_percentiles": pd.DataFrame(umi_pct_rows),
})
print(f"\nWrote QC workbook - {qc_xlsx} (sheets: sample_sheet, preprocess_qc_summary, umi_percentiles)")
print(qc_df.to_string(index=False))

#9# Save the merged object
out_path = f"{h5ad_dir}/{DATASET_TAG}_merged_samples.h5ad"
merged.write_h5ad(out_path)
print(f"Saved merged object to {out_path}")
print("Successfully completed")
