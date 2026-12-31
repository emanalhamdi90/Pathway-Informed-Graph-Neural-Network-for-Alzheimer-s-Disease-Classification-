
import argparse
import gzip
import os

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--data_dir", default="data")
args = parser.parse_args()
d = args.data_dir

expr_file = os.path.join(d, "GEO_gene.csv")
meth_file = os.path.join(d, "GEO_meth_cpg.csv")
label_file = os.path.join(d, "GEO_labels_metadata.csv")
annot_file = os.path.join(d, "GEO_meth_annotation.csv")
string_links = os.path.join(d, "9606.protein.links.v12.0.txt.gz")
string_info = os.path.join(d, "9606.protein.info.v12.0.txt.gz")

promoter = {"TSS1500", "TSS200", "5'UTR", "1stExon"}
body = {"Body", "3'UTR", "ExonBnd"}
warnings = []


def get_sep(path):
    f = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    line = f.readline()
    f.close()
    return "\t" if line.count("\t") > line.count(",") else ","


# ---- labels
print("\n--- Labels ---")
lab = pd.read_csv(label_file, sep=get_sep(label_file), dtype=str)
lab["Sample_id"] = lab["Sample_id"].str.strip()
print("samples:", len(lab))
print("columns:", list(lab.columns))
print("diagnosis:", lab["Diagnosis"].value_counts().to_dict())
if lab["Sample_id"].duplicated().any():
    warnings.append("duplicated sample IDs in the label file")
lab = lab.drop_duplicates("Sample_id").set_index("Sample_id")
lab["group"] = lab["Diagnosis"].str.strip().str.upper()
lab = lab[lab["group"].isin(["AD", "ND"])]

# ---- gene expression
print("\n--- Gene expression ---")
expr = pd.read_csv(expr_file, sep=get_sep(expr_file), index_col=0)
expr.index = expr.index.astype(str).str.strip()
expr.columns = expr.columns.astype(str).str.strip()
# the file can be samples x genes or genes x samples
if len(set(expr.columns) & set(lab.index)) > len(set(expr.index) & set(lab.index)):
    expr = expr.T
x = expr.apply(pd.to_numeric, errors="coerce").values
expr_ids = set(expr.index) & set(lab.index)
print("samples:", expr.shape[0], "| genes:", expr.shape[1], "| samples with a label:", len(expr_ids))
print("min %.2f, median %.2f, max %.2f, missing %.2f%%" % (np.nanmin(x), np.nanmedian(x), np.nanmax(x), 100 * np.isnan(x).mean()))
print("duplicated gene names:", expr.columns.duplicated().sum())

# ---- DNA methylation (beta values)
print("\n--- DNA methylation ---")
sep = get_sep(meth_file)
cols = pd.read_csv(meth_file, sep=sep, nrows=0).columns.tolist()
cpgs = [c for c in cols if c != "Sample_id"]
ids = pd.read_csv(meth_file, sep=sep, usecols=["Sample_id"], dtype=str)["Sample_id"].str.strip()
meth_ids = set(ids) & set(lab.index)
print("samples:", len(ids), "| CpGs:", len(cpgs), "| samples with a label:", len(meth_ids))
# check the value range on a random subset of CpGs (the full file is large)
sub = list(np.random.default_rng(0).choice(cpgs, size=min(2000, len(cpgs)), replace=False))
b = pd.read_csv(meth_file, sep=sep, usecols=sub).values.astype(float)
print("min %.3f, median %.3f, max %.3f, missing %.2f%% (on %d CpGs)" % (np.nanmin(b), np.nanmedian(b), np.nanmax(b), 100 * np.isnan(b).mean(), len(sub)))
if np.nanmin(b) < 0 or np.nanmax(b) > 1:
    warnings.append("methylation values are outside 0-1 (M-values instead of beta values?)")

# ---- cohort
print("\n--- Cohort ---")
lab["expr"] = lab.index.isin(expr_ids)
lab["meth"] = lab.index.isin(meth_ids)
lab = lab[lab["expr"] | lab["meth"]]
lab["age_num"] = pd.to_numeric(lab["age"].astype(str).str.extract(r"(\d+)")[0], errors="coerce")
lab["female"] = (lab["gender"].str.strip().str.upper().str[0] == "F").astype(int)

subsets = {
    "all samples": lab,
    "both omics": lab[lab["expr"] & lab["meth"]],
    "methylation only": lab[~lab["expr"] & lab["meth"]],
    "expression only": lab[lab["expr"] & ~lab["meth"]],
}
rows = []
for name, s in subsets.items():
    for g in ["AD", "ND"]:
        t = s[s["group"] == g]
        if len(t) == 0:
            continue
        rows.append([name, g, len(t), "%.1f (%.1f)" % (t["age_num"].mean(), t["age_num"].std()),
                     "%d-%d" % (t["age_num"].min(), t["age_num"].max()),
                     "%d (%.1f%%)" % (t["female"].sum(), 100 * t["female"].mean())])
print(pd.DataFrame(rows, columns=["subset", "group", "n", "age mean (SD)", "age range", "female n (%)"]).to_string(index=False))
print("methylation plates:", lab.loc[lab["meth"], "plate"].nunique())
for c in ["age", "gender", "plate"]:
    n_miss = lab[c].isna().sum()
    if n_miss:
        warnings.append("%d samples with missing %s" % (n_miss, c))

# ---- CpG annotation
print("\n--- CpG annotation ---")
ann = pd.read_csv(annot_file, usecols=["CpG_ID", "UCSC_RefGene_Name", "UCSC_RefGene_Group"], dtype=str).dropna()
links = []
for cg, genes, groups in ann.itertuples(index=False):
    for g, grp in zip(genes.split(";"), groups.split(";")):
        if grp in promoter:
            links.append((cg, g, "promoter"))
        elif grp in body:
            links.append((cg, g, "body"))
links = pd.DataFrame(links, columns=["cpg", "gene", "region"]).drop_duplicates()
links = links[links["cpg"].isin(set(cpgs))]
print("CpG-gene links:", len(links), "| CpGs:", links["cpg"].nunique(), "| genes:", links["gene"].nunique())
print("promoter:", (links["region"] == "promoter").sum(), "| gene body:", (links["region"] == "body").sum())

# ---- STRING (score >= 700)
print("\n--- STRING v12 ---")
if os.path.exists(string_links) and os.path.exists(string_info):
    info = pd.read_csv(string_info, sep="\t", usecols=[0, 1])
    name = dict(zip(info.iloc[:, 0], info.iloc[:, 1]))
    s = pd.read_csv(string_links, sep=" ")
    s = s[s["combined_score"] >= 700]
    edges = set()
    for p1, p2 in zip(s["protein1"].map(name), s["protein2"].map(name)):
        if p1 != p2:
            edges.add(tuple(sorted((p1, p2))))
    genes = {g for e in edges for g in e}
    print("edges:", len(edges), "| genes:", len(genes), "| expression genes in the graph:", len(genes & set(expr.columns)))
else:
    print("STRING files not found in", d)

# ---- summary
print("\n--- Summary ---")
if warnings:
    for w in warnings:
        print("WARNING:", w)
else:
    print("no problems found")
