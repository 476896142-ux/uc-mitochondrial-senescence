from pathlib import Path
import os
PROJECT_ROOT = Path(os.environ["PROJECT_ROOT"]).expanduser().resolve()
(PROJECT_ROOT / "05_results/09_singlecell").mkdir(parents=True, exist_ok=True)

import numpy as np
import pandas as pd

path = str(PROJECT_ROOT / "02_data/GSE116222/GSE116222_Expression_matrix.txt.gz")
out = str(PROJECT_ROOT / "05_results/09_singlecell/GSE116222_pseudobulk.csv")

col_sums = None
cols = None
gene_rows = {}
chunks = pd.read_csv(path, sep="\t", chunksize=2000, index_col=0)
for ch in chunks:
    if col_sums is None:
        cols = np.array(ch.columns.tolist())
        col_sums = np.zeros(len(cols), dtype=np.float64)
    col_sums += ch.sum(axis=0).to_numpy(dtype=np.float64)
    for g in ("MTHFD2", "ME2"):
        if g in ch.index:
            gene_rows[g] = ch.loc[g].to_numpy(dtype=np.float64)

print("cells", len(cols), "genes captured", list(gene_rows))

sample = np.array([c.split("-")[-1] for c in cols])
samples = sorted(set(sample))
cond_map = {"1": "healthy", "2": "non_inflamed", "3": "inflamed"}

rows = []
for s in samples:
    mask = sample == s
    total = col_sums[mask].sum()
    for g in ("MTHFD2", "ME2"):
        if g not in gene_rows:
            continue
        gsum = gene_rows[g][mask].sum()
        cpm = gsum / total * 1e6
        rows.append({"sample": s, "condition": cond_map.get(s[-1], "NA"),
                     "gene": g, "pseudobulk_counts": gsum,
                     "total_counts": total, "CPM": cpm, "log2CPM": np.log2(cpm + 1)})

df = pd.DataFrame(rows)
df.to_csv(out, index=False)
print(df.sort_values(["gene", "condition"]).to_string(index=False))

try:
    from scipy.stats import kruskal
    for g in df["gene"].unique():
        d = df[df.gene == g]
        groups = [d[d.condition == c]["log2CPM"].values for c in ("healthy", "non_inflamed", "inflamed")]
        h, p = kruskal(*groups)
        print(f"Kruskal-Wallis {g}: H={h:.3f} p={p:.4f}")
except Exception as e:
    print("scipy unavailable:", e)
