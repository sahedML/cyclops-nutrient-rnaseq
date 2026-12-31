import os
import pandas as pd

base = "/beegfs/u/bbd8579/cyclops_denovo/salmon/quants_hard_filtered"

samples = []
for d in sorted(os.listdir(base)):
    qsf = os.path.join(base, d, "quant.sf")
    if os.path.isdir(os.path.join(base, d)) and os.path.isfile(qsf):
        samples.append(d)

merged = None

for sample in samples:
    qsf = os.path.join(base, sample, "quant.sf")
    df = pd.read_csv(qsf, sep="\t")
    df = df[["Name", "NumReads"]].copy()
    df = df.rename(columns={"NumReads": sample})

    if merged is None:
        merged = df
    else:
        merged = merged.merge(df, on="Name", how="outer")

merged = merged.fillna(0)

out = "/beegfs/u/bbd8579/cyclops_denovo/salmon/salmon_counts_matrix.tsv"
merged.to_csv(out, sep="\t", index=False)

print(f"Saved: {out}")
print(f"Rows: {merged.shape[0]}")
print(f"Columns: {merged.shape[1]}")
print("Samples included:", ", ".join(samples))
