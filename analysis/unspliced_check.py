"""Is the intron-over-exon offset actually more unprocessed RNA?

The offset comes from comparing two region types of very different length and GC, so
it is exactly the quantity a library-composition bias would move. This checks it with
a measure that needs no length or GC correction at all: reads inside 20-nt windows
straddling an exon-intron boundary, which can only come from an unspliced molecule.
Expressed as a ratio to exon-union reads in the same library, it is independent of
library size and of NEAT1's own share of the library.
"""
import numpy as np, pandas as pd
from scipy import stats

feat = pd.read_csv("work/gene_features_gencode_v39.tsv", sep="\t", index_col=0)
ex = pd.read_csv("work/counts_exon.tsv", sep="\t", index_col=0)
it = pd.read_csv("work/counts_intron.tsv", sep="\t", index_col=0)
ju = pd.read_csv("work/counts_junc_unspliced.tsv", sep="\t", index_col=0)
NEGS = ["neg_Rep1", "neg_Rep2"]
SAMPLES = list(ex.columns)
PROBES = [s for s in SAMPLES if s not in NEGS]

keep = (feat.on_primary_chrom & (feat.seq != "chrM") & (feat.gene_name != "NEAT1")).reindex(ex.index).fillna(False)
keep &= (ex[NEGS].sum(axis=1) >= 20) & (it[NEGS].sum(axis=1) >= 20) & (feat.len_intron > 200)
idx = keep.index[keep]
print(f"genes: {len(idx)}")

U, E, I = ju.reindex(idx).fillna(0), ex.loc[idx], it.loc[idx]
print("\nwithin-library composition, all genes pooled, NEAT1 excluded:")
print(f"  {'library':14s} {'unspliced/exon':>15s} {'intron/exon':>13s}")
ue, ie = {}, {}
for s in SAMPLES:
    ue[s] = U[s].sum() / E[s].sum()
    ie[s] = I[s].sum() / E[s].sum()
    print(f"  {s:14s} {ue[s]:15.4f} {ie[s]:13.4f}")
ue, ie = pd.Series(ue), pd.Series(ie)
print(f"\n  unspliced/exon : probe {ue[PROBES].mean():.4f}  neg {ue[NEGS].mean():.4f}  "
      f"log2 {np.log2(ue[PROBES].mean()/ue[NEGS].mean()):+.3f}")
print(f"  intron/exon    : probe {ie[PROBES].mean():.4f}  neg {ie[NEGS].mean():.4f}  "
      f"log2 {np.log2(ie[PROBES].mean()/ie[NEGS].mean()):+.3f}")
print(f"  Mann-Whitney over libraries, unspliced/exon: p={stats.mannwhitneyu(ue[PROBES], ue[NEGS]).pvalue:.3f}")
print(f"  Mann-Whitney over libraries, intron/exon   : p={stats.mannwhitneyu(ie[PROBES], ie[NEGS]).pvalue:.3f}")

# per-gene version of the same thing
k2 = idx[(U.loc[idx, NEGS].sum(axis=1) >= 10) & (U.loc[idx, PROBES].sum(axis=1) >= 20)]
f = lambda c: np.log2((U.loc[k2, c].sum(axis=1) + 0.5) / (E.loc[k2, c].sum(axis=1) + 0.5))
d = f(PROBES) - f(NEGS) - (np.log2(U.loc[k2, PROBES].sum().sum() / E.loc[k2, PROBES].sum().sum())
                           - np.log2(U.loc[k2, NEGS].sum().sum() / E.loc[k2, NEGS].sum().sum()))
print(f"\nper-gene unspliced-to-exon ratio, {len(k2)} genes with enough junction reads:")
print(f"  median shift {d.median():+.3f} log2 after removing the library-level offset; "
      f"fraction above 0 {(d > 0).mean():.3f}")
