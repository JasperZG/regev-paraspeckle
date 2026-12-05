"""The NGS3 MALAT1 contrasts, redone with the library labels the data supports.

The BAM filenames for these six libraries are scrambled, and scrambled differently
from the documented count-sheet swap. My earlier analysis applied the count-sheet
swap to BAM-derived counts. Two things follow, and only one of them is a problem.

Settled from the data (analysis/malat1_blockers2.py):
  negatives  MALAT1_40probes_Rep1, MALAT1_neg_Rep1      MALAT1 at 4.8 / 5.9% of nuclear
  pair B     MALAT1_40block_Rep1,  MALAT1_neg_Rep2      42.5 / 39.1%,  shape r = 0.995
  pair C     MALAT1_40block_Rep2,  MALAT1_40probes_Rep2 36.6 / 37.8%,  shape r = 0.991
Between pairs the shape correlation is 0.43-0.74, so the pairing is not in doubt.

My old swap put both true negatives in the negative group, so every MALAT1-against-
negative result stands. But it split pair B and pair C across my two "conditions",
so what I called "40 probes" and "40 block" were two arbitrary mixtures of the same
four positive libraries. Here they are redone as pair B and pair C.

Which pair carries the blocking oligos is NOT established here. Every blocker sits
within 200 nt of an RT probe and none is isolated, so the coverage-geometry test the
folder's README uses is confounded by probe-driven structure. Labelled by pair.
"""
import numpy as np, pandas as pd
from scipy import stats

NPOS = (65422774 + 65445540) / 2
MPOS = (65497688 + 65506516) / 2


def strip(d):
    d = d.copy(); d.index = d.index.astype(str).str.split(".").str[0]
    return d[~d.index.duplicated()]


feat = strip(pd.read_csv("work/gene_features_gencode_v39.tsv", sep="\t", index_col=0))
gs = strip(pd.read_csv("work/counts_malat1_gene_span.tsv", sep="\t", index_col=0))
ex = strip(pd.read_csv("work/counts_malat1_exon.tsv", sep="\t", index_col=0))
it = strip(pd.read_csv("work/counts_malat1_intron.tsv", sep="\t", index_col=0))

NEG = ["MALAT1_40probes_Rep1", "MALAT1_neg_Rep1"]
GRP = {"NGS2 MALAT1": (["MALAT1_POS_Rep1", "MALAT1_POS_Rep2"], ["MALAT1_NEG_Rep1", "MALAT1_NEG_Rep2"]),
       "NGS3 pair B": (["MALAT1_40block_Rep1", "MALAT1_neg_Rep2"], NEG),
       "NGS3 pair C": (["MALAT1_40block_Rep2", "MALAT1_40probes_Rep2"], NEG),
       "NGS3 both pairs": (["MALAT1_40block_Rep1", "MALAT1_neg_Rep2",
                            "MALAT1_40block_Rep2", "MALAT1_40probes_Rep2"], NEG)}
OLD = {"old 'NGS3 40 probes'": (["MALAT1_neg_Rep2", "MALAT1_40probes_Rep2"], NEG),
       "old 'NGS3 40 block'": (["MALAT1_40block_Rep1", "MALAT1_40block_Rep2"], NEG)}


def sizefactors(C):
    lg = np.log(C.replace(0, np.nan))
    return np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))


def lfc(C, pos, neg):
    C = C.loc[(C[pos + neg] > 0).all(axis=1)]
    n = C[pos + neg].div(sizefactors(C[pos + neg]), axis=1)
    return np.log2(n[pos].mean(axis=1) / n[neg].mean(axis=1))


def spliceosomal(idx):
    nm = feat.gene_name.reindex(idx)
    return np.array([isinstance(x, str) and not x.endswith("P")
                     and x.startswith(("RNU1-", "RNVU1-", "RNU2-", "RNU4-", "RNU5",
                                       "RNU11", "RNU12", "RNU6ATAC")) for x in nm])


print("== the result the whole method control rests on: spliceosomal snRNAs ==")
print(f"   {'contrast':22s} {'n snRNA':>8s} {'snRNA median':>13s} {'mRNA median':>12s} "
      f"{'MALAT1':>8s} {'NEAT1':>8s} {'MWU p':>10s}")
for lab, (pos, neg) in list(GRP.items()) + list(OLD.items()):
    y = lfc(gs, pos, neg)
    sn = spliceosomal(y.index)
    nm = feat.gene_name.reindex(y.index)
    mrna = (feat.gene_type.reindex(y.index) == "protein_coding").values
    p = stats.mannwhitneyu(y[sn], y[mrna]).pvalue
    print(f"   {lab:22s} {int(sn.sum()):8d} {y[sn].median():+13.3f} {y[mrna].median():+12.3f} "
          f"{y[nm.eq('MALAT1').fillna(False)].median():+8.2f} "
          f"{y[nm.eq('NEAT1').fillna(False)].median():+8.2f} {p:10.1e}")

print("\n== the locus-proximity halo around MALAT1, intron and exon ==")


def bs(x, df=5):
    x = np.asarray(x, float); q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])


def halo(pos, neg):
    k = ((ex[pos + neg].min(axis=1) > 0) & (it[pos + neg].min(axis=1) > 0)
         & feat.on_primary_chrom.reindex(ex.index).fillna(False)
         & feat.gc_exon.reindex(ex.index).notna() & (feat.len_intron.reindex(ex.index) > 200)
         & ~feat.gene_name.reindex(ex.index).isin(["MALAT1", "NEAT1"]).fillna(False))
    i = k.index[k]
    f = feat.reindex(i)
    out = {}
    for nm, C, gc, ln in [("intron", it, f.gc_intron, f.log10_len_intron),
                          ("exon", ex, f.gc_exon, f.log10_len_exon)]:
        sf = sizefactors(C.loc[i, pos + neg])
        Lg = np.log2(C.loc[i, pos + neg].div(sf, axis=1) + 0.5)
        X = np.column_stack([bs(gc.values), bs(ln.values)[:, 1:]])
        R = pd.DataFrame({s: Lg[s].values - X @ np.linalg.lstsq(X, Lg[s].values, rcond=None)[0]
                          for s in Lg.columns}, index=i)
        out[nm] = R[pos].mean(axis=1) - R[neg].mean(axis=1)
    mid = (f.start + f.end) / 2
    d = np.where(f.seq == "chr11", (mid - MPOS).abs(), np.inf)
    return out, d


print(f"   {'contrast':22s} {'<0.5 Mb intron':>15s} {'exon':>7s} {'<2 Mb intron':>14s} {'exon':>7s} {'n<2Mb':>7s}")
for lab, (pos, neg) in GRP.items():
    o, d = halo(pos, neg)
    m05, m2 = d < 0.5e6, d < 2e6
    print(f"   {lab:22s} {o['intron'][m05].mean():+15.3f} {o['exon'][m05].mean():+7.3f} "
          f"{o['intron'][m2].mean():+14.3f} {o['exon'][m2].mean():+7.3f} {int(m2.sum()):7d}")

print("\n== the intron-minus-exon offset ==")
print(f"   {'contrast':22s} {'n':>6s} {'offset':>8s} {'% I>E':>7s} {'% above own offset':>19s}")
for lab, (pos, neg) in list(GRP.items()) + list(OLD.items()):
    k = ((ex[pos + neg].min(axis=1) > 0) & (it[pos + neg].min(axis=1) > 0)
         & feat.on_primary_chrom.reindex(ex.index).fillna(False)
         & (feat.len_intron.reindex(ex.index) > 200)
         & ~feat.gene_name.reindex(ex.index).eq("MALAT1").fillna(False))
    i = k.index[k]
    # ONE set of size factors, from the gene-span counts, applied to both region
    # types. Separate per-region factors would force the offset to zero by
    # construction, since the offset is exactly the relative scaling of the two.
    sf = sizefactors(gs.loc[i, pos + neg])
    E = np.log2(ex.loc[i, pos + neg].div(sf, axis=1) + 0.5)
    I = np.log2(it.loc[i, pos + neg].div(sf, axis=1) + 0.5)
    d = (I[pos].mean(axis=1) - I[neg].mean(axis=1)) - (E[pos].mean(axis=1) - E[neg].mean(axis=1))
    print(f"   {lab:22s} {len(i):6d} {d.median():+8.3f} {100*(d>0).mean():7.1f} "
          f"{100*((d-d.median())>0).mean():19.1f}")
