"""The one apparent interaction: is it real, or is it measurement noise?

Intronic Alu content predicts intronic enrichment about 60% more strongly in
intron-rich genes than in exon-rich ones (partial rho +0.19 -> +0.31, p < 0.001),
and that gradient is present in all five NGS4 probe sets including the two without
JXJ 572. So it is not the probe.

But an exon-rich gene has few intronic reads, so its intronic enrichment is measured
badly, and a noisily measured response attenuates every correlation toward zero.
That predicts a gradient in EVERY feature, not just Alu, and it predicts that the
gradient disappears once each tercile's correlations are divided by the square root
of that tercile's own reliability. Reliability is measurable here without any model:
the libraries come in two replicates, so the response can be computed twice
independently and the two versions correlated.
"""
import numpy as np, pandas as pd
from scipy import stats

NPOS = (65422774 + 65445540) / 2
feat = pd.read_csv("work/gene_features_gencode_v39.tsv", sep="\t", index_col=0)
ex = pd.read_csv("work/counts_exon.tsv", sep="\t", index_col=0)
it = pd.read_csv("work/counts_intron.tsv", sep="\t", index_col=0)
gs = pd.read_csv("work/counts_genespan.tsv", sep="\t", index_col=0)
alu = pd.read_pickle("work/alu_counts.pkl")
lib = gs.sum()
NEGS = ["neg_Rep1", "neg_Rep2"]
SAMPLES = list(gs.columns)
PROBES = [s for s in SAMPLES if s not in NEGS]
R1 = [s for s in PROBES if s.endswith("Rep1")]
R2 = [s for s in PROBES if s.endswith("Rep2")]

keep = (feat.on_primary_chrom & (feat.seq != "chrM") & (feat.gene_name != "NEAT1")).reindex(ex.index).fillna(False)
keep &= (ex[NEGS].sum(axis=1) >= 20) & (it[NEGS].sum(axis=1) >= 20)
keep &= (ex[PROBES].sum(axis=1) >= 50) & (it[PROBES].sum(axis=1) >= 50)
keep &= feat.gc_exon.notna() & feat.gc_intron.notna() & (feat.len_intron > 200)
K = feat[keep].copy()
K["mid"] = (K.start + K.end) / 2
K = K[~((K.seq == "chr11") & ((K.mid - NPOS).abs() < 10e6))]


def bs(x, df=5):
    x = np.asarray(x, float)
    q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])


def resid(C, gc, loglen):
    L = np.log2(C.loc[K.index].div(lib, axis=1) * 1e6 + 0.5)
    X = np.column_stack([bs(gc), bs(loglen)[:, 1:]])
    R = pd.DataFrame(index=L.index, columns=L.columns, dtype=float)
    for s in L.columns:
        b, *_ = np.linalg.lstsq(X, L[s].values, rcond=None)
        R[s] = L[s].values - X @ b
    return R


RE = resid(ex, K.gc_exon.values, K.log10_len_exon.values)
RI = resid(it, K.gc_intron.values, K.log10_len_intron.values)
A = alu.reindex(K.index).fillna(0)
K["alu_in_sense"], K["alu_ex_sense"] = A.i_sense.values, A.n_sense.values
K["alu_in_perkb"] = A.i_sense.values / (K.len_intron.values / 1e3)
K["cpm_neg"] = np.log10(gs.loc[K.index, NEGS].div(lib[NEGS], axis=1).mean(axis=1) * 1e6 + 0.1)
K["fI"] = (it.loc[K.index, NEGS].sum(axis=1) / (it.loc[K.index, NEGS].sum(axis=1) + ex.loc[K.index, NEGS].sum(axis=1))).values
K["in_reads"] = it.loc[K.index, SAMPLES].sum(axis=1).values

# the response, computed three ways: both replicates, replicate 1 only, replicate 2 only
K["yI"] = RI[PROBES].mean(axis=1) - RI[NEGS].mean(axis=1)
K["yI_A"] = RI[R1].mean(axis=1) - RI["neg_Rep1"]
K["yI_B"] = RI[R2].mean(axis=1) - RI["neg_Rep2"]
K["yE"] = RE[PROBES].mean(axis=1) - RE[NEGS].mean(axis=1)
K["yE_A"] = RE[R1].mean(axis=1) - RE["neg_Rep1"]
K["yE_B"] = RE[R2].mean(axis=1) - RE["neg_Rep2"]

LABS = ["exon-rich", "middle", "intron-rich"]
COV = {"alu_in_sense": ["log10_len_intron", "gc_intron", "cpm_neg"],
       "alu_in_perkb": ["log10_len_intron", "gc_intron", "cpm_neg"],
       "alu_ex_sense": ["log10_len_exon", "gc_exon", "cpm_neg"],
       "gc_intron": ["log10_len_intron", "cpm_neg"],
       "gc_exon": ["log10_len_exon", "cpm_neg"],
       "log10_len_intron": ["gc_intron", "cpm_neg", "log10_len_exon"]}


def pres(df, col, covs):
    r = stats.rankdata(np.asarray(df[col], float))
    Xc = np.column_stack([np.ones(len(df))] + [stats.rankdata(df[c].values) for c in covs])
    return r - Xc @ np.linalg.lstsq(Xc, r, rcond=None)[0]


def report(binby, name):
    K["bin"] = pd.qcut(K[binby], 3, labels=LABS)
    print(f"\n=== stratified by {name} ===", flush=True)
    for resp in ["yI", "yE"]:
        print(f"  --- {resp} ---")
        print(f"  {'feature':18s} {'reliability of the response':>28s}   "
              f"{'observed partial rho':>24s}   {'after disattenuation':>24s}")
        print(f"  {'':18s} {'exon-r':>8s} {'mid':>8s} {'int-r':>9s}   "
              f"{'exon-r':>7s} {'mid':>7s} {'int-r':>8s}   {'exon-r':>7s} {'mid':>7s} {'int-r':>8s}")
        for a, covs in COV.items():
            rel, obs, dis = [], [], []
            for L in LABS:
                s = K[K["bin"] == L]
                pa = pres(s, a, covs)
                bA, bB = pres(s, f"{resp}_A", covs), pres(s, f"{resp}_B", covs)
                rab = np.corrcoef(bA, bB)[0, 1]
                r_mean = 2 * rab / (1 + rab) if rab > 0 else np.nan   # Spearman-Brown
                o = np.corrcoef(pa, pres(s, resp, covs))[0, 1]
                rel.append(r_mean); obs.append(o)
                dis.append(o / np.sqrt(r_mean) if r_mean and r_mean > 0 else np.nan)
            print(f"  {a:18s} {rel[0]:8.3f} {rel[1]:8.3f} {rel[2]:9.3f}   "
                  f"{obs[0]:+7.3f} {obs[1]:+7.3f} {obs[2]:+8.3f}   "
                  f"{dis[0]:+7.3f} {dis[1]:+7.3f} {dis[2]:+8.3f}", flush=True)


report("fI", "intronic read fraction (Oded's variable)")
report("in_reads", "total intronic read depth (noise, not composition)")

print("\n=== how much of the gradient is depth rather than composition? ===", flush=True)
print("  intronic read depth by tercile of intronic read fraction:", flush=True)
K["bin"] = pd.qcut(K.fI, 3, labels=LABS)
for L in LABS:
    s = K[K["bin"] == L]
    print(f"    {L:12s} median intronic reads {s.in_reads.median():9.0f}   "
          f"median exonic reads {ex.loc[s.index, SAMPLES].sum(axis=1).median():9.0f}", flush=True)
print(f"  rho(intronic read fraction, intronic read depth) = "
      f"{stats.spearmanr(K.fI, K.in_reads)[0]:+.3f}", flush=True)
# hold depth fixed and re-split on composition
K["dbin"] = pd.qcut(K.in_reads, 3, labels=[1, 2, 3])
print("\n  the Alu gradient re-measured inside strata of equal intronic read depth:", flush=True)
for d in [1, 2, 3]:
    s = K[K.dbin == d].copy()
    s["b2"] = pd.qcut(s.fI, 3, labels=LABS)
    v = []
    for L in LABS:
        t = s[s["b2"] == L]
        v.append(np.corrcoef(pres(t, "alu_in_sense", COV["alu_in_sense"]),
                             pres(t, "yI", COV["alu_in_sense"]))[0, 1])
    print(f"    depth tercile {d}: exon-rich {v[0]:+.3f}  middle {v[1]:+.3f}  "
          f"intron-rich {v[2]:+.3f}   rise {v[2]-v[0]:+.3f}", flush=True)
