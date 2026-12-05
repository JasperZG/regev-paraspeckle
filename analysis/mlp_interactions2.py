"""Part two of the read-composition model (Oded, 1 Dec): the nulls.

Stage one (analysis/mlp_interactions.py) reproduced the 78% number, decomposed it,
and scored every model out of sample. This stage asks whether any of the structure
it found is more than what an arbitrary relabelling of the same twelve libraries
produces, tests the three interactions Oded named one at a time, and checks what is
left after the JXJ 572 genes are removed.
"""
import itertools, sys
import numpy as np, pandas as pd
from scipy import stats
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import RidgeCV

RNG = np.random.default_rng(11)
NPOS = (65422774 + 65445540) / 2

feat = pd.read_csv("work/gene_features_gencode_v39.tsv", sep="\t", index_col=0)
ex = pd.read_csv("work/counts_exon.tsv", sep="\t", index_col=0)
it = pd.read_csv("work/counts_intron.tsv", sep="\t", index_col=0)
gs = pd.read_csv("work/counts_genespan.tsv", sep="\t", index_col=0)
alu = pd.read_pickle("work/alu_counts.pkl")
best = pd.read_pickle("work/probe_pattern_exon.pkl")
SPEC = set(best[(best.b > 1.0) & (best.r2 > 0.8) & (best["max"] > 1.0)].index)

lib = gs.sum()
NEGS = ["neg_Rep1", "neg_Rep2"]
SAMPLES = list(gs.columns)
PROBES = [s for s in SAMPLES if s not in NEGS]

keep = (feat.on_primary_chrom & (feat.seq != "chrM") & (feat.gene_name != "NEAT1")).reindex(ex.index).fillna(False)
keep &= (ex[NEGS].sum(axis=1) >= 20) & (it[NEGS].sum(axis=1) >= 20)
keep &= (ex[PROBES].sum(axis=1) >= 50) & (it[PROBES].sum(axis=1) >= 50)
keep &= feat.gc_exon.notna() & feat.gc_intron.notna() & (feat.len_intron > 200)
K = feat[keep].copy()
K["mid"] = (K.start + K.end) / 2
K["halo"] = (K.seq == "chr11") & ((K.mid - NPOS).abs() < 10e6)

def bs(x, df=5):
    x = np.asarray(x, float)
    q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])

def cpm(C):
    return np.log2(C.loc[K.index].div(lib, axis=1) * 1e6 + 0.5)

def resid(L, gc, loglen):
    X = np.column_stack([bs(gc), bs(loglen)[:, 1:]])
    R = pd.DataFrame(index=L.index, columns=L.columns, dtype=float)
    for s in L.columns:
        b, *_ = np.linalg.lstsq(X, L[s].values, rcond=None)
        R[s] = L[s].values - X @ b
    return R

RE = resid(cpm(ex), K.gc_exon.values, K.log10_len_exon.values)
RI = resid(cpm(it), K.gc_intron.values, K.log10_len_intron.values)
K["yE"] = RE[PROBES].mean(axis=1) - RE[NEGS].mean(axis=1)
K["yI"] = RI[PROBES].mean(axis=1) - RI[NEGS].mean(axis=1)
K["dIE"] = K.yI - K.yE

A = alu.reindex(K.index).fillna(0)
K["fI"] = (it.loc[K.index, NEGS].sum(axis=1) / (it.loc[K.index, NEGS].sum(axis=1) + ex.loc[K.index, NEGS].sum(axis=1))).values
K["cpm_neg"] = np.log10(gs.loc[K.index, NEGS].div(lib[NEGS], axis=1).mean(axis=1) * 1e6 + 0.1)
K["alu_ex_sense"], K["alu_ex_anti"] = A.n_sense.values, A.n_anti.values
K["alu_in_sense"], K["alu_in_anti"] = A.i_sense.values, A.i_anti.values
K["alu_in_perkb"] = A.i_sense.values / (K.len_intron.values / 1e3)
K["alu_ex_perkb"] = A.n_sense.values / (K.len_exon.values / 1e3)
K["log_nexon"], K["log_ntx"] = np.log1p(K.n_exons), np.log1p(K.n_transcripts)
K["spec"] = K.index.isin(SPEC)

FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]
M = K[~K.halo].copy()
X = M[FEATS]
Xv = X.values
print(f"modelling set: {len(M)} genes, {len(FEATS)} features", flush=True)

def mlp():
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=(64, 32), alpha=1e-2, max_iter=1500,
                                      early_stopping=True, n_iter_no_change=20, validation_fraction=0.15,
                                      learning_rate_init=3e-3, random_state=0))

def spline_main(df, d=5):
    return np.column_stack([bs(df[c].values, d)[:, 1:] for c in df.columns])

def spline_inter(df, d=4):
    sp = {c: bs(df[c].values, d)[:, 1:] for c in df.columns}
    cols = [sp[c] for c in df.columns]
    f = sp["fI"]
    for c in df.columns:
        if c != "fI":
            cols.append((f[:, :, None] * sp[c][:, None, :]).reshape(len(df), -1))
    return np.column_stack(cols)

CHROMS = sorted(M.seq.unique())
FOLD3 = [list(RNG.permutation(CHROMS))[i::3] for i in range(3)]

def cv_r2(y, design=None, model="ridge", groups=None):
    y = np.asarray(y, float)
    pred = np.full(len(y), np.nan)
    Z = design(X) if design is not None else None
    for fold in (groups or [[c] for c in CHROMS]):
        te = M.seq.isin(fold).values
        tr = ~te
        if model == "mlp":
            pred[te] = mlp().fit(Xv[tr], y[tr]).predict(Xv[te])
        else:
            pred[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z[tr], y[tr]).predict(Z[te])
    return 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)

# -------------------------------------------- 66-split label-permutation null
print("\n== every number under all 66 relabellings of the 12 libraries ==", flush=True)
print("   rank 1 = the real neg-vs-probe split is the most extreme of the 66; floor p = 0.015", flush=True)
rows = []
for n, pair in enumerate(itertools.combinations(SAMPLES, 2)):
    rest = [s for s in SAMPLES if s not in pair]
    yE = (RE[rest].mean(axis=1) - RE[list(pair)].mean(axis=1)).reindex(M.index).values
    yI = (RI[rest].mean(axis=1) - RI[list(pair)].mean(axis=1)).reindex(M.index).values
    r = dict(true=set(pair) == set(NEGS))
    for resp, y in [("yE", yE), ("yI", yI), ("dIE", yI - yE)]:
        r[f"spl_{resp}"] = cv_r2(y, spline_main, groups=FOLD3)
        r[f"mlp_{resp}"] = cv_r2(y, None, "mlp", groups=FOLD3)
    r["gain_dIE"] = cv_r2(yI - yE, spline_inter, groups=FOLD3) - r["spl_dIE"]
    rows.append(r)
    if (n + 1) % 11 == 0:
        print(f"   ...{n+1}/66 splits", flush=True)
P = pd.DataFrame(rows)
P.to_pickle("work/mlp_perm66.pkl")
t = P[P["true"]].iloc[0]
for c in [c for c in P.columns if c != "true"]:
    print(f"   {c:10s} true {100*t[c]:+7.2f}%   rank {int((P[c] >= t[c]).sum()):2d}/66   "
          f"null [{100*P[c].min():+6.2f}, {100*P[c].max():+6.2f}]%", flush=True)

# ------------------------------------------------ Friedman H for the named pairs
def pd1(m, j, grid, bg):
    out = np.array([m.predict(np.where(np.arange(bg.shape[1]) == j, g, bg)).mean() for g in grid])
    return out - out.mean()

def pd2(m, j, k, gj, gk, bg):
    out = np.empty((len(gj), len(gk)))
    for a, vj in enumerate(gj):
        Z = bg.copy(); Z[:, j] = vj
        for b, vk in enumerate(gk):
            Z[:, k] = vk
            out[a, b] = m.predict(Z).mean()
    return out - out.mean()

def hstat(m, j, k, bg, ng=12):
    gj = np.quantile(Xv[:, j], np.linspace(.05, .95, ng))
    gk = np.quantile(Xv[:, k], np.linspace(.05, .95, ng))
    fj, fk = pd1(m, j, gj, bg), pd1(m, k, gk, bg)
    fjk = pd2(m, j, k, gj, gk, bg)
    num = ((fjk - fj[:, None] - fk[None, :]) ** 2).sum()
    den = (fjk ** 2).sum()
    return np.sqrt(num / den) if den > 0 else np.nan

PAIRS = [("fI", "log10_len_intron"), ("fI", "gc_intron"), ("fI", "gc_exon"),
         ("fI", "alu_in_sense"), ("fI", "alu_ex_sense"), ("fI", "alu_in_perkb"),
         ("fI", "log10_len_exon"), ("fI", "cpm_neg")]
BG = Xv[RNG.choice(len(Xv), 200, replace=False)]
print("\n== Friedman H: how much of the MLP's surface is interaction, pair by pair ==", flush=True)
print("   0 = perfectly additive in that pair, 1 = pure interaction", flush=True)
hobs = {}
for resp in ["yE", "yI", "dIE"]:
    m = mlp().fit(Xv, M[resp].values)
    hobs[resp] = {f"{a}x{b}": hstat(m, FEATS.index(a), FEATS.index(b), BG) for a, b in PAIRS}
    print(f"   {resp:4s} " + "  ".join(f"{k.split('x',1)[1]}={v:.3f}" for k, v in hobs[resp].items()), flush=True)
pd.DataFrame(hobs).to_pickle("work/mlp_h.pkl")

print("\n   the same H values under the 66 relabellings (dIE response):", flush=True)
hn = []
for pair in itertools.combinations(SAMPLES, 2):
    rest = [s for s in SAMPLES if s not in pair]
    d = ((RI[rest].mean(axis=1) - RI[list(pair)].mean(axis=1))
         - (RE[rest].mean(axis=1) - RE[list(pair)].mean(axis=1))).reindex(M.index).values
    m = mlp().fit(Xv, d)
    hn.append(dict(true=set(pair) == set(NEGS),
                   **{f"{a}x{b}": hstat(m, FEATS.index(a), FEATS.index(b), BG) for a, b in PAIRS}))
H = pd.DataFrame(hn); H.to_pickle("work/mlp_h66.pkl")
th = H[H["true"]].iloc[0]
for a, b in PAIRS:
    c = f"{a}x{b}"
    print(f"     {b:18s} true {th[c]:.3f}   rank {int((H[c] >= th[c]).sum()):2d}/66   "
          f"null [{H[c].min():.3f}, {H[c].max():.3f}]", flush=True)

# ------------------------- the three questions, one at a time, by stratification
print("\n== the three questions directly: feature effect inside terciles of intronic read fraction ==", flush=True)
M["fIbin"] = pd.qcut(M.fI, 3, labels=["exon-rich", "middle", "intron-rich"])
LABS = ["exon-rich", "middle", "intron-rich"]

def partial_rho(df, a, b, covs):
    ra, rb = stats.rankdata(df[a].values), stats.rankdata(df[b].values)
    Xc = np.column_stack([np.ones(len(df))] + [stats.rankdata(df[c].values) for c in covs])
    pa = ra - Xc @ np.linalg.lstsq(Xc, ra, rcond=None)[0]
    pb = rb - Xc @ np.linalg.lstsq(Xc, rb, rcond=None)[0]
    return np.corrcoef(pa, pb)[0, 1]

QS = [("log10_len_intron", ["gc_intron", "cpm_neg", "log10_len_exon"]),
      ("gc_intron", ["log10_len_intron", "cpm_neg"]),
      ("gc_exon", ["log10_len_exon", "cpm_neg"]),
      ("alu_in_sense", ["log10_len_intron", "gc_intron", "cpm_neg"]),
      ("alu_ex_sense", ["log10_len_exon", "gc_exon", "cpm_neg"]),
      ("alu_in_perkb", ["log10_len_intron", "gc_intron", "cpm_neg"])]
NPERM = 500
shuf = [RNG.permutation(M.fIbin.values) for _ in range(NPERM)]
for resp in ["yI", "yE", "dIE"]:
    print(f"  --- {resp} ---", flush=True)
    for a, covs in QS:
        v = [partial_rho(M[M.fIbin == lab], a, resp, covs) for lab in LABS]
        obs = max(v) - min(v)
        nd = []
        for sh in shuf:
            D = M.assign(fIbin=sh)
            w = [partial_rho(D[D.fIbin == lab], a, resp, covs) for lab in LABS]
            nd.append(max(w) - min(w))
        p = (np.array(nd) >= obs).mean()
        print(f"    {a:17s} exon-rich {v[0]:+.3f}  middle {v[1]:+.3f}  intron-rich {v[2]:+.3f}"
              f"   spread {obs:.3f}  p={p:.3f}", flush=True)

# --------------------------------------------- what survives removing the artefact
print("\n== robustness: the same MLP after removing the JXJ 572 substrate ==", flush=True)
for lab, sub in [("all modelling genes", M),
                 ("minus probe-signature genes", M[~M.spec]),
                 ("minus any sense exonic Alu", M[(M.alu_ex_sense == 0) & ~M.spec]),
                 ("minus any sense Alu at all", M[(M.alu_ex_sense == 0) & (M.alu_in_sense == 0) & ~M.spec])]:
    out = []
    for resp in ["yE", "yI", "dIE"]:
        y = sub[resp].values
        pred = np.full(len(y), np.nan)
        for c in sorted(sub.seq.unique()):
            te = (sub.seq == c).values; tr = ~te
            if tr.sum() < 50 or te.sum() == 0:
                continue
            pred[te] = mlp().fit(sub[FEATS].values[tr], y[tr]).predict(sub[FEATS].values[te])
        ok = ~np.isnan(pred)
        out.append(1 - np.sum((y[ok] - pred[ok]) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2))
    print(f"   {lab:30s} n={len(sub):5d}  yE {100*out[0]:6.2f}%  yI {100*out[1]:6.2f}%  dIE {100*out[2]:6.2f}%", flush=True)

M.to_pickle("work/mlp_model_table.pkl")
print("\nwrote work/mlp_perm66.pkl, work/mlp_h.pkl, work/mlp_h66.pkl, work/mlp_model_table.pkl", flush=True)
