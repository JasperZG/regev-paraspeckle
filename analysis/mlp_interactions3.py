"""Part three of the read-composition model (Oded, 1 Dec).

Two jobs.

(1) Redo the 66-split label-permutation null. The first attempt returned NaN: the
    chromosome folds were built from a fresh random permutation inside each fold, so
    some chromosomes were never held out and the predictions were never filled.

(2) Chase down the one interaction that did survive stratification. Intronic Alu
    content predicts intronic enrichment more strongly in intron-rich genes
    (partial rho +0.193 -> +0.309 across terciles of intronic read fraction,
    p < 0.002). That is a genuine interaction and it is exactly what JXJ 572 would
    produce, so it is tested against the internal control: the three NGS4 probe sets
    that contain JXJ 572 against the two that do not. If the interaction is the probe,
    it is present in the first three and absent in the other two.
"""
import itertools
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

lib = gs.sum()
NEGS = ["neg_Rep1", "neg_Rep2"]
SAMPLES = list(gs.columns)
PROBES = [s for s in SAMPLES if s not in NEGS]
# JXJ 572 sits in Region 8, which is in the even half. 20old and 40odd do not carry it.
SETS = {"20old": ["20old_Rep1", "20old_Rep2"], "40old": ["40old_Rep1", "40old_Rep2"],
        "40odd": ["40odd_Rep1", "40odd_Rep2"], "40even": ["40even_Rep1", "40even_Rep2"],
        "80": ["80_Rep1", "80_Rep2"]}
HAS572 = {"20old": False, "40old": True, "40odd": False, "40even": True, "80": True}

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

FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]
M = K[~K.halo].copy()
X = M[FEATS]
Xv = X.values
CHROMS = sorted(M.seq.unique())
ORDER = list(RNG.permutation(CHROMS))
FOLD3 = [ORDER[i::3] for i in range(3)]          # built once, covers every chromosome
assert sorted(c for f in FOLD3 for c in f) == CHROMS
print(f"modelling set: {len(M)} genes, {len(CHROMS)} chromosomes in 3 folds of "
      f"{[len(f) for f in FOLD3]}", flush=True)


def mlp():
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=(64, 32), alpha=1e-2, max_iter=1500,
                                      early_stopping=True, n_iter_no_change=20, validation_fraction=0.15,
                                      learning_rate_init=3e-3, random_state=0))


def spl_main(df, d=5):
    return np.column_stack([bs(df[c].values, d)[:, 1:] for c in df.columns])


def spl_inter(df, d=4):
    sp = {c: bs(df[c].values, d)[:, 1:] for c in df.columns}
    cols = [sp[c] for c in df.columns]
    f = sp["fI"]
    for c in df.columns:
        if c != "fI":
            cols.append((f[:, :, None] * sp[c][:, None, :]).reshape(len(df), -1))
    return np.column_stack(cols)


def cv_r2(y, design=None, kind="ridge", groups=None):
    y = np.asarray(y, float)
    pred = np.full(len(y), np.nan)
    Z = design(X) if design is not None else None
    for fold in (groups or [[c] for c in CHROMS]):
        te = M.seq.isin(fold).values
        tr = ~te
        if te.sum() == 0 or tr.sum() < 50:
            continue
        if kind == "mlp":
            pred[te] = mlp().fit(Xv[tr], y[tr]).predict(Xv[te])
        else:
            pred[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z[tr], y[tr]).predict(Z[te])
    ok = ~np.isnan(pred) & ~np.isnan(y)
    assert ok.mean() > 0.99, f"only {ok.mean():.3f} of genes predicted"
    return 1 - np.sum((y[ok] - pred[ok]) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2)


# ------------------------------------- (1) the 66-split label-permutation null
print("\n== every model under all 66 relabellings of the 12 libraries ==", flush=True)
print("   rank 1 = the real negative-vs-probe split is the most extreme of the 66; floor p = 0.015", flush=True)
rows = []
for n, pair in enumerate(itertools.combinations(SAMPLES, 2)):
    rest = [s for s in SAMPLES if s not in pair]
    yE = (RE[rest].mean(axis=1) - RE[list(pair)].mean(axis=1)).reindex(M.index).values
    yI = (RI[rest].mean(axis=1) - RI[list(pair)].mean(axis=1)).reindex(M.index).values
    r = dict(true=set(pair) == set(NEGS))
    for resp, y in [("yE", yE), ("yI", yI), ("dIE", yI - yE)]:
        r[f"spl_{resp}"] = cv_r2(y, spl_main, groups=FOLD3)
        r[f"mlp_{resp}"] = cv_r2(y, None, "mlp", groups=FOLD3)
    r["gain_dIE"] = cv_r2(yI - yE, spl_inter, groups=FOLD3) - r["spl_dIE"]
    r["gain_yI"] = cv_r2(yI, spl_inter, groups=FOLD3) - r["spl_yI"]
    rows.append(r)
    if (n + 1) % 11 == 0:
        print(f"   ...{n+1}/66", flush=True)
P = pd.DataFrame(rows)
P.to_pickle("work/mlp_perm66.pkl")
t = P[P["true"]].iloc[0]
for c in [c for c in P.columns if c != "true"]:
    print(f"   {c:10s} true {100*t[c]:+7.2f}%   rank {int((P[c] >= t[c]).sum()):2d}/66   "
          f"null [{100*P[c].min():+7.2f}, {100*P[c].max():+7.2f}]%", flush=True)

# ---------- (2) the Alu x read-composition interaction, against the probe control
print("\n== the one surviving interaction, split by whether the probe set carries JXJ 572 ==", flush=True)
LABS = ["exon-rich", "middle", "intron-rich"]
M["fIbin"] = pd.qcut(M.fI, 3, labels=LABS)


def partial_rho(df, a, b, covs):
    ra, rb = stats.rankdata(df[a].values), stats.rankdata(np.asarray(df[b], float))
    Xc = np.column_stack([np.ones(len(df))] + [stats.rankdata(df[c].values) for c in covs])
    pa = ra - Xc @ np.linalg.lstsq(Xc, ra, rcond=None)[0]
    pb = rb - Xc @ np.linalg.lstsq(Xc, rb, rcond=None)[0]
    return np.corrcoef(pa, pb)[0, 1]


COV = ["log10_len_intron", "gc_intron", "cpm_neg"]
shuf = [RNG.permutation(M.fIbin.values) for _ in range(500)]
print(f"   {'probe set':10s} {'572':>4s}  {'exon-rich':>10s} {'middle':>8s} {'intron-rich':>12s} {'spread':>7s} {'p':>6s}", flush=True)
out = []
for s, reps in SETS.items():
    M["ys"] = (RI[reps].mean(axis=1) - RI[NEGS].mean(axis=1)).reindex(M.index).values
    v = [partial_rho(M[M.fIbin == L], "alu_in_sense", "ys", COV) for L in LABS]
    obs = v[2] - v[0]
    nd = []
    for sh in shuf:
        D = M.assign(fIbin=sh)
        w = [partial_rho(D[D.fIbin == L], "alu_in_sense", "ys", COV) for L in LABS]
        nd.append(w[2] - w[0])
    p = (np.abs(np.array(nd)) >= abs(obs)).mean()
    out.append((s, HAS572[s], v, obs, p))
    print(f"   {s:10s} {'yes' if HAS572[s] else 'no':>4s}  {v[0]:+10.3f} {v[1]:+8.3f} {v[2]:+12.3f} "
          f"{obs:+7.3f} {p:6.3f}", flush=True)
yes = [o[3] for o in out if o[1]]
no = [o[3] for o in out if not o[1]]
print(f"   mean rise across terciles: sets with JXJ 572 {np.mean(yes):+.3f}  "
      f"sets without it {np.mean(no):+.3f}", flush=True)
# and the level, not just the slope
print("\n   for reference, the main effect of intronic Alu on intronic enrichment per set:", flush=True)
for s, reps in SETS.items():
    M["ys"] = (RI[reps].mean(axis=1) - RI[NEGS].mean(axis=1)).reindex(M.index).values
    print(f"   {s:10s} {'572 yes' if HAS572[s] else '572 no ':8s} partial rho "
          f"{partial_rho(M, 'alu_in_sense', 'ys', COV):+.3f}", flush=True)
pd.DataFrame(out, columns=["set", "has572", "terciles", "rise", "p"]).to_pickle("work/mlp_alu_by_set.pkl")
print("\nwrote work/mlp_perm66.pkl, work/mlp_alu_by_set.pkl", flush=True)
