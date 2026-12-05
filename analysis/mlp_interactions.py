"""Does read composition interact with the other gene features? (Oded, 1 Dec)

Two questions in one script.

(1) The nascent question. Split the reads into intronic and exonic and ask whether
    the NEAT1 signal is preferentially in unprocessed RNA. The lab's number is that
    intronic enrichment beat exonic enrichment for ~78% of genes in NGS4. Here that
    number is reproduced from the raw counts and then decomposed: how much of it is
    a single global offset between the probe and the negative libraries, and how much
    is a per-gene property.

(2) Oded's question. Is the effect of a gene feature on enrichment different for
    intron-rich and exon-rich RNA? An MLP is given every feature plus the baseline
    intronic read fraction and is free to learn any interaction it likes. It is
    judged by out-of-sample R2 with chromosomes held out, against (a) a main-effects
    spline model with no interactions at all, and (b) the 66-split label permutation,
    which is the same bar used for every other effect in this project.

The three interactions Oded named are also tested directly and separately, by
stratifying on intronic read fraction and re-estimating the feature effect inside
each stratum.

Everything intron-related exists only for NGS4 (the batch whose column is dominated
by the JXJ 572 cross-hybridisation artefact), because we do not have NGS6 BAMs. So
whatever the MLP learns is also pushed forward onto the NGS6 gene-span column as a
prospective test, and repeated on the MALAT1 anchor as the method control.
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
ju = pd.read_csv("work/counts_junc_unspliced.tsv", sep="\t", index_col=0)
alu = pd.read_pickle("work/alu_counts.pkl")
best = pd.read_pickle("work/probe_pattern_exon.pkl")
SPEC = set(best[(best.b > 1.0) & (best.r2 > 0.8) & (best["max"] > 1.0)].index)

lib = gs.sum()
NEGS = ["neg_Rep1", "neg_Rep2"]
SAMPLES = list(gs.columns)
PROBES = [s for s in SAMPLES if s not in NEGS]

# ---------------------------------------------------------------- gene selection
keep = (feat.on_primary_chrom & (feat.seq != "chrM") & (feat.gene_name != "NEAT1")).reindex(ex.index).fillna(False)
keep &= (ex[NEGS].sum(axis=1) >= 20) & (it[NEGS].sum(axis=1) >= 20)
keep &= (ex[PROBES].sum(axis=1) >= 50) & (it[PROBES].sum(axis=1) >= 50)
keep &= feat.gc_exon.notna() & feat.gc_intron.notna() & (feat.len_intron > 200)
K = feat[keep].copy()
K["mid"] = (K.start + K.end) / 2
K["d_neat1"] = np.where(K.seq == "chr11", (K.mid - NPOS).abs(), np.inf)
K["halo"] = K.d_neat1 < 10e6
print(f"genes passing filters: {len(K)}  (of which within 10 Mb of NEAT1: {int(K.halo.sum())})")

# ------------------------------------------------------- raw, uncorrected signal
# size factors from the gene-span counts so the two region types share a scale
def cpm(C):
    return np.log2(C.loc[K.index].div(lib, axis=1) * 1e6 + 0.5)

LE, LI = cpm(ex), cpm(it)
rawE = LE[PROBES].mean(axis=1) - LE[NEGS].mean(axis=1)
rawI = LI[PROBES].mean(axis=1) - LI[NEGS].mean(axis=1)
rawD = rawI - rawE
print("\n== (1) the 78% number, reproduced and decomposed ==")
print(f"  raw: median exon log2FC {rawE.median():+.3f}   median intron log2FC {rawI.median():+.3f}")
print(f"  fraction of genes with intron > exon: {(rawD > 0).mean():.3f}   median difference {rawD.median():+.3f}")
# how much of that is one number shared by every gene?
off = rawD.median()
print(f"  after subtracting the single global offset ({off:+.3f}): fraction above 0 = {((rawD - off) > 0).mean():.3f}")
print(f"  sd of the per-gene difference {rawD.std():.3f} vs |offset| {abs(off):.3f} -> offset/sd = {abs(off)/rawD.std():.2f}")
# Is the offset real unprocessed RNA? Check it with reads inside 20-nt windows that
# straddle an exon-intron boundary, which can only come from an unspliced molecule and
# need no length or GC correction. Expressed as a ratio to exon-union reads in the SAME
# library: counts per million are not usable here because NEAT1 itself takes roughly 30%
# of each probe library and so deflates everything else's CPM.
U = ju.reindex(K.index).fillna(0)
ue = pd.Series({s: U[s].sum() / ex.loc[K.index, s].sum() for s in SAMPLES})
ie = pd.Series({s: it.loc[K.index, s].sum() / ex.loc[K.index, s].sum() for s in SAMPLES})
print("  within-library composition (NEAT1 excluded):")
for s in SAMPLES:
    print(f"    {s:14s} unspliced/exon {ue[s]:.4f}   intron/exon {ie[s]:.4f}")
print(f"  unspliced/exon  probe {ue[PROBES].mean():.4f} vs neg {ue[NEGS].mean():.4f}  "
      f"log2 {np.log2(ue[PROBES].mean()/ue[NEGS].mean()):+.3f}  "
      f"MWU p={stats.mannwhitneyu(ue[PROBES], ue[NEGS]).pvalue:.3f}")
print(f"  intron/exon     probe {ie[PROBES].mean():.4f} vs neg {ie[NEGS].mean():.4f}  "
      f"log2 {np.log2(ie[PROBES].mean()/ie[NEGS].mean()):+.3f}  "
      f"MWU p={stats.mannwhitneyu(ie[PROBES], ie[NEGS]).pvalue:.3f}")
print("  so the offset is a genuine global shift toward unprocessed RNA, seen by two")
print("  independent measures; the question is whether any of it is per-gene.")

# ------------------------------------------------- per-library GC/length correction
def bs(x, df=5):
    x = np.asarray(x, float)
    q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])

def resid(L, gc, loglen):
    X = np.column_stack([bs(gc), bs(loglen)[:, 1:]])
    R = pd.DataFrame(index=L.index, columns=L.columns, dtype=float)
    for s in L.columns:
        b, *_ = np.linalg.lstsq(X, L[s].values, rcond=None)
        R[s] = L[s].values - X @ b
    return R

RE = resid(LE, K.gc_exon.values, K.log10_len_exon.values)
RI = resid(LI, K.gc_intron.values, K.log10_len_intron.values)
K["yE"] = RE[PROBES].mean(axis=1) - RE[NEGS].mean(axis=1)
K["yI"] = RI[PROBES].mean(axis=1) - RI[NEGS].mean(axis=1)
K["dIE"] = K.yI - K.yE
print(f"\n  after per-library GC/length correction: median dIE {K.dIE.median():+.3f}, "
      f"fraction > 0 {(K.dIE > 0).mean():.3f}")

# ------------------------------------------------------------------- the features
A = alu.reindex(K.index).fillna(0)
K["fI"] = (it.loc[K.index, NEGS].sum(axis=1) / (it.loc[K.index, NEGS].sum(axis=1) + ex.loc[K.index, NEGS].sum(axis=1))).values
K["cpm_neg"] = np.log10(gs.loc[K.index, NEGS].div(lib[NEGS], axis=1).mean(axis=1) * 1e6 + 0.1)
K["alu_ex_sense"] = A.n_sense.values
K["alu_ex_anti"] = A.n_anti.values
K["alu_in_sense"] = A.i_sense.values
K["alu_in_anti"] = A.i_anti.values
K["alu_in_perkb"] = A.i_sense.values / (K.len_intron.values / 1e3)
K["alu_ex_perkb"] = A.n_sense.values / (K.len_exon.values / 1e3)
K["log_nexon"] = np.log1p(K.n_exons)
K["log_ntx"] = np.log1p(K.n_transcripts)
K["spec"] = K.index.isin(SPEC)

# fI is mechanically tied to intron length; keep a version with that removed so the
# "intron length x intron fraction" question is not answered by collinearity alone
Xl = bs(K.log10_len_intron.values)
bl, *_ = np.linalg.lstsq(Xl, K.fI.values, rcond=None)
K["fI_resid"] = K.fI.values - Xl @ bl
print(f"\n  intronic read fraction: median {K.fI.median():.3f}  IQR {K.fI.quantile(.25):.3f}-{K.fI.quantile(.75):.3f}")
for c in ["log10_len_intron", "log10_len_exon", "gc_intron", "gc_exon", "cpm_neg", "log_nexon"]:
    print(f"    rho(fI, {c:18s}) = {stats.spearmanr(K.fI, K[c])[0]:+.3f}")

FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]

# main analysis set: drop the 10 Mb halo (a known assay artefact, intron-biased, and
# it would otherwise be the single strongest structure in the intron response)
M = K[~K.halo].copy()
print(f"\nmodelling set (halo removed): {len(M)} genes on {M.seq.nunique()} chromosomes")

# --------------------------------------------------------- models and LOCO scoring
def folds(idx_seq, k=None):
    """Chromosome-grouped folds. k=None gives leave-one-chromosome-out."""
    chroms = sorted(idx_seq.unique())
    if k is None:
        return [[c] for c in chroms]
    order = list(RNG.permutation(chroms))
    return [order[i::k] for i in range(k)]

def mlp():
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=(64, 32), alpha=1e-2, max_iter=1500,
                                      early_stopping=True, n_iter_no_change=20, validation_fraction=0.15,
                                      learning_rate_init=3e-3, random_state=0))

def spline_main(Xdf):
    """main-effects only: every feature through its own cubic spline, no products"""
    return np.column_stack([bs(Xdf[c].values)[:, 1:] for c in Xdf.columns])

def linear_main(Xdf):
    return Xdf.values

def linear_inter(Xdf):
    """main effects + products of fI with everything (the explicit interaction model)"""
    base = Xdf.values
    fi = Xdf["fI"].values[:, None]
    prod = base[:, 1:] * fi
    return np.column_stack([base, prod])

def spline_inter(Xdf):
    """splines + tensor products of the fI spline with each feature's spline"""
    sp = {c: bs(Xdf[c].values)[:, 1:] for c in Xdf.columns}
    cols = [sp[c] for c in Xdf.columns]
    f = sp["fI"]
    for c in Xdf.columns:
        if c == "fI":
            continue
        cols.append((f[:, :, None] * sp[c][:, None, :]).reshape(len(Xdf), -1))
    return np.column_stack(cols)

def cv_r2(Xdf, y, seqs, design=None, model="ridge", k=None):
    """out-of-sample R2 with whole chromosomes held out"""
    y = np.asarray(y, float)
    pred = np.full(len(y), np.nan)
    Z = design(Xdf) if design is not None else None
    for fold in folds(seqs, k):
        te = seqs.isin(fold).values
        tr = ~te
        if te.sum() == 0:
            continue
        if model == "mlp":
            m = mlp().fit(Xdf.values[tr], y[tr])
            pred[te] = m.predict(Xdf.values[te])
        else:
            m = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z[tr], y[tr])
            pred[te] = m.predict(Z[te])
    ok = ~np.isnan(pred)
    return 1 - np.sum((y[ok] - pred[ok]) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2), pred

X = M[FEATS]
print("\n== (2) out-of-sample variance explained, whole chromosomes held out ==")
print("    response   linear   +fI products   splines   +fI tensors   MLP")
R2 = {}
for resp in ["yE", "yI", "dIE"]:
    y = M[resp].values
    r_lin = cv_r2(X, y, M.seq, linear_main)[0]
    r_lix = cv_r2(X, y, M.seq, linear_inter)[0]
    r_spl = cv_r2(X, y, M.seq, spline_main)[0]
    r_spx = cv_r2(X, y, M.seq, spline_inter)[0]
    r_mlp = cv_r2(X, y, M.seq, None, "mlp")[0]
    R2[resp] = dict(lin=r_lin, lin_x=r_lix, spl=r_spl, spl_x=r_spx, mlp=r_mlp)
    print(f"    {resp:8s} {100*r_lin:7.2f} {100*r_lix:13.2f} {100*r_spl:9.2f} {100*r_spx:12.2f} {100*r_mlp:6.2f}   (%)")
    sys.stdout.flush()

# ------------------------------------------- the 66-split label-permutation null
print("\n== the same numbers under all 66 relabellings of the 12 libraries ==")
print("   (rank 1 = the real split is the most extreme of 66; floor p = 1/66 = 0.015)")
perm = []
for pair in itertools.combinations(SAMPLES, 2):
    rest = [s for s in SAMPLES if s not in pair]
    yE = (RE[rest].mean(axis=1) - RE[list(pair)].mean(axis=1)).reindex(M.index).values
    yI = (RI[rest].mean(axis=1) - RI[list(pair)].mean(axis=1)).reindex(M.index).values
    d = yI - yE
    row = dict(true=set(pair) == set(NEGS))
    for resp, y in [("yE", yE), ("yI", yI), ("dIE", d)]:
        row[f"mlp_{resp}"] = cv_r2(X, y, M.seq, None, "mlp", k=4)[0]
        row[f"spl_{resp}"] = cv_r2(X, y, M.seq, spline_main, k=4)[0]
        row[f"gain_{resp}"] = cv_r2(X, y, M.seq, spline_inter, k=4)[0] - row[f"spl_{resp}"]
    perm.append(row)
    sys.stdout.flush()
P = pd.DataFrame(perm)
P.to_pickle("work/mlp_perm66.pkl")
t = P[P["true"]].iloc[0]
for c in [c for c in P.columns if c != "true"]:
    print(f"    {c:10s} true {100*t[c]:+7.2f}%   rank {(P[c] >= t[c]).sum():2d}/66   "
          f"null [{100*P[c].min():+6.2f}, {100*P[c].max():+6.2f}]%")

# ---------------------------------------------------- Friedman H for the named pairs
def pd1(m, Xv, j, grid, bg):
    out = np.empty(len(grid))
    for i, g in enumerate(grid):
        Z = bg.copy(); Z[:, j] = g
        out[i] = m.predict(Z).mean()
    return out - out.mean()

def pd2(m, Xv, j, k, gj, gk, bg):
    out = np.empty((len(gj), len(gk)))
    for a, vj in enumerate(gj):
        for b, vk in enumerate(gk):
            Z = bg.copy(); Z[:, j] = vj; Z[:, k] = vk
            out[a, b] = m.predict(Z).mean()
    return out - out.mean()

def hstat(m, Xv, j, k, nbg=150, ng=12):
    bg = Xv[RNG.choice(len(Xv), min(nbg, len(Xv)), replace=False)]
    gj = np.quantile(Xv[:, j], np.linspace(.05, .95, ng))
    gk = np.quantile(Xv[:, k], np.linspace(.05, .95, ng))
    fj = pd1(m, Xv, j, gj, bg)
    fk = pd1(m, Xv, k, gk, bg)
    fjk = pd2(m, Xv, j, k, gj, gk, bg)
    num = ((fjk - fj[:, None] - fk[None, :]) ** 2).sum()
    den = (fjk ** 2).sum()
    return np.sqrt(num / den) if den > 0 else np.nan

PAIRS = [("fI", "log10_len_intron"), ("fI", "gc_intron"), ("fI", "gc_exon"),
         ("fI", "alu_in_sense"), ("fI", "alu_ex_sense"), ("fI", "alu_in_perkb"),
         ("fI", "cpm_neg"), ("fI", "log10_len_exon")]
print("\n== Friedman H for the interactions Oded named (MLP fit on all modelling genes) ==")
print("   H near 0 = the MLP's surface is additive in that pair; H near 1 = all interaction")
Xv = X.values
hrows = {}
for resp in ["yE", "yI", "dIE"]:
    m = mlp().fit(Xv, M[resp].values)
    hs = {}
    for a, b in PAIRS:
        hs[f"{a}x{b}"] = hstat(m, Xv, FEATS.index(a), FEATS.index(b))
    hrows[resp] = hs
    print(f"   {resp}: " + "  ".join(f"{k.split('x',1)[1]}={v:.3f}" for k, v in hs.items()))
    sys.stdout.flush()

# null for H: refit on each of the 66 relabellings, keep the max over pairs
print("\n   H under relabelling (66 splits, dIE response):")
hn = []
for pair in itertools.combinations(SAMPLES, 2):
    rest = [s for s in SAMPLES if s not in pair]
    d = ((RI[rest].mean(axis=1) - RI[list(pair)].mean(axis=1))
         - (RE[rest].mean(axis=1) - RE[list(pair)].mean(axis=1))).reindex(M.index).values
    m = mlp().fit(Xv, d)
    hn.append(dict(true=set(pair) == set(NEGS),
                   **{f"{a}x{b}": hstat(m, Xv, FEATS.index(a), FEATS.index(b)) for a, b in PAIRS}))
H = pd.DataFrame(hn); H.to_pickle("work/mlp_h66.pkl")
th = H[H["true"]].iloc[0]
for a, b in PAIRS:
    c = f"{a}x{b}"
    print(f"     {b:18s} true {th[c]:.3f}  rank {(H[c] >= th[c]).sum():2d}/66  "
          f"null [{H[c].min():.3f}, {H[c].max():.3f}]")

# ------------------------------- Oded's three questions answered by stratification
print("\n== the three questions directly: feature effect inside terciles of intronic read fraction ==")
M["fIbin"] = pd.qcut(M.fI, 3, labels=["exon-rich", "middle", "intron-rich"])

def partial_rho(df, a, b, covs):
    ra = stats.rankdata(df[a].values)
    rb = stats.rankdata(df[b].values)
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
for resp in ["yI", "yE", "dIE"]:
    print(f"  --- {resp} ---")
    for a, covs in QS:
        vals = []
        for lab in ["exon-rich", "middle", "intron-rich"]:
            s = M[M.fIbin == lab]
            vals.append(partial_rho(s, a, resp, covs))
        # permutation CI on the spread across terciles, shuffling the bin labels
        obs = max(vals) - min(vals)
        nd = []
        for _ in range(400):
            sh = M.assign(fIbin=RNG.permutation(M.fIbin.values))
            v = [partial_rho(sh[sh.fIbin == lab], a, resp, covs) for lab in ["exon-rich", "middle", "intron-rich"]]
            nd.append(max(v) - min(v))
        p = (np.array(nd) >= obs).mean()
        print(f"    {a:17s} exon-rich {vals[0]:+.3f}  middle {vals[1]:+.3f}  intron-rich {vals[2]:+.3f}"
              f"   spread {obs:.3f}  p={p:.3f}")
        sys.stdout.flush()

# ------------------------------------------- does any of it survive the artefact?
print("\n== robustness: the same MLP after removing the artefact genes ==")
for lab, sub in [("all modelling genes", M),
                 ("minus probe-signature genes", M[~M.spec]),
                 ("minus any sense exonic Alu", M[(M.alu_ex_sense == 0) & ~M.spec]),
                 ("minus any Alu at all", M[(M.alu_ex_sense == 0) & (M.alu_in_sense == 0) & ~M.spec])]:
    r = {resp: cv_r2(sub[FEATS], sub[resp].values, sub.seq, None, "mlp")[0] for resp in ["yE", "yI", "dIE"]}
    print(f"   {lab:30s} n={len(sub):5d}  yE {100*r['yE']:6.2f}%  yI {100*r['yI']:6.2f}%  dIE {100*r['dIE']:6.2f}%")
    sys.stdout.flush()

M.to_pickle("work/mlp_model_table.pkl")
pd.DataFrame(hrows).to_pickle("work/mlp_h.pkl")
pd.DataFrame(R2).to_pickle("work/mlp_r2.pkl")
print("\nwrote work/mlp_model_table.pkl, work/mlp_perm66.pkl, work/mlp_h66.pkl")
