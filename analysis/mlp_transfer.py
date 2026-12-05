"""Two controls on the read-composition model (Oded, 1 Dec).

A. Does the intron-over-exon offset belong to NEAT1 or to the assay? The same
   decomposition is run on the three MALAT1 pulldowns. MALAT1 is a speckle RNA in
   fibroblasts, so if the offset is the same size there it is a property of the
   method, exactly as the locus-proximity halo turned out to be.

B. Does anything the MLP learns in NGS4 transfer? NGS4 is the batch whose column is
   dominated by the JXJ 572 cross-hybridisation artefact. NGS6 is the clean batch
   (12 negatives, no JXJ 572). Fit every model on the NGS4 gene-span column and score
   it, unchanged, against NGS6. A model that has learned biology predicts NGS6; a
   model that has learned the artefact does not.
"""
import numpy as np, pandas as pd
from scipy import stats
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import RidgeCV

RNG = np.random.default_rng(11)
NPOS = (65422774 + 65445540) / 2

def strip(df):
    df = df.copy()
    df.index = df.index.str.split(".").str[0]
    return df[~df.index.duplicated()]

feat = strip(pd.read_csv("work/gene_features_gencode_v39.tsv", sep="\t", index_col=0))
alu = strip(pd.read_pickle("work/alu_counts.pkl"))

def bs(x, df=5):
    x = np.asarray(x, float)
    q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])

def sizefactors(C):
    lg = np.log(C.replace(0, np.nan))
    return np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))

# =========================================================== A. the MALAT1 anchor
print("== A. is the intron-over-exon offset specific to NEAT1? ==")
# NGS3 MALAT1 library labels, resolved from the data in analysis/malat1_blockers2.py.
# The BAM filenames are scrambled, and scrambled more widely than the documented
# count-sheet swap. Coverage shape pairs them at r = 0.981-0.995 within a pair against
# 0.43-0.74 between, and MALAT1's share of nuclear reads says which pair is the
# negatives (4.8 / 5.9% against 36.6-42.5%). Which positive pair carries the blocking
# oligos is NOT resolvable from coverage: every blocker sits within 200 nt of an RT
# probe and none is isolated. So they are named by pair, not by condition.
M3_NEG = ["MALAT1_40probes_Rep1", "MALAT1_neg_Rep1"]
M3_PAIR_B = ["MALAT1_40block_Rep1", "MALAT1_neg_Rep2"]
M3_PAIR_C = ["MALAT1_40block_Rep2", "MALAT1_40probes_Rep2"]
mex = strip(pd.read_csv("work/counts_malat1_exon.tsv", sep="\t", index_col=0))
mit = strip(pd.read_csv("work/counts_malat1_intron.tsv", sep="\t", index_col=0))
mgs = strip(pd.read_csv("work/counts_malat1_gene_span.tsv", sep="\t", index_col=0))

CONTRASTS = [
    ("NEAT1 / HeLa (NGS4, 10 probe libs)", None, None),
    ("MALAT1 / HFF (NGS2)", ["MALAT1_POS_Rep1", "MALAT1_POS_Rep2"], ["MALAT1_NEG_Rep1", "MALAT1_NEG_Rep2"]),
    ("MALAT1 / HFF (NGS3, pair B)", M3_PAIR_B, M3_NEG),
    ("MALAT1 / HFF (NGS3, pair C)", M3_PAIR_C, M3_NEG),
]

def decompose(ex, it, gs, pos, neg, anchor_name):
    sf = sizefactors(gs[pos + neg])
    k = ((ex[neg].sum(axis=1) >= 20) & (it[neg].sum(axis=1) >= 20)
         & (ex[pos].sum(axis=1) >= 20) & (it[pos].sum(axis=1) >= 20))
    f = feat.reindex(ex.index)
    k &= f.on_primary_chrom.fillna(False) & (f.seq != "chrM") & (f.gene_name != anchor_name) & (f.len_intron > 200)
    idx = k.index[k]
    E = np.log2(ex.loc[idx, pos + neg].div(sf, axis=1) + 0.5)
    I = np.log2(it.loc[idx, pos + neg].div(sf, axis=1) + 0.5)
    yE = E[pos].mean(axis=1) - E[neg].mean(axis=1)
    yI = I[pos].mean(axis=1) - I[neg].mean(axis=1)
    d = yI - yE
    return len(idx), yE.median(), yI.median(), d.median(), (d > 0).mean(), ((d - d.median()) > 0).mean(), d.std()

nex = strip(pd.read_csv("work/counts_exon.tsv", sep="\t", index_col=0))
nit = strip(pd.read_csv("work/counts_intron.tsv", sep="\t", index_col=0))
ngsp = strip(pd.read_csv("work/counts_genespan.tsv", sep="\t", index_col=0))
NNEG = ["neg_Rep1", "neg_Rep2"]
NPROBE = [c for c in ngsp.columns if c not in NNEG]

print(f"  {'contrast':36s} {'n':>5s} {'medE':>7s} {'medI':>7s} {'offset':>7s} {'frac I>E':>9s} {'frac>offset':>12s} {'sd':>6s}")
rows = []
for lab, pos, neg in CONTRASTS:
    if pos is None:
        r = decompose(nex, nit, ngsp, NPROBE, NNEG, "NEAT1")
    else:
        r = decompose(mex, mit, mgs, pos, neg, "MALAT1")
    rows.append((lab,) + r)
    print(f"  {lab:36s} {r[0]:5d} {r[1]:+7.3f} {r[2]:+7.3f} {r[3]:+7.3f} {r[4]:9.3f} {r[5]:12.3f} {r[6]:6.3f}")

# =============================================== B. does the NGS4 model predict NGS6
print("\n== B. transfer from NGS4 (artefact-dominated) to NGS6 (clean) ==")
A = alu.reindex(feat.index).fillna(0)
lib4 = ngsp.sum()
G = np.log2(ngsp.div(lib4, axis=1) * 1e6 + 0.5)
keep = ((ngsp[NNEG].sum(axis=1) >= 20) & (ngsp[NPROBE].sum(axis=1) >= 50)
        & feat.on_primary_chrom.fillna(False) & (feat.seq != "chrM") & (feat.gene_name != "NEAT1")
        & feat.gc_gene.notna() & feat.gc_exon.notna() & feat.gc_intron.notna() & (feat.len_intron > 200))
K = feat[keep].copy()
K["mid"] = (K.start + K.end) / 2
K["halo"] = (K.seq == "chr11") & ((K.mid - NPOS).abs() < 10e6)
K = K[~K.halo]
X4 = np.column_stack([bs(K.gc_gene.values), bs(K.log10_len_gene.values)[:, 1:]])
R4 = {}
for s in ngsp.columns:
    y = G.loc[K.index, s].values
    b, *_ = np.linalg.lstsq(X4, y, rcond=None)
    R4[s] = y - X4 @ b
R4 = pd.DataFrame(R4, index=K.index)
K["y4"] = R4[NPROBE].mean(axis=1) - R4[NNEG].mean(axis=1)

K["fI"] = (nit.loc[K.index, NNEG].sum(axis=1)
           / (nit.loc[K.index, NNEG].sum(axis=1) + nex.loc[K.index, NNEG].sum(axis=1))).values
K["cpm_neg"] = np.log10(ngsp.loc[K.index, NNEG].div(lib4[NNEG], axis=1).mean(axis=1) * 1e6 + 0.1)
Ak = A.reindex(K.index).fillna(0)
K["alu_ex_sense"], K["alu_ex_anti"] = Ak.n_sense.values, Ak.n_anti.values
K["alu_in_sense"], K["alu_in_anti"] = Ak.i_sense.values, Ak.i_anti.values
K["alu_in_perkb"] = Ak.i_sense.values / (K.len_intron.values / 1e3)
K["alu_ex_perkb"] = Ak.n_sense.values / (K.len_exon.values / 1e3)
K["log_nexon"], K["log_ntx"] = np.log1p(K.n_exons), np.log1p(K.n_transcripts)

FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]
K = K.dropna(subset=FEATS + ["y4"])
print(f"  NGS4 training genes: {len(K)}")

n6 = strip(pd.read_csv("work/counts_ngs6_genespan.tsv", sep="\t", index_col=0))
NEG6 = [c for c in n6.columns if c.split("_REP")[0] in ("NEG", "N3O", "N3E", "N3T", "NM", "N80")]
POS6 = [c for c in n6.columns if c not in NEG6]
lib6 = n6.sum()
G6 = np.log2(n6.div(lib6, axis=1) * 1e6 + 0.5)
k6 = ((n6[NEG6].sum(axis=1) >= 60) & (n6[POS6].sum(axis=1) >= 50)
      & feat.reindex(n6.index).gc_gene.notna().fillna(False))
K6idx = n6.index[k6].intersection(K.index)
f6 = feat.reindex(K6idx)
X6b = np.column_stack([bs(f6.gc_gene.values), bs(f6.log10_len_gene.values)[:, 1:]])
R6 = {}
for s in n6.columns:
    y = G6.loc[K6idx, s].values
    b, *_ = np.linalg.lstsq(X6b, y, rcond=None)
    R6[s] = y - X6b @ b
R6 = pd.DataFrame(R6, index=K6idx)
y6 = R6[POS6].mean(axis=1) - R6[NEG6].mean(axis=1)
print(f"  genes shared with NGS6: {len(K6idx)}")
print(f"  rho(NGS4 response, NGS6 response) over shared genes: {stats.spearmanr(K.y4.reindex(K6idx), y6)[0]:+.3f}")

def spline_main(df):
    return np.column_stack([bs(df[c].values)[:, 1:] for c in df.columns])

def spline_inter(df):
    sp = {c: bs(df[c].values)[:, 1:] for c in df.columns}
    cols = [sp[c] for c in df.columns]
    f = sp["fI"]
    for c in df.columns:
        if c != "fI":
            cols.append((f[:, :, None] * sp[c][:, None, :]).reshape(len(df), -1))
    return np.column_stack(cols)

def mlp():
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=(64, 32), alpha=1e-2, max_iter=1500,
                                      early_stopping=True, n_iter_no_change=20, validation_fraction=0.15,
                                      learning_rate_init=3e-3, random_state=0))

def r2(y, p):
    y, p = np.asarray(y, float), np.asarray(p, float)
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)

def loco(df, y, seqs, design, model):
    pred = np.full(len(y), np.nan)
    Z = design(df) if design else None
    for c in sorted(seqs.unique()):
        te = (seqs == c).values; tr = ~te
        if model == "mlp":
            pred[te] = mlp().fit(df.values[tr], y[tr]).predict(df.values[te])
        else:
            pred[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z[tr], y[tr]).predict(Z[te])
    return r2(y, pred)

XK = K[FEATS]
X6 = K.loc[K6idx, FEATS]
print("\n  model                      NGS4 held-out chrom   NGS6 (trained on all NGS4)   rho with NGS6")
for name, design, kind in [("linear main effects", lambda d: d.values, "ridge"),
                           ("splines, main effects", spline_main, "ridge"),
                           ("splines + fI tensors", spline_inter, "ridge"),
                           ("MLP", None, "mlp")]:
    insample = loco(XK, K.y4.values, K.seq, design, kind)
    if kind == "mlp":
        m = mlp().fit(XK.values, K.y4.values); p6 = m.predict(X6.values)
    else:
        Z = design(XK); m = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z, K.y4.values)
        p6 = m.predict(design(X6))
    print(f"  {name:26s} {100*insample:9.2f}%           {100*r2(y6.values, p6):9.2f}%        "
          f"{stats.spearmanr(p6, y6.values)[0]:+.3f}")

# and the other direction: fit on NGS6 itself, held out by chromosome
K6 = K.loc[K6idx].copy(); K6["y6"] = y6.values
print("\n  for comparison, models fitted to NGS6 itself and held out by chromosome:")
for name, design, kind in [("splines, main effects", spline_main, "ridge"),
                           ("splines + fI tensors", spline_inter, "ridge"),
                           ("MLP", None, "mlp")]:
    print(f"  {name:26s} {100*loco(K6[FEATS], K6.y6.values, K6.seq, design, kind):9.2f}%")

K.to_pickle("work/mlp_transfer_ngs4.pkl")
K6.to_pickle("work/mlp_transfer_ngs6.pkl")
print("\nwrote work/mlp_transfer_ngs4.pkl, work/mlp_transfer_ngs6.pkl")
