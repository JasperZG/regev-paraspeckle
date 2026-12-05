"""Fig 9: read composition, the 78% number, and what an MLP finds in it.

(a) the per-gene intron-minus-exon difference for the NEAT1 anchor and the three
    MALAT1 pulldowns: one offset per library pair, nothing per gene.
(b) out-of-sample variance explained by each model class, chromosomes held out:
    letting the model interact freely makes it worse.
(c) the one interaction that survived stratification, and why it is not one: the
    gradient tracks how well the response is measured, and vanishes in the third of
    genes where it is measured well.
(d) nothing learned in NGS4 transfers to NGS6.
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import RidgeCV

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False,
                     "axes.spines.right": False})
RNG = np.random.default_rng(11)
FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]
M = pd.read_pickle("work/mlp_model_table.pkl")
K4 = pd.read_pickle("work/mlp_transfer_ngs4.pkl")
K6 = pd.read_pickle("work/mlp_transfer_ngs6.pkl")


def bs(x, df=5):
    x = np.asarray(x, float); q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])


def strip(d):
    d = d.copy(); d.index = d.index.astype(str).str.split(".").str[0]
    return d[~d.index.duplicated()]


def sizefactors(C):
    lg = np.log(C.replace(0, np.nan))
    return np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))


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


def lin_inter(df):
    v = df.values; return np.column_stack([v, v[:, 1:] * v[:, [0]]])


def r2(y, p):
    return 1 - np.sum((y - p) ** 2) / np.sum((y - np.mean(y)) ** 2)


def loco(df, y, seqs, design, kind):
    pred = np.full(len(y), np.nan)
    Z = design(df) if design else None
    for c in sorted(seqs.unique()):
        te = (seqs == c).values; tr = ~te
        if te.sum() == 0 or tr.sum() < 50:
            continue
        if kind == "mlp":
            pred[te] = mlp().fit(df.values[tr], y[tr]).predict(df.values[te])
        else:
            pred[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z[tr], y[tr]).predict(Z[te])
    ok = ~np.isnan(pred)
    return r2(y[ok], pred[ok])


fig = plt.figure(figsize=(7.4, 5.8))
G = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.30, left=0.085, right=0.985, top=0.93, bottom=0.085)

# ----------------------------------------------------------------- (a) the offsets
ax = fig.add_subplot(G[0, 0])
feat = strip(pd.read_csv("work/gene_features_gencode_v39.tsv", sep="\t", index_col=0))
nex = strip(pd.read_csv("work/counts_exon.tsv", sep="\t", index_col=0))
nit = strip(pd.read_csv("work/counts_intron.tsv", sep="\t", index_col=0))
ngsp = strip(pd.read_csv("work/counts_genespan.tsv", sep="\t", index_col=0))
mex = strip(pd.read_csv("work/counts_malat1_exon.tsv", sep="\t", index_col=0))
mit = strip(pd.read_csv("work/counts_malat1_intron.tsv", sep="\t", index_col=0))
mgs = strip(pd.read_csv("work/counts_malat1_gene_span.tsv", sep="\t", index_col=0))
SWAP = {"MALAT1_neg_Rep2": "MALAT1_40probes_Rep1", "MALAT1_40probes_Rep1": "MALAT1_neg_Rep2"}
for D in (mex, mit, mgs):
    D.rename(columns=SWAP, inplace=True)
NNEG = ["neg_Rep1", "neg_Rep2"]
NPROBE = [c for c in ngsp.columns if c not in NNEG]


def dvec(ex, it, g, pos, neg, anchor):
    sf = sizefactors(g[pos + neg])
    k = ((ex[neg].sum(axis=1) >= 20) & (it[neg].sum(axis=1) >= 20)
         & (ex[pos].sum(axis=1) >= 20) & (it[pos].sum(axis=1) >= 20))
    f = feat.reindex(ex.index)
    k &= f.on_primary_chrom.fillna(False) & (f.seq != "chrM") & (f.gene_name != anchor) & (f.len_intron > 200)
    i = k.index[k]
    E = np.log2(ex.loc[i, pos + neg].div(sf, axis=1) + 0.5)
    I = np.log2(it.loc[i, pos + neg].div(sf, axis=1) + 0.5)
    return (I[pos].mean(axis=1) - I[neg].mean(axis=1)) - (E[pos].mean(axis=1) - E[neg].mean(axis=1))


CONTR = [("NEAT1, HeLa, NGS4", dvec(nex, nit, ngsp, NPROBE, NNEG, "NEAT1"), "#1b3f73"),
         ("MALAT1, HFF, NGS2", dvec(mex, mit, mgs, ["MALAT1_POS_Rep1", "MALAT1_POS_Rep2"],
                                    ["MALAT1_NEG_Rep1", "MALAT1_NEG_Rep2"], "MALAT1"), "#c7461e"),
         ("MALAT1, HFF, NGS3 probes", dvec(mex, mit, mgs, ["MALAT1_40probes_Rep1", "MALAT1_40probes_Rep2"],
                                           ["MALAT1_neg_Rep1", "MALAT1_neg_Rep2"], "MALAT1"), "#e8a33d"),
         ("MALAT1, HFF, NGS3 block", dvec(mex, mit, mgs, ["MALAT1_40block_Rep1", "MALAT1_40block_Rep2"],
                                          ["MALAT1_neg_Rep1", "MALAT1_neg_Rep2"], "MALAT1"), "#6b9b5c")]
bins = np.linspace(-1.5, 2.0, 95)
for lab, d, col in CONTR:
    ax.hist(d, bins=bins, histtype="step", density=True, lw=1.1, color=col,
            label=f"{lab}   {100*(d>0).mean():.1f}% I>E,  offset {d.median():+.2f}")
    ax.axvline(d.median(), color=col, lw=0.7, ls=":")
ax.axvline(0, color="0.3", lw=0.6)
ax.set_xlabel("per-gene intron log2FC  minus  exon log2FC")
ax.set_ylabel("density")
ax.set_ylim(0, 2.25)
ax.legend(fontsize=5.4, frameon=False, loc="upper left", handlelength=1.1, labelspacing=0.4,
          borderaxespad=0.2)
ax.text(0.015, 0.60, "every contrast: 50.0% of genes above its own offset",
        transform=ax.transAxes, fontsize=5.6, color="0.25")
ax.set_title("(a) one offset per library pair, nothing per gene", fontsize=8, loc="left")

# ------------------------------------------------------------ (b) model comparison
ax = fig.add_subplot(G[0, 1])
MODELS = [("linear\nmain", lambda d: d.values, "ridge"),
          ("linear\n+fI prod.", lin_inter, "ridge"),
          ("splines\nmain", spl_main, "ridge"),
          ("splines\n+fI tensors", spl_inter, "ridge"),
          ("MLP", None, "mlp")]
X = M[FEATS]
res = {}
for resp in ["yE", "yI", "dIE"]:
    res[resp] = [100 * loco(X, M[resp].values, M.seq, d, k) for _, d, k in MODELS]
    print("(b)", resp, np.round(res[resp], 2).tolist(), flush=True)
w, xs = 0.26, np.arange(len(MODELS))
for i, (resp, lab, col) in enumerate([("yE", "exonic reads", "#6b9b5c"), ("yI", "intronic reads", "#1b3f73"),
                                      ("dIE", "intron minus exon", "#c7461e")]):
    ax.bar(xs + (i - 1) * w, res[resp], w, color=col, label=lab, lw=0)
ax.axhline(0, color="0.3", lw=0.6)
ax.set_xticks(xs); ax.set_xticklabels([m[0] for m in MODELS], fontsize=5.6)
ax.set_ylabel("out-of-sample variance explained (%)")
ax.legend(fontsize=6, frameon=False, loc="upper right")
ax.set_ylim(0, 13.5)
ax.text(0.02, 0.97, "interaction gain, intron minus exon:\n$-$1.9%, rank 43 of 66 relabellings",
        transform=ax.transAxes, fontsize=5.6, color="0.25", va="top")
ax.set_title("(b) flexibility does not help", fontsize=8, loc="left")

# ------------------------------------------- (c) the interaction is attenuation
ax = fig.add_subplot(G[1, 0])
LABS = ["exon-rich", "middle", "intron-rich"]
COVA = ["log10_len_intron", "gc_intron", "cpm_neg"]


def pres(df, col, covs):
    r = stats.rankdata(np.asarray(df[col], float))
    Xc = np.column_stack([np.ones(len(df))] + [stats.rankdata(df[c].values) for c in covs])
    return r - Xc @ np.linalg.lstsq(Xc, r, rcond=None)[0]


M = M.copy()
# M is indexed by versioned Ensembl ids, nit above was stripped of versions
itv = pd.read_csv("work/counts_intron.tsv", sep="\t", index_col=0)
M["in_reads"] = itv.reindex(M.index).sum(axis=1).values
assert M.in_reads.notna().all() and (M.in_reads > 0).all(), "intronic depth did not join"
M["dbin"] = pd.qcut(M.in_reads, 3, labels=[1, 2, 3])
cols = ["#d4a6a0", "#c7461e", "#6e1f0a"]
for d, col in zip([1, 2, 3], cols):
    s = M[M.dbin == d].copy()
    s["b2"] = pd.qcut(s.fI, 3, labels=LABS)
    v = [np.corrcoef(pres(s[s.b2 == L], "alu_in_sense", COVA), pres(s[s.b2 == L], "yI", COVA))[0, 1] for L in LABS]
    med = int(s.in_reads.median())
    ax.plot([0, 1, 2], v, "o-", color=col, lw=1.3, ms=4,
            label=f"intronic reads ~{med:,}  (rise {v[2]-v[0]:+.3f})")
    print("(c) depth tercile", d, np.round(v, 3).tolist(), flush=True)
ax.axhline(0, color="0.3", lw=0.6)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(LABS, fontsize=7)
ax.set_xlabel("tercile of intronic read fraction")
ax.set_ylabel("partial rho, intronic Alu vs\nintronic enrichment")
ax.legend(fontsize=5.6, frameon=False, loc="lower right", title="genes grouped by how well\nthe response is measured",
          title_fontsize=5.6)
ax.set_ylim(0.05, 0.42)
ax.set_title("(c) the one apparent interaction is measurement noise", fontsize=8, loc="left")

# ------------------------------------------------------------------- (d) transfer
ax = fig.add_subplot(G[1, 1])
X4, X6 = K4[FEATS], K6[FEATS]
names, within, onto6, fit6 = [], [], [], []
for nm, d, k in [("splines\nmain", spl_main, "ridge"), ("splines\n+fI tensors", spl_inter, "ridge"), ("MLP", None, "mlp")]:
    names.append(nm)
    within.append(100 * loco(X4, K4.y4.values, K4.seq, d, k))
    if k == "mlp":
        p6 = mlp().fit(X4.values, K4.y4.values).predict(X6.values)
    else:
        p6 = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(d(X4), K4.y4.values).predict(d(X6))
    onto6.append(100 * r2(K6.y6.values, p6))
    fit6.append(100 * loco(X6, K6.y6.values, K6.seq, d, k))
xs = np.arange(len(names))
ax.bar(xs - 0.26, within, 0.26, color="#1b3f73", lw=0, label="fitted in NGS4, scored in NGS4")
ax.bar(xs, np.clip(onto6, -25, None), 0.26, color="#c7461e", lw=0, label="fitted in NGS4, scored on NGS6")
ax.bar(xs + 0.26, fit6, 0.26, color="#6b9b5c", lw=0, label="fitted in NGS6, scored in NGS6")
for i, v in enumerate(onto6):
    if v < -25:
        ax.text(i, -23, f"{v:.0f}%", ha="center", fontsize=5.6, color="white")
ax.axhline(0, color="0.3", lw=0.6)
ax.set_xticks(xs); ax.set_xticklabels(names, fontsize=6)
ax.set_ylabel("variance explained (%)")
ax.set_ylim(-26, 17)
ax.legend(fontsize=5.6, frameon=False, loc="upper right")
ax.text(0.02, 0.06, "rho between the two batches'\ncolumns: %+.3f over %d genes"
        % (stats.spearmanr(K4.y4.reindex(K6.index), K6.y6)[0], len(K6)),
        transform=ax.transAxes, fontsize=5.6, color="0.25")
ax.set_title("(d) nothing transfers to the clean batch", fontsize=8, loc="left")
print("(d) within", np.round(within, 2).tolist(), "onto6", np.round(onto6, 2).tolist(),
      "fit6", np.round(fit6, 2).tolist(), flush=True)

fig.savefig("figures/fig9_readcomp.png", dpi=220)
print("wrote figures/fig9_readcomp.png", flush=True)
