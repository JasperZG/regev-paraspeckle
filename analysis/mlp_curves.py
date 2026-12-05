"""Training diagnostics for the MLP, and a check that it did not simply lose on tuning.

The claim resting on this model is a negative one: given every feature plus intronic
read fraction and full freedom to interact them, the MLP does worse out of sample
than an additive spline model, which is what you expect when there is no interaction
to find. That argument only holds if the MLP was fit competently. So:

(a) loss and validation curves per epoch, from sklearn's own internal 15% split
(b) capacity sweep, 8 to (256,128) hidden units, against the additive baseline
(c) regularisation sweep over alpha
(d) learning curve in training-set size, which says whether more genes would help

If the MLP were underfit, (b) would rise with capacity. If it were overfit, (c) would
rise with alpha. If it were data-starved, (d) would still be climbing at the end.
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import RidgeCV

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False})
RNG = np.random.default_rng(11)
FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]
M = pd.read_pickle("work/mlp_model_table.pkl")
X, CH = M[FEATS], M.seq
CHROMS = sorted(CH.unique())
RESP = [("yE", "exonic reads", "#6b9b5c"), ("yI", "intronic reads", "#1b3f73"),
        ("dIE", "intron minus exon", "#c7461e")]


def bs(x, df=5):
    x = np.asarray(x, float); q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])


def spl_main(df):
    return np.column_stack([bs(df[c].values)[:, 1:] for c in df.columns])


def mk(h=(64, 32), a=1e-2):
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=h, alpha=a, max_iter=1500,
                                      early_stopping=True, n_iter_no_change=20,
                                      validation_fraction=0.15, learning_rate_init=3e-3,
                                      random_state=0))


def loco(y, h=(64, 32), a=1e-2, frac=1.0, kind="mlp"):
    y = np.asarray(y, float); pred = np.full(len(y), np.nan)
    Z = spl_main(X) if kind == "ridge" else None
    for c in CHROMS:
        te = (CH == c).values; tr = np.where(~te)[0]
        if frac < 1.0:
            tr = RNG.choice(tr, max(int(len(tr) * frac), 100), replace=False)
        if kind == "mlp":
            pred[te] = mk(h, a).fit(X.values[tr], y[tr]).predict(X.values[te])
        else:
            pred[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(Z[tr], y[tr]).predict(Z[te])
    ok = ~np.isnan(pred)
    return 1 - np.sum((y[ok] - pred[ok]) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2)


fig = plt.figure(figsize=(7.4, 5.6))
G = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.42, left=0.085, right=0.955, top=0.93, bottom=0.09)

# ------------------------------------------------ (a) loss and validation curves
ax = fig.add_subplot(G[0, 0])
ax2 = ax.twinx(); ax2.spines["top"].set_visible(False)
for resp, lab, col in RESP:
    m = mk().fit(X.values, M[resp].values)
    net = m[-1]
    ax.plot(net.loss_curve_, color=col, lw=1.2, label=f"{lab}, train loss")
    ax2.plot(net.validation_scores_, color=col, lw=1.0, ls="--", alpha=0.75)
    print(f"(a) {resp}: {net.n_iter_} epochs, best validation R2 {net.best_validation_score_:+.4f}, "
          f"final train loss {net.loss_curve_[-1]:.5f}", flush=True)
ax.set_xlabel("epoch"); ax.set_ylabel("training loss (solid)")
ax2.set_ylabel("validation $R^2$ (dashed)", fontsize=7, labelpad=1)
ax2.tick_params(labelsize=6)
ax2.axhline(0, color="0.5", lw=0.6, ls=":")
ax.legend(fontsize=5.8, frameon=False, loc="upper right")
ax.set_title("(a) training loss and validation $R^2$ per epoch", fontsize=8, loc="left")

# ------------------------------------------------------------ (b) capacity sweep
ax = fig.add_subplot(G[0, 1])
BASE = {}
HID = [(8,), (32,), (32, 16), (64, 32), (128, 64), (256, 128)]
names = ["8", "32", "32-16", "64-32", "128-64", "256-128"]
for resp, lab, col in RESP:
    base = loco(M[resp].values, kind="ridge")
    v = [100 * loco(M[resp].values, h=h) for h in HID]
    ax.plot(range(len(HID)), v, "o-", color=col, lw=1.2, ms=3.5, label=lab)
    ax.axhline(100 * base, color=col, lw=0.9, ls=":", alpha=0.8)
    BASE[resp] = base
    print(f"(b) {resp}: additive splines {100*base:.2f}%, MLP {np.round(v,2).tolist()}", flush=True)
ax.set_xticks(range(len(HID))); ax.set_xticklabels(names, fontsize=6)
ax.set_xlabel("hidden layer sizes")
ax.set_ylabel("out-of-sample variance explained (%)")
ax.plot([], [], ls=":", color="0.4", lw=0.9, label="additive splines")
ax.legend(fontsize=5.8, frameon=False, loc="lower left")
ax.set_title("(b) by hidden layer size", fontsize=8, loc="left")

# ----------------------------------------------------- (c) regularisation sweep
ax = fig.add_subplot(G[1, 0])
ALPHA = [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0]
for resp, lab, col in RESP:
    v = [100 * loco(M[resp].values, a=a) for a in ALPHA]
    ax.plot(ALPHA, v, "o-", color=col, lw=1.2, ms=3.5, label=lab)
    ax.axhline(100 * BASE[resp], color=col, lw=0.9, ls=":", alpha=0.8)
    print(f"(c) {resp}: alpha sweep {np.round(v,2).tolist()}", flush=True)
ax.set_xscale("log"); ax.set_xlabel("L2 penalty (alpha)")
ax.set_ylabel("out-of-sample variance explained (%)")
ax.plot([], [], ls=":", color="0.4", lw=0.9, label="additive splines")
ax.legend(fontsize=5.8, frameon=False, loc="lower left")
ax.set_title("(c) by L2 penalty", fontsize=8, loc="left")

# ---------------------------------------------------------- (d) learning curve
ax = fig.add_subplot(G[1, 1])
FR = [0.1, 0.25, 0.5, 0.75, 1.0]
for resp, lab, col in RESP:
    v = [100 * loco(M[resp].values, frac=f) for f in FR]
    ax.plot([f * len(M) for f in FR], v, "o-", color=col, lw=1.2, ms=3.5, label=lab)
    print(f"(d) {resp}: learning curve {np.round(v,2).tolist()}", flush=True)
ax.set_xlabel("training genes per fold")
ax.set_ylabel("out-of-sample variance explained (%)")
ax.legend(fontsize=5.8, frameon=False, loc="lower right")
ax.set_title("(d) by training set size", fontsize=8, loc="left")

fig.savefig("figures/fig10_mlp_curves.png", dpi=220)
# numbers are in work/mlp_curves.log
print("wrote figures/fig10_mlp_curves.png", flush=True)
