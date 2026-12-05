"""An honest MLP number, with its hyperparameters chosen inside the training folds.

The first sweep picked alpha by looking at the same leave-one-chromosome-out score it
was being judged on, which is selection on the test set. At alpha = 1.0 the MLP
reached 6.02% on the exonic response against the additive spline model's 5.54%, but
that 6.02% is the best of six values scored on the held-out data, so it is not an
out-of-sample number and cannot be compared with the ridge baseline, whose own
penalty is tuned strictly inside each training fold.

Here alpha and the architecture are chosen by an inner 3-fold split of the training
chromosomes only, and the held-out chromosome is never touched until scoring. That
makes the two models comparable.
"""
import numpy as np, pandas as pd
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import RidgeCV

RNG = np.random.default_rng(11)
FEATS = ["fI", "gc_exon", "gc_intron", "gc_gene", "gc_prom", "gc_win100k",
         "log10_len_intron", "log10_len_exon", "log10_len_gene", "log_nexon", "log_ntx",
         "alu_ex_sense", "alu_ex_anti", "alu_in_sense", "alu_in_anti",
         "alu_in_perkb", "alu_ex_perkb", "cpm_neg"]
M = pd.read_pickle("work/mlp_model_table.pkl")
X, CH = M[FEATS].values, M.seq.values
CHROMS = sorted(set(CH))
GRID = [(h, a) for h in [(8,), (32, 16), (64, 32)] for a in [1e-2, 1e-1, 1.0, 10.0]]


def bs(x, df=5):
    x = np.asarray(x, float); q = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1])
    return np.column_stack([np.ones_like(x), x, x ** 2, x ** 3] + [np.clip(x - k, 0, None) ** 3 for k in q])


SPL = np.column_stack([bs(M[c].values)[:, 1:] for c in FEATS])
f = {c: bs(M[c].values)[:, 1:] for c in FEATS}
TEN = np.column_stack([f[c] for c in FEATS] +
                      [(f["fI"][:, :, None] * f[c][:, None, :]).reshape(len(M), -1)
                       for c in FEATS if c != "fI"])


def mk(h, a):
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=h, alpha=a, max_iter=1500,
                                      early_stopping=True, n_iter_no_change=20,
                                      validation_fraction=0.15, learning_rate_init=3e-3,
                                      random_state=0))


def r2(y, p):
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


OUT = {}
print("  response  additive splines   splines + fI tensors   MLP (nested)   chosen settings")
for resp in ["yE", "yI", "dIE"]:
    y = M[resp].values
    pm = np.full(len(y), np.nan)
    ps = np.full(len(y), np.nan)
    pt = np.full(len(y), np.nan)
    picks = []
    for c in CHROMS:
        te = CH == c
        tr = np.where(~te)[0]
        inner = [list(RNG.permutation(sorted(set(CH[tr]))))[i::3] for i in range(3)]
        order = list(RNG.permutation(sorted(set(CH[tr]))))
        inner = [order[i::3] for i in range(3)]
        best, bestv = None, -np.inf
        for h, a in GRID:
            pin = np.full(len(tr), np.nan)
            for fold in inner:
                ite = np.isin(CH[tr], fold)
                if ite.sum() == 0 or (~ite).sum() < 100:
                    continue
                pin[ite] = mk(h, a).fit(X[tr][~ite], y[tr][~ite]).predict(X[tr][ite])
            ok = ~np.isnan(pin)
            v = r2(y[tr][ok], pin[ok])
            if v > bestv:
                best, bestv = (h, a), v
        picks.append(best)
        pm[te] = mk(*best).fit(X[tr], y[tr]).predict(X[te])
        ps[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(SPL[tr], y[tr]).predict(SPL[te])
        pt[te] = RidgeCV(alphas=np.logspace(-3, 4, 25)).fit(TEN[tr], y[tr]).predict(TEN[te])
    from collections import Counter
    mode = Counter(picks).most_common(2)
    OUT[resp] = dict(splines=r2(y, ps), tensors=r2(y, pt), mlp=r2(y, pm),
                     picks=[(str(h), a) for h, a in picks])
    print(f"  {resp:8s} {100*r2(y, ps):16.2f}% {100*r2(y, pt):22.2f}% {100*r2(y, pm):14.2f}%   "
          + ", ".join(f"{h}/a={a} x{n}" for (h, a), n in mode))
pd.to_pickle(OUT, "work/mlp_nested.pkl")
print("\nwrote work/mlp_nested.pkl")
