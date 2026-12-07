
import os, json, numpy as np, pandas as pd
from scipy import stats
def load(path):
    recs = [json.loads(l) for l in open(path)]
    return recs
def auc(score, pos):
    pos = np.asarray(pos, bool); s = np.asarray(score, float)
    n1, n0 = pos.sum(), (~pos).sum()
    if n1 == 0 or n0 == 0: return np.nan
    r = stats.rankdata(s)
    return (r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
def pooled(recs):
    pl = np.concatenate([r['plddt'] for r in recs]); un = 1 - np.concatenate([r['obs'] for r in recs])
    pid = np.concatenate([[i] * len(r['plddt']) for i, r in enumerate(recs)])
    return pl, un, pid
def disorder_stats(recs, B=2000, seed=20261201):
    pl, un, pid = pooled(recs)
    a = auc(100 - pl, un)
    pred = pl < 50
    tp = (pred & (un == 1)).sum(); fp = (pred & (un == 0)).sum(); fn = (~pred & (un == 1)).sum(); tn = (~pred & (un == 0)).sum()
    rng = np.random.default_rng(seed); idx = [np.where(pid == i)[0] for i in range(len(recs))]
    bs = []
    for _ in range(B):
        pick = rng.integers(0, len(recs), len(recs)); ii = np.concatenate([idx[k] for k in pick])
        bs.append(auc(100 - pl[ii], un[ii]))
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    fp_ = np.array([np.mean(np.array(r['plddt']) < 50) for r in recs]); fu_ = np.array([1 - np.mean(r['obs']) for r in recs])
    rho = stats.spearmanr(fp_, fu_)[0] if len(recs) > 3 else np.nan
    return {'n_prot': len(recs), 'n_res': len(pl), 'pct_unobs': 100 * un.mean(), 'pct_pred_dis': 100 * pred.mean(),
            'auc': a, 'auc_lo': lo, 'auc_hi': hi,
            'sens': tp / max(tp + fn, 1), 'spec': tn / max(tn + fp, 1), 'ppv': tp / max(tp + fp, 1),
            'n_unobs': int(un.sum()), 'tp': int(tp), 'fp': int(fp), 'fn': int(fn), 'tn': int(tn), 'rho_prot': rho}
def rg_stats(recs):
    rows = [(r['acc'], r['rg']['pdb'], r['rg']['method'], r['rg']['n'], r['rg']['rg_exp'], r['rg']['rg_af']) for r in recs if 'rg' in r]
    d = pd.DataFrame(rows, columns=['acc', 'pdb', 'metodo', 'n', 'rg_exp', 'rg_af'])
    d['ratio'] = d.rg_af / d.rg_exp
    return d
