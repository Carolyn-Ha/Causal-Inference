"""Part 3 / Extension 2: short-term versus post-intervention selection."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from milkman_common import load_inputs, prepare, cohort_ids, Cohort, fit


def run(a, out, splits, seed):
    p, y, names = prepare(a)
    ids = cohort_ids(p)
    allkeep = np.ones(len(p), bool)
    cs = [Cohort(p, y, i, False) for i in ids]
    cp = [Cohort(p, y, i, True) for i in ids]
    b = fit(cs, allkeep)
    bp, sp, mp = fit(cp, allkeep, se=True)
    df = pd.DataFrame({'intervention': names[1:], 'coef': b,
                       'post_coef': bp[53:], 'post_se': sp[53:]})
    df = df.sort_values('coef', ascending=False)
    df.to_csv(out/'full_sample_effects.csv', index=False)
    rank = float(spearmanr(df.coef, df.post_coef).statistic)
    print('Full-sample Spearman correlation:', rank, flush=True)
    # Stratify by cohort x arm; singleton cells randomly go to either side.
    # Fixed original Ngc weights preserve target weighting in expectation and avoid division by zero.
    # Main split results use original Ngc; optional within-split weighting can be run separately.
    rng=np.random.default_rng(seed); cells=list(p.groupby(['cohort','arm'],observed=True).indices.values()); results=[]
    for j in range(splits):
        train=np.zeros(len(p),bool)
        for ix in cells:
            k=len(ix)//2 + (int(rng.integers(2)) if len(ix)%2 else 0)
            train[rng.choice(ix,size=k,replace=False)]=True
        bs=fit(cs,train); bl=fit(cp,train)[53:]; test=fit(cp,~train)[53:]
        si=int(np.argmax(bs)); li=int(np.argmax(bl)); results.append(dict(split=j,short_arm=names[si+1],post_arm=names[li+1],short_train=bs[si],post_train=bl[li],short_train_post=bl[si],short_test_post=test[si],post_test_post=test[li],random_test_post=test.mean(),gap=test[li]-test[si],agree=si==li,train_n=int(train.sum()),test_n=int((~train).sum())))
        if (j+1)%10==0 or j==0: print('split',j+1,flush=True)
    r=pd.DataFrame(results); r.to_csv(out/'extension_splits.csv',index=False)
    if len(r):
        print(r.select_dtypes('number').mean().to_string(),flush=True); print('agreement',r.agree.mean(),flush=True); print(r.short_arm.value_counts(),r.post_arm.value_counts(),flush=True)
        pd.DataFrame({'short_selection':r.short_arm.value_counts(),'post_selection':r.post_arm.value_counts()}).fillna(0).to_csv(out/'selection_frequency.csv')
    (out/'extension_diagnostics.json').write_text(json.dumps({
        'table9': mp, 'seed': seed, 'splits': splits,
        'split_weights': 'fixed original Ngc', 'rank_correlation': rank}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', default='9av87-osfstorage-archive.zip')
    parser.add_argument('--local-data')
    parser.add_argument('--out', default='results_new')
    parser.add_argument('--splits', type=int, default=100)
    parser.add_argument('--seed', type=int, default=2026)
    args = parser.parse_args()
    if args.splits < 1:
        parser.error('--splits must be positive')
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    a, _ = load_inputs(args.archive, args.local_data)
    run(a, out, args.splits, args.seed)
