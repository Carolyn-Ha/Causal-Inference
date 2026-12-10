"""Part 1: Extended Data Table 6 replication (weeks 1–4 only)."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from milkman_common import load_inputs, prepare, cohort_ids, Cohort, fit


def run(a, ref, out):
    p, y, names = prepare(a)
    cs = [Cohort(p, y, i, False) for i in cohort_ids(p)]
    b, s, meta = fit(cs, np.ones(len(p), bool), se=True)
    df = pd.DataFrame({'intervention': names[1:], 'coef': b, 'se': s,
                       'p': 2*t.sf(np.abs(b/s), len(p)-1)})
    df = df.merge(ref[['factor','coef','sd','pval']].rename(columns={
        'factor':'intervention','coef':'author_coef','sd':'author_se','pval':'author_p'}),
        on='intervention', validate='one_to_one')
    df['n_participants'] = df.intervention.map(p.exp_condition.value_counts())
    df['coef_diff'] = df.coef.round(3)-df.author_coef
    df['se_diff'] = df.se.round(3)-df.author_se
    df = df.sort_values('coef', ascending=False)
    df.to_csv(out/'table6_replication.csv', index=False)
    (out/'replication_diagnostics.json').write_text(json.dumps({'table6': meta}, indent=2))
    print('Table 6', meta, flush=True)
    print('Matches at 3 decimals:', int((df.coef_diff.abs()<1e-8).sum()),
          int((df.se_diff.abs()<1e-8).sum()), flush=True)
    print('Significant positive effects:', int(((df.coef>0)&(df.p<.05)).sum()), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', default='9av87-osfstorage-archive.zip')
    parser.add_argument('--local-data')
    parser.add_argument('--out', default='results_new')
    args = parser.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    a, ref = load_inputs(args.archive, args.local_data)
    run(a, ref, out)
