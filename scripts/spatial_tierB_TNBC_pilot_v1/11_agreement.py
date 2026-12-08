"""S2 step 2 (gate A): agreement between transferred labels and the authors' coarse classes.

Usage: python 11_agreement.py OUT_DIR
Reads OUT_DIR/annot/cells_pred_PRIVATE.pkl; writes OUT_DIR/agreement/.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def coarse(lab):
    """Predicted final label -> set of author classes counted as agreement (frozen mapping)."""
    if lab in ('Malignant', 'Epithelial_nonmalignant'):
        return {'Tumor'}
    if lab.startswith(('CD4T', 'CD8T', 'ILC', 'T_NK')):
        return {'T'}
    if lab.startswith(('B_', 'Plasma')) or lab == 'B_other':
        return {'B'}
    if lab.startswith(('Mye_', 'Myeloid')):
        return {'Mye'}
    if lab.startswith(('EC_', 'Endothelial')):
        return {'Endo'}
    if lab in ('Str_Pericyte', 'Str_SMC'):
        return {'Peri'}
    if lab.startswith(('Str_CAF', 'Str_Fib')):
        return {'Fibro'}
    if lab.startswith('Stromal'):
        return {'Fibro', 'Peri'}
    return set()


def main():
    out = Path(sys.argv[1])
    ag = out / 'agreement'
    ag.mkdir(exist_ok=True)
    d = pd.read_pickle(out / 'annot/cells_pred_PRIVATE.pkl')
    labs = sorted(set(d.pred) - {'low_depth'})
    cmap = {l: coarse(l) for l in labs}
    pd.DataFrame({'pred': labs, 'author_classes': ['|'.join(sorted(cmap[l])) for l in labs]}).to_csv(
        ag / 'mapping_used.tsv', sep='\t', index=False)
    ev = d[(d.pred != 'low_depth') & ~d.author.isin(['unannotated', 'NA'])].copy()
    ev['hit'] = [a in cmap[p] for a, p in zip(ev.author, ev.pred)]
    conf = pd.crosstab(ev.author, ev.pred)
    conf.to_csv(ag / 'confusion_author_by_pred.tsv', sep='\t')
    rec = ev.groupby('author').hit.agg(['mean', 'size']).rename(columns={'mean': 'recall', 'size': 'n'})
    rec['frac_NK_or_plasma'] = [
        float(ev.pred[ev.author == a].str.startswith(('ILC', 'Plasma')).mean()) for a in rec.index]
    rec.to_csv(ag / 'recall_by_author_class.tsv', sep='\t')
    pp = ev.groupby('patient').agg(acc=('hit', 'mean'), n=('hit', 'size'))
    pp['depth_p50'] = d.groupby('patient').depth5001.median()
    pp.to_csv(ag / 'per_patient_PRIVATE.tsv', sep='\t')
    un = d[(d.pred != 'low_depth') & (d.author == 'unannotated')].pred.value_counts(normalize=True)
    un.to_csv(ag / 'unannotated_pred_distribution.tsv', sep='\t', header=['fraction'])
    npat = d[d.pred != 'low_depth'].groupby(['pred', 'patient']).size().unstack(fill_value=0)
    lab_sum = pd.DataFrame({'cells': npat.sum(1), 'patients_ge50': (npat >= 50).sum(1),
                            'patients_ge200': (npat >= 200).sum(1), 'median_per_patient': npat.median(1)})
    lab_sum['median_prob'] = d[d.pred != 'low_depth'].groupby('pred').prob.median()
    lab_sum.to_csv(ag / 'label_summary.tsv', sep='\t')
    res = dict(evaluated_cells=int(len(ev)), mean_class_recall=float(rec.recall.mean()),
               min_class_recall=float(rec.recall.min()), min_class=str(rec.recall.idxmin()),
               patient_acc_median=float(pp.acc.median()), patients_ge065=int((pp.acc >= 0.65).sum()),
               patients=int(len(pp)), overall_acc=float(ev.hit.mean()),
               spearman_acc_depth=float(pp[['acc', 'depth_p50']].corr(method='spearman').iloc[0, 1]),
               frac_cells_predicted=float((d.pred != 'low_depth').mean()),
               frac_prob_ge05=float((d.prob >= 0.5).sum() / (d.pred != 'low_depth').sum()))
    res['pass_a'] = res['mean_class_recall'] >= 0.80
    res['pass_b'] = res['min_class_recall'] >= 0.60
    res['pass_c'] = res['patient_acc_median'] >= 0.80 and res['patients_ge065'] >= 40
    res['gate_A_pass'] = bool(res['pass_a'] and res['pass_b'] and res['pass_c'])
    (ag / 'gate_A.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    print(rec.to_string())
    print('AGREEMENT_DONE')


if __name__ == '__main__':
    main()
