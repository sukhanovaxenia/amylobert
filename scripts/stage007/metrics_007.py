"""Explicit single-class semantics and strictly scoped grouped reporting."""
import numpy as np
from sklearn.metrics import roc_auc_score, precision_recall_curve, auc, average_precision_score


def calculate(labels, scores, threshold=.5):
    if not set(labels).issubset({0, 1}):
        raise ValueError('Labels must be binary, not coerced from arbitrary values')
    y = np.asarray(labels, dtype=int); p = np.asarray(scores, dtype=float)
    if not len(y) or len(y) != len(p) or not set(y).issubset({0, 1}):
        raise ValueError('Invalid evaluation rows')
    if not np.isfinite(p).all() or np.any(p < 0) or np.any(p > 1):
        raise ValueError('Invalid positive-class score')
    pred = p >= threshold
    tp = int(np.sum((y == 1) & pred)); fn = int(np.sum((y == 1) & ~pred))
    tn = int(np.sum((y == 0) & ~pred)); fp = int(np.sum((y == 0) & pred))
    pos, neg = tp + fn, tn + fp
    recall = tp / pos if pos else None; specificity = tn / neg if neg else None
    both = bool(pos and neg)
    if both:
        precision, recall_curve, _ = precision_recall_curve(y, p)
        roc, pr, ap = float(roc_auc_score(y, p)), float(auc(recall_curve, precision)), float(average_precision_score(y, p))
    else:
        roc = pr = ap = None
    reason = None if both else 'single_class_test_set'
    return {'n': len(y), 'positive': pos, 'conditional_negative': neg, 'tp': tp, 'fn': fn, 'tn': tn, 'fp': fp,
            'positive_recall': recall, 'positive_recall_reason': None if pos else 'no_positive_test_cases',
            'conditional_negative_specificity': specificity,
            'conditional_negative_specificity_reason': None if neg else 'no_conditional_negative_test_cases',
            'roc_auc': roc, 'roc_auc_reason': reason, 'pr_auc': pr, 'pr_auc_reason': reason,
            'average_precision': ap, 'average_precision_reason': reason,
            'balanced_accuracy': (recall + specificity) / 2 if both else None,
            'balanced_accuracy_reason': reason, 'brier_score': float(np.mean((p - y) ** 2)),
            'score_min': float(p.min()), 'score_q25': float(np.quantile(p, .25)),
            'score_median': float(np.median(p)), 'score_q75': float(np.quantile(p, .75)), 'score_max': float(p.max())}


def pooled(rows, threshold=.5):
    keys = {(r['contour'], r['protocol'], r['model'], r['view']) for r in rows}
    if len(keys) != 1 or len({r['case_id'] for r in rows}) != len(rows):
        raise ValueError('Cannot pool across protocols/contours/models or count repeated cases as independent')
    return calculate([r['y_true'] for r in rows], [r['p_positive'] for r in rows], threshold)
