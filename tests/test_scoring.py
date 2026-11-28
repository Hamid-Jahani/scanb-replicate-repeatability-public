import numpy as np
import pandas as pd


def test_explanation_match_is_nearest_within_class_and_nonreplicated():
    from scanb.scoring import matched_explanations

    profiles = pd.Index(['F1', 'F2', 'F3', 'F4', 'F1repl'], name='sample')
    scores = np.array([.05, -.01, .7, .6, .1])
    pairs = pd.DataFrame({'primary': ['F1'], 'later': ['F1repl']})
    matches = matched_explanations(profiles, scores, 0, pairs, pd.Index(['F2', 'F3', 'F4']))
    assert matches.loc[0, 'match'] == 'F4'
    assert matches.loc[0, 'distance'] == .5


def test_accuracy_audit_excludes_missing_labels_and_uses_frozen_decisions():
    from scanb.scoring import accuracy_metrics

    scores = np.array([-.8, -.7, .2, .9, 4.])
    labels = pd.array([0, 1, 0, 1, None], dtype='Int8')
    result = accuracy_metrics(labels, scores, .3, is_vote=False)
    assert result['n'] == 4
    assert result['auc'] == .75
    assert result['sensitivity'] == .5
    assert result['specificity'] == 1.
    assert result['balanced_accuracy'] == .75
    assert result['kappa'] == .5
