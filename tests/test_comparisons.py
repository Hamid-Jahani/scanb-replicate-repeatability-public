import numpy as np
import pytest


def test_refit_pair_overlap_uses_all_unordered_refit_pairs():
    from scanb.controls import across_refit_overlap

    indices = np.array([[[0, 1], [1, 2], [2, 3]]])
    assert across_refit_overlap(indices).item() == pytest.approx(1 / 3)


def test_discordance_gray_zone_comparison_uses_labeled_tumors_only():
    import pandas as pd

    from scanb.controls import discordance_points

    labels = pd.array([0, 0, 1, 1, None], dtype='Int8')
    score = np.array([-.1, .2, .9, -.1, 0])
    probability = np.array([0., .13, 0., .07, 1.])
    result = discordance_points(labels, score, 0, .3, probability, .05)
    assert result == {'n': 4, 'n_discordant': 2, 'n_concordant': 2,
                      'discordant_occupancy': 1., 'concordant_occupancy': .5,
                      'occupancy_ratio': 2., 'discordant_flip_above': 1.}


def test_identical_model_contrast_has_zero_width_interval():
    from scanb.compare import paired_model_contrast
    from scanb.reliability import PairedScores

    data = PairedScores(np.array([-1., .2, 1.]), np.array([-.8, -.2, 1.1]),
                        np.array([-.9, .2, 1.2]), np.array([-.9, 1.2]), np.arange(3), 0.)
    cfg = {'estimands': {'score_bootstrap': 50, 'err_bootstrap': 20, 'confidence': .95}}
    results = paired_model_contrast(data, data, cfg, 100)
    for _, lo, hi in results.values():
        assert lo == 0
        assert hi == 0
