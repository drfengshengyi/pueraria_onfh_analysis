"""Focused synthetic checks for family sizes and the frozen scientific core."""
import unittest
import numpy as np
import pandas as pd
import run_external_baselines as flow


class FrozenComparisonChecks(unittest.TestCase):
    def test_sign_flip_known_complete_enumeration(self):
        mean, p, null = flow.core.exact_sign_flip(np.ones(8))
        self.assertEqual(mean, 1)
        self.assertEqual(p, 2/256)
        self.assertEqual(len(null), 256)
        self.assertEqual(flow.core.exact_sign_flip(np.zeros(8))[1], 1)

    def test_bh_known_values(self):
        np.testing.assert_allclose(flow.core.p_adjust([.04, .01, .03, .02]), [.04]*4)

    def test_42_family_does_not_double_count_centering(self):
        rows = []
        for definition in flow.core.DEFINITIONS:
            for contrast in flow.CONTRASTS:
                for rep in list(flow.core.PROGRAMS)+list(flow.BASELINES):
                    for adj in flow.ADJUSTMENTS:
                        rows.append(dict(definition=definition, contrast=contrast, representation=rep,
                                         adjustment=adj, p_conditional_weight_reference=.01))
        result = flow.correct_reference(rows)
        self.assertEqual(len(result), 168)
        np.testing.assert_allclose(result.q_BH_42, .01)
        np.testing.assert_allclose(result.q_BY_42, .01*sum(1/np.arange(1, 43)))
        with self.assertRaises(AssertionError):
            flow.correct_reference(rows[2:])

    def test_28_donor_family_separates_weight_definitions(self):
        rows = []
        for definition in flow.core.DEFINITIONS:
            for rep in list(flow.core.PROGRAMS)+list(flow.BASELINES):
                for adj in flow.ADJUSTMENTS:
                    rows.append(dict(definition=definition, representation=rep, adjustment=adj,
                                     p_exact_sign_flip=.01 if definition == "top100" else .02))
        result = flow.correct_donor(rows)
        self.assertEqual(len(result), 56)
        np.testing.assert_allclose(result.loc[result.definition.eq("top100"), "q_BH_28"], .01)
        np.testing.assert_allclose(result.loc[result.definition.eq("all_weights"), "q_BH_28"], .02)

    def test_joint_null_and_translation_invariance(self):
        strata = np.repeat([0, 1, 2], 4)
        effects = np.column_stack([np.repeat([1., 2., 4.], 4), np.repeat([3., -1., 2.], 4)])
        a = np.array([.1, 0, .15, 0, .2, .1, 0, 0, .25, 0, .2, 0])
        weights = np.vstack([a, a, a[::-1]])
        matching = np.column_stack([np.arange(12), np.ones(12)])
        null, _, checks = flow.core.permute_weight_statistics(weights, strata, effects, matching, 64, 7)
        np.testing.assert_allclose(null, np.broadcast_to(weights@effects, null.shape), atol=1e-14)
        np.testing.assert_array_equal(null[:, 0], null[:, 1])
        self.assertTrue(checks["all_nonzero_counts_preserved"])
        sample = np.array([-2., -1., 0., 0., 1., 2.])
        first = flow.core.empirical_reference(1., sample)
        second = flow.core.empirical_reference(.7, sample-.3)
        self.assertEqual(first["p_conditional_weight_reference"], second["p_conditional_weight_reference"])
        self.assertEqual(first["empirical_percentile"], second["empirical_percentile"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
