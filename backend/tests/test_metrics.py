import unittest

from backend.app.metrics import evaluate_predictions


class PredictionMetricTests(unittest.TestCase):
    def test_metrics_use_only_masked_entries_and_r2_is_across_samples(self):
        truth = [[1, 0], [0, 1], [1, 1], [0, 0]]
        observed = [
            [False, True],
            [False, False],
            [False, True],
            [False, False],
        ]
        dosages = [[0.9, 0.5], [0.2, 0.8], [0.7, 0.5], [0.1, 0.1]]
        calls = [[1, 0], [0, 1], [1, 0], [0, 0]]
        panel = [[0, 0], [1, 1]]

        result = evaluate_predictions(
            truth, observed, dosages, calls, panel, min_r2_samples=3
        )

        self.assertEqual(result["aggregate"]["evaluated_count"], 6)
        self.assertEqual(result["aggregate"]["correct_count"], 6)
        self.assertAlmostEqual(result["aggregate"]["accuracy"], 1.0)
        self.assertNotIn("brier_score", result["aggregate"])
        self.assertEqual(result["locus_metrics"][0]["n_evaluable_samples"], 4)
        self.assertAlmostEqual(
            result["locus_metrics"][0]["empirical_dosage_r2"],
            (0.1625**2) / (0.25 * 0.111875),
        )
        self.assertAlmostEqual(
            result["locus_metrics"][0]["estimated_quality_r2"],
            0.111875 / (0.475 * 0.525),
        )
        self.assertEqual(result["locus_metrics"][1]["n_evaluable_samples"], 2)
        self.assertIsNone(result["locus_metrics"][1]["empirical_dosage_r2"])
        self.assertEqual(result["sample_metrics"][0]["accuracy"], 1.0)

    def test_empty_evaluation_set_and_undefined_quality_are_explicit(self):
        result = evaluate_predictions(
            truth=[[0, 1], [1, 0]],
            observed_mask=[[True, True], [True, True]],
            dosages=[[0.2, 0.8], [0.3, 0.7]],
            hard_calls=[[0, 1], [0, 1]],
            reference_haplotypes=[[0, 0], [1, 1]],
        )
        self.assertIsNone(result["aggregate"]["accuracy"])
        self.assertNotIn("brier_score", result["aggregate"])
        self.assertIsNone(result["locus_metrics"][0]["estimated_quality_r2"])
        self.assertEqual(result["quality_estimation_error_summary"]["defined_locus_count"], 0)

    def test_confidently_incorrect_predictions_are_counted(self):
        result = evaluate_predictions(
            truth=[[1], [0], [1]],
            observed_mask=[[False], [False], [False]],
            dosages=[[0.01], [0.99], [0.99]],
            hard_calls=[[0], [1], [1]],
            reference_haplotypes=[[0], [1]],
            confidence_threshold=0.95,
        )
        self.assertEqual(
            result["aggregate"]["high_confidence_incorrect_count"], 2
        )
        self.assertEqual(
            result["aggregate"]["high_confidence_prediction_count"], 3
        )
        self.assertAlmostEqual(
            result["aggregate"]["high_confidence_error_rate"], 2 / 3
        )
        self.assertAlmostEqual(
            result["aggregate"]["high_confidence_incorrect_fraction"], 2 / 3
        )

    def test_quality_estimate_is_undefined_with_one_evaluable_sample(self):
        result = evaluate_predictions(
            truth=[[1]],
            observed_mask=[[False]],
            dosages=[[0.8]],
            hard_calls=[[1]],
            reference_haplotypes=[[0], [1]],
        )
        self.assertIsNone(result["locus_metrics"][0]["empirical_dosage_r2"])
        self.assertIsNone(result["locus_metrics"][0]["estimated_quality_r2"])


if __name__ == "__main__":
    unittest.main()
