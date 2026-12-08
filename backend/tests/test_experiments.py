import tempfile
import unittest
from pathlib import Path

from backend.app.experiments import (
    _write_exports,
    run_controlled_experiment,
)


class ControlledExperimentTests(unittest.TestCase):
    def test_density_conditions_share_truth_and_nested_observations(self):
        parameters = {
            "experiment_type": "density",
            "seed": 801,
            "replicate_count": 2,
            "target_count": 4,
            "site_count": 20,
            "panel_size": 9,
            "observation_densities": (0.25, 0.6),
            "evaluation_fraction": 0.2,
        }
        first = run_controlled_experiment(**parameters)
        second = run_controlled_experiment(**parameters)
        self.assertEqual(
            [
                (run["settings"], run["metrics"])
                for run in first["runs"]
            ],
            [
                (run["settings"], run["metrics"])
                for run in second["runs"]
            ],
        )
        self.assertEqual(len(first["runs"]), 4)
        self.assertEqual(len(first["condition_summaries"]), 2)
        self.assertEqual(
            first["condition_summaries"][0][
                "mean_paired_accuracy_difference_vs_first_condition"
            ],
            0.0,
        )
        self.assertEqual(len(first["prediction_rows"]), 2 * 2 * 4 * 20)
        for replicate in range(2):
            sparse, dense = [
                run
                for run in first["runs"]
                if run["replicate_id"] == replicate
            ]
            self.assertEqual(
                sparse["settings"]["fixed_evaluation_loci"],
                dense["settings"]["fixed_evaluation_loci"],
            )
            self.assertTrue(
                set(sparse["settings"]["observed_loci"]).issubset(
                    dense["settings"]["observed_loci"]
                )
            )
            self.assertEqual(
                sparse["settings"]["reference_population_counts"],
                dense["settings"]["reference_population_counts"],
            )
            self.assertEqual(
                sparse["metrics"]["aggregate"]["evaluated_count"],
                4 * len(sparse["settings"]["fixed_evaluation_loci"]),
            )
            self.assertEqual(
                sparse["metrics"]["aggregate"]["evaluated_count"],
                dense["metrics"]["aggregate"]["evaluated_count"],
            )

    def test_marker_and_reference_conditions_preserve_controlled_dimensions(self):
        marker_result = run_controlled_experiment(
            experiment_type="markers",
            seed=802,
            replicate_count=1,
            target_count=4,
            site_count=20,
            panel_size=9,
            marker_density=0.5,
            evaluation_fraction=0.2,
        )
        marker_runs = marker_result["runs"]
        self.assertEqual(len(marker_runs), 4)
        self.assertEqual(
            len({len(run["settings"]["observed_loci"]) for run in marker_runs}),
            1,
        )
        self.assertEqual(
            len(
                {
                    tuple(run["settings"]["fixed_evaluation_loci"])
                    for run in marker_runs
                }
            ),
            1,
        )

        reference_result = run_controlled_experiment(
            experiment_type="reference",
            seed=803,
            replicate_count=1,
            target_count=4,
            site_count=20,
            panel_size=9,
            observation_densities=(0.5,),
            reference_representations=(0.0, 0.5, 1.0),
        )
        self.assertEqual(len(reference_result["runs"]), 3)
        self.assertTrue(
            all(
                sum(run["settings"]["reference_population_counts"].values()) == 9
                for run in reference_result["runs"]
            )
        )

    def test_exports_write_versioned_json_and_csv_tables(self):
        result = run_controlled_experiment(
            experiment_type="density",
            seed=804,
            replicate_count=1,
            target_count=2,
            site_count=12,
            panel_size=6,
            observation_densities=(0.5,),
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            prefix = Path(temporary_directory) / "pilot"
            _write_exports(result, prefix)
            self.assertTrue(prefix.with_suffix(".json").is_file())
            self.assertTrue(
                Path(f"{prefix}_conditions.csv").is_file()
            )
            self.assertTrue(
                Path(f"{prefix}_replicates.csv").is_file()
            )
            self.assertTrue(
                Path(f"{prefix}_predictions.csv").is_file()
            )


if __name__ == "__main__":
    unittest.main()
