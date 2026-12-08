"""Reproducible, paired pilot sweeps for the three core experiment questions."""

import argparse
import csv
import hashlib
import json
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from .hmm import call_alleles, run_forward_backward
from .metrics import evaluate_predictions
from .simulation import POPULATIONS, SyntheticExperiment, simulate_experiment


EXPERIMENT_TYPES = ("density", "markers", "reference")
DEFAULT_DENSITIES = (0.1, 0.25, 0.5, 0.75, 0.9)
DEFAULT_MARKER_STRATEGIES = (
    "random",
    "evenly_spaced",
    "higher_maf",
    "lower_maf",
)
DEFAULT_REFERENCE_REPRESENTATIONS = (0.0, 0.25, 0.5, 0.75, 1.0)


def _rounded_count(total: int, proportion: float) -> int:
    return int(np.floor(total * proportion + 0.5))


def _reference_panel(
    experiment: SyntheticExperiment,
    panel_size: int,
    target_population: str,
    target_representation: float,
) -> Tuple[np.ndarray, Tuple[str, ...], Mapping[str, int], Tuple[str, ...]]:
    target_count = _rounded_count(panel_size, target_representation)
    remainder = panel_size - target_count
    other_populations = [
        population
        for population in POPULATIONS
        if population != target_population
    ]
    counts = {
        target_population: target_count,
        other_populations[0]: remainder // 2 + remainder % 2,
        other_populations[1]: remainder // 2,
    }
    selected_indices = []
    for population in POPULATIONS:
        candidates = [
            index
            for index, label in enumerate(experiment.candidate_population_labels)
            if label == population
        ]
        if counts[population] > len(candidates):
            raise ValueError(
                f"reference quota for population {population} exceeds candidates"
            )
        selected_indices.extend(candidates[: counts[population]])
    panel = experiment.candidate_haplotypes[selected_indices]
    labels = tuple(
        experiment.candidate_population_labels[index]
        for index in selected_indices
    )
    ids = tuple(experiment.candidate_ids[index] for index in selected_indices)
    return panel, labels, counts, ids


def _select_observed_sites(
    eligible_sites: Sequence[int],
    count: int,
    strategy: str,
    priorities: np.ndarray,
    allele_frequencies: np.ndarray,
) -> Tuple[int, ...]:
    if count <= 0:
        return ()
    if count >= len(eligible_sites):
        return tuple(eligible_sites)
    if strategy == "random":
        ordered = sorted(eligible_sites, key=lambda site: priorities[site])
    elif strategy == "evenly_spaced":
        positions = np.rint(
            np.linspace(0, len(eligible_sites) - 1, count)
        ).astype(int)
        return tuple(eligible_sites[position] for position in positions)
    elif strategy == "higher_maf":
        ordered = sorted(
            eligible_sites,
            key=lambda site: (
                -min(allele_frequencies[site], 1 - allele_frequencies[site]),
                priorities[site],
            ),
        )
    elif strategy == "lower_maf":
        ordered = sorted(
            eligible_sites,
            key=lambda site: (
                min(allele_frequencies[site], 1 - allele_frequencies[site]),
                priorities[site],
            ),
        )
    else:
        raise ValueError(f"unsupported marker strategy: {strategy}")
    return tuple(ordered[:count])


def _conditions(
    experiment_type: str,
    observation_densities: Sequence[float],
    marker_strategies: Sequence[str],
    reference_representations: Sequence[float],
    marker_density: float,
) -> List[Dict[str, object]]:
    if experiment_type == "density":
        return [
            {"observation_density": float(density)}
            for density in observation_densities
        ]
    if experiment_type == "markers":
        return [
            {
                "observation_density": float(marker_density),
                "marker_strategy": strategy,
            }
            for strategy in marker_strategies
        ]
    if experiment_type == "reference":
        return [
            {
                "observation_density": float(density),
                "target_representation": float(representation),
            }
            for representation in reference_representations
            for density in observation_densities
        ]
    raise ValueError(f"experiment_type must be one of {EXPERIMENT_TYPES}")


def _validate_sweep(
    experiment_type: str,
    seed: int,
    replicate_count: int,
    target_count: int,
    site_count: int,
    panel_size: int,
    evaluation_fraction: float,
    observation_densities: Sequence[float],
    marker_density: float,
    reference_representations: Sequence[float],
) -> None:
    if experiment_type not in EXPERIMENT_TYPES:
        raise ValueError(f"experiment_type must be one of {EXPERIMENT_TYPES}")
    if not isinstance(seed, (int, np.integer)):
        raise ValueError("seed must be an integer")
    if replicate_count <= 0 or target_count <= 0:
        raise ValueError("replicate_count and target_count must be positive")
    if site_count < 2 or panel_size <= 0:
        raise ValueError("site_count must be at least 2 and panel_size positive")
    if not 0 < evaluation_fraction < 1:
        raise ValueError("evaluation_fraction must be between 0 and 1")
    if not 0 <= marker_density <= 1:
        raise ValueError("marker_density must be between 0 and 1")
    if not observation_densities:
        raise ValueError("observation_densities must not be empty")
    if any(not 0 <= density <= 1 for density in observation_densities):
        raise ValueError("observation densities must be between 0 and 1")
    if experiment_type == "reference" and not reference_representations:
        raise ValueError("reference_representations must not be empty")
    if any(
        not 0 <= representation <= 1
        for representation in reference_representations
    ):
        raise ValueError("reference representations must be between 0 and 1")


def _replicate_summaries(runs: Sequence[Mapping[str, object]]) -> List[dict]:
    grouped: Dict[str, List[Mapping[str, object]]] = {}
    for run in runs:
        grouped.setdefault(str(run["condition_id"]), []).append(run)
    baseline_id = next(iter(grouped))
    baseline_by_replicate = {
        int(run["replicate_id"]): run for run in grouped[baseline_id]
    }

    def summary(values: Sequence[float]) -> Tuple[Optional[float], Optional[float]]:
        if not values:
            return None, None
        return (
            float(np.mean(values)),
            float(np.std(values, ddof=1)) if len(values) > 1 else None,
        )

    summaries = []
    for condition_id, condition_runs in grouped.items():
        metrics = [run["metrics"]["aggregate"] for run in condition_runs]
        major_baselines = [
            run["metrics"]["major_allele_baseline"]
            for run in condition_runs
        ]
        accuracies = [
            float(item["accuracy"])
            for item in metrics
            if item["accuracy"] is not None
        ]
        brier_scores = [
            float(item["brier_score"])
            for item in metrics
            if item["brier_score"] is not None
        ]
        confidences = [
            float(item["mean_confidence"])
            for item in metrics
            if item["mean_confidence"] is not None
        ]
        baseline_accuracies = [
            float(item["accuracy"])
            for item in major_baselines
            if item["accuracy"] is not None
        ]
        baseline_brier_scores = [
            float(item["brier_score"])
            for item in major_baselines
            if item["brier_score"] is not None
        ]
        baseline_accuracy_differences = [
            float(metric["accuracy"]) - float(baseline["accuracy"])
            for metric, baseline in zip(metrics, major_baselines)
            if metric["accuracy"] is not None and baseline["accuracy"] is not None
        ]
        locus_metrics = [
            run["metrics"]["locus_metrics"] for run in condition_runs
        ]
        empirical_r2_by_replicate = [
            float(np.mean(values))
            for values in (
                [
                    item["empirical_dosage_r2"]
                    for item in loci
                    if item["empirical_dosage_r2"] is not None
                ]
                for loci in locus_metrics
            )
            if values
        ]
        estimated_r2_by_replicate = [
            float(np.mean(values))
            for values in (
                [
                    item["estimated_quality_r2"]
                    for item in loci
                    if item["estimated_quality_r2"] is not None
                ]
                for loci in locus_metrics
            )
            if values
        ]
        error_by_replicate = [
            float(np.mean(values))
            for values in (
                [
                    item["quality_estimation_error"]
                    for item in loci
                    if item["quality_estimation_error"] is not None
                ]
                for loci in locus_metrics
            )
            if values
        ]
        absolute_error_by_replicate = [
            float(np.mean(values))
            for values in (
                [
                    abs(item["quality_estimation_error"])
                    for item in loci
                    if item["quality_estimation_error"] is not None
                ]
                for loci in locus_metrics
            )
            if values
        ]
        paired_accuracy = []
        paired_brier = []
        for run in condition_runs:
            baseline = baseline_by_replicate[int(run["replicate_id"])]
            current_metrics = run["metrics"]["aggregate"]
            baseline_metrics = baseline["metrics"]["aggregate"]
            if (
                current_metrics["accuracy"] is not None
                and baseline_metrics["accuracy"] is not None
            ):
                paired_accuracy.append(
                    float(current_metrics["accuracy"])
                    - float(baseline_metrics["accuracy"])
                )
            if (
                current_metrics["brier_score"] is not None
                and baseline_metrics["brier_score"] is not None
            ):
                paired_brier.append(
                    float(current_metrics["brier_score"])
                    - float(baseline_metrics["brier_score"])
                )
        accuracy_mean, accuracy_sd = summary(accuracies)
        brier_mean, brier_sd = summary(brier_scores)
        confidence_mean, confidence_sd = summary(confidences)
        baseline_accuracy_mean, baseline_accuracy_sd = summary(
            baseline_accuracies
        )
        baseline_brier_mean, baseline_brier_sd = summary(baseline_brier_scores)
        baseline_accuracy_difference_mean, baseline_accuracy_difference_sd = (
            summary(baseline_accuracy_differences)
        )
        empirical_r2_mean, empirical_r2_sd = summary(
            empirical_r2_by_replicate
        )
        estimated_r2_mean, estimated_r2_sd = summary(
            estimated_r2_by_replicate
        )
        error_mean, error_sd = summary(error_by_replicate)
        absolute_error_mean, absolute_error_sd = summary(
            absolute_error_by_replicate
        )
        paired_accuracy_mean, paired_accuracy_sd = summary(paired_accuracy)
        paired_brier_mean, paired_brier_sd = summary(paired_brier)
        summaries.append(
            {
                "condition_id": condition_id,
                "settings": condition_runs[0]["settings"],
                "replicate_count": len(condition_runs),
                "mean_accuracy": accuracy_mean,
                "sd_accuracy": accuracy_sd,
                "mean_major_allele_baseline_accuracy": baseline_accuracy_mean,
                "sd_major_allele_baseline_accuracy": baseline_accuracy_sd,
                "mean_hmm_minus_baseline_accuracy": (
                    baseline_accuracy_difference_mean
                ),
                "sd_hmm_minus_baseline_accuracy": (
                    baseline_accuracy_difference_sd
                ),
                "mean_brier_score": brier_mean,
                "sd_brier_score": brier_sd,
                "mean_major_allele_baseline_brier_score": baseline_brier_mean,
                "sd_major_allele_baseline_brier_score": baseline_brier_sd,
                "mean_posterior_confidence": confidence_mean,
                "sd_posterior_confidence": confidence_sd,
                "mean_empirical_dosage_r2": empirical_r2_mean,
                "sd_empirical_dosage_r2": empirical_r2_sd,
                "mean_estimated_quality_r2": estimated_r2_mean,
                "sd_estimated_quality_r2": estimated_r2_sd,
                "mean_quality_estimation_error": error_mean,
                "sd_quality_estimation_error": error_sd,
                "mean_absolute_quality_estimation_error": absolute_error_mean,
                "sd_absolute_quality_estimation_error": absolute_error_sd,
                "mean_paired_accuracy_difference_vs_first_condition": (
                    paired_accuracy_mean
                ),
                "sd_paired_accuracy_difference": paired_accuracy_sd,
                "mean_paired_brier_difference_vs_first_condition": (
                    paired_brier_mean
                ),
                "sd_paired_brier_difference": paired_brier_sd,
            }
        )
    return summaries


def run_controlled_experiment(
    experiment_type: str,
    seed: int = 615,
    replicate_count: int = 2,
    target_count: int = 12,
    site_count: int = 80,
    panel_size: int = 40,
    target_population: str = "A",
    evaluation_fraction: float = 0.2,
    observation_densities: Sequence[float] = DEFAULT_DENSITIES,
    marker_strategies: Sequence[str] = DEFAULT_MARKER_STRATEGIES,
    marker_density: float = 0.5,
    reference_representations: Sequence[float] = (
        DEFAULT_REFERENCE_REPRESENTATIONS
    ),
    epsilon: float = 0.01,
    redraw_probability: float = 0.03,
) -> Dict[str, object]:
    """Run paired conditions on shared truth, evaluation loci, and candidate pools."""
    _validate_sweep(
        experiment_type,
        seed,
        replicate_count,
        target_count,
        site_count,
        panel_size,
        evaluation_fraction,
        observation_densities,
        marker_density,
        reference_representations,
    )
    if target_population not in POPULATIONS:
        raise ValueError("target_population must be A, B, or C")
    if not 0 <= epsilon <= 1 or not 0 <= redraw_probability <= 1:
        raise ValueError("HMM parameters must be between 0 and 1")
    if not marker_strategies:
        raise ValueError("marker_strategies must not be empty")
    if any(
        strategy not in ("random", "evenly_spaced", "higher_maf", "lower_maf")
        for strategy in marker_strategies
    ):
        raise ValueError("unsupported marker strategy")

    condition_specs = _conditions(
        experiment_type,
        observation_densities,
        marker_strategies,
        reference_representations,
        marker_density,
    )
    root_seed = np.random.SeedSequence(int(seed))
    replicate_sequences = root_seed.spawn(replicate_count)
    output_runs = []
    prediction_rows = []
    replicate_metadata = []
    started = time.perf_counter()

    for replicate_index, replicate_sequence in enumerate(replicate_sequences):
        replicate_seed = int(
            replicate_sequence.generate_state(1, dtype=np.uint32)[0]
        )
        evaluation_sequence, mask_sequence = np.random.SeedSequence(
            replicate_seed
        ).spawn(2)
        data = simulate_experiment(
            seed=replicate_seed,
            site_count=site_count,
            panel_size=panel_size,
            target_population=target_population,
            target_representation=0.5,
            candidates_per_population=panel_size,
            target_count=target_count,
        )
        evaluation_seed = int(
            evaluation_sequence.generate_state(1, dtype=np.uint32)[0]
        )
        mask_seed = int(mask_sequence.generate_state(1, dtype=np.uint32)[0])
        evaluation_rng = np.random.default_rng(evaluation_seed)
        evaluation_count = min(
            site_count - 1,
            max(1, _rounded_count(site_count, evaluation_fraction)),
        )
        evaluation_sites = tuple(
            sorted(
                int(site)
                for site in evaluation_rng.choice(
                    site_count, size=evaluation_count, replace=False
                )
            )
        )
        evaluation_set = set(evaluation_sites)
        eligible_sites = tuple(
            site for site in range(site_count) if site not in evaluation_set
        )
        mask_rng = np.random.default_rng(mask_seed)
        priorities = mask_rng.random(site_count)
        replicate_metadata.append(
            {
                "replicate_id": replicate_index,
                "seed": replicate_seed,
                "evaluation_seed": evaluation_seed,
                "mask_seed": mask_seed,
                "evaluation_sites": list(evaluation_sites),
                "target_population_labels": list(
                    data.target_population_labels
                ),
                "target_truths": data.target_haplotypes.tolist(),
                "candidate_haplotypes": data.candidate_haplotypes.tolist(),
                "candidate_population_labels": list(
                    data.candidate_population_labels
                ),
                "candidate_ids": list(data.candidate_ids),
                "site_alleles": [list(pair) for pair in data.site_alleles],
            }
        )

        for condition_index, condition in enumerate(condition_specs):
            representation = float(
                condition.get("target_representation", 0.5)
            )
            panel, panel_labels, panel_counts, reference_ids = _reference_panel(
                data, panel_size, target_population, representation
            )
            frequencies = np.mean(panel, axis=0)
            strategy = str(condition.get("marker_strategy", "random"))
            observation_density = float(condition["observation_density"])
            observed_count = _rounded_count(
                len(eligible_sites), observation_density
            )
            selected_sites = _select_observed_sites(
                eligible_sites,
                observed_count,
                strategy,
                priorities,
                frequencies,
            )
            observed_set = set(selected_sites)
            observation_mask = np.asarray(
                [site in observed_set for site in range(site_count)],
                dtype=bool,
            )
            evaluation_mask = np.ones((target_count, site_count), dtype=bool)
            evaluation_mask[:, list(evaluation_sites)] = False
            dosage_matrix = np.empty((target_count, site_count), dtype=float)
            call_matrix = np.empty((target_count, site_count), dtype=np.int8)
            run_started = time.perf_counter()
            for sample_index, truth in enumerate(data.target_haplotypes):
                observed_target = [
                    int(allele) if observation_mask[site] else None
                    for site, allele in enumerate(truth)
                ]
                result = run_forward_backward(
                    observed_target,
                    panel.tolist(),
                    epsilon=epsilon,
                    redraw_probability=redraw_probability,
                    include_viterbi=False,
                )
                calls = call_alleles(result.allele_probabilities)
                dosage_matrix[sample_index] = [
                    probabilities[1]
                    for probabilities in result.allele_probabilities
                ]
                call_matrix[sample_index] = calls
            runtime_seconds = time.perf_counter() - run_started
            metrics = evaluate_predictions(
                truth=data.target_haplotypes.tolist(),
                observed_mask=evaluation_mask.tolist(),
                dosages=dosage_matrix.tolist(),
                hard_calls=call_matrix.tolist(),
                reference_haplotypes=panel.tolist(),
                target_populations=data.target_population_labels,
            )
            condition_id = f"condition-{condition_index + 1:02d}"
            actual_density = len(selected_sites) / site_count
            run_record = {
                "condition_id": condition_id,
                "replicate_id": replicate_index,
                "replicate_seed": replicate_seed,
                "experiment_type": experiment_type,
                "settings": {
                    **condition,
                    "marker_strategy": strategy,
                    "requested_density_of_eligible_sites": observation_density,
                    "actual_observation_density": actual_density,
                    "fixed_evaluation_loci": list(evaluation_sites),
                    "observed_loci": list(selected_sites),
                    "panel_size": panel_size,
                    "reference_population_counts": dict(panel_counts),
                    "reference_ids": list(reference_ids),
                    "reference_population_labels": list(panel_labels),
                    "target_population": target_population,
                    "eligible_observation_loci": list(eligible_sites),
                    "epsilon": epsilon,
                    "redraw_probability": redraw_probability,
                },
                "metrics": metrics,
                "runtime_seconds": runtime_seconds,
            }
            output_runs.append(run_record)
            for sample_index, truth in enumerate(data.target_haplotypes):
                for site in range(site_count):
                    probability = float(dosage_matrix[sample_index, site])
                    prediction_rows.append(
                        {
                            "condition_id": condition_id,
                            "replicate_id": replicate_index,
                            "replicate_seed": replicate_seed,
                            "sample_id": f"target-{sample_index + 1:03d}",
                            "target_population": data.target_population_labels[
                                sample_index
                            ],
                            "site_index": site,
                            "evaluation_locus": site in evaluation_set,
                            "observed": bool(observation_mask[site]),
                            "truth": int(truth[site]),
                            "dosage": probability,
                            "hard_call": (
                                int(truth[site])
                                if observation_mask[site]
                                else int(call_matrix[sample_index, site])
                            ),
                            "posterior_confidence": max(
                                probability, 1.0 - probability
                            ),
                            "correct": (
                                bool(
                                    call_matrix[sample_index, site] == truth[site]
                                )
                                if site in evaluation_set
                                else None
                            ),
                            "reference_allele_frequency": float(
                                frequencies[site]
                            ),
                            "observation_density": actual_density,
                            "marker_strategy": strategy,
                            "reference_population_counts": json.dumps(
                                dict(panel_counts), sort_keys=True
                            ),
                        }
                    )

    return {
        "schema_version": 1,
        "experiment_id": hashlib.sha256(
            json.dumps(
                {
                    "seed": int(seed),
                    "experiment_type": experiment_type,
                    "replicate_count": replicate_count,
                    "target_count": target_count,
                    "site_count": site_count,
                    "panel_size": panel_size,
                },
                sort_keys=True,
            ).encode("utf-8")
        ).hexdigest()[:16],
        "experiment_type": experiment_type,
        "seed": int(seed),
        "generator": "block-founder simulator v1",
        "model": "haploid reference-copying HMM v1",
        "array_orientation": {
            "targets": "samples_by_sites",
            "reference_panel": "haplotypes_by_sites",
        },
        "configuration": {
            "replicate_count": replicate_count,
            "target_count": target_count,
            "site_count": site_count,
            "panel_size": panel_size,
            "target_population": target_population,
            "evaluation_fraction": evaluation_fraction,
            "conditions": condition_specs,
            "epsilon": epsilon,
            "redraw_probability": redraw_probability,
        },
        "replicates": replicate_metadata,
        "runs": output_runs,
        "condition_summaries": _replicate_summaries(output_runs),
        "prediction_rows": prediction_rows,
        "total_runtime_seconds": time.perf_counter() - started,
    }


def _write_exports(result: Mapping[str, object], output_prefix: Path) -> None:
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    json_path = output_prefix.with_suffix(".json")
    json_path.write_text(json.dumps(result, indent=2), encoding="utf-8")

    prediction_path = output_prefix.with_name(
        output_prefix.name + "_predictions.csv"
    )
    prediction_rows = result["prediction_rows"]
    if prediction_rows:
        with prediction_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(prediction_rows[0]))
            writer.writeheader()
            writer.writerows(prediction_rows)

    replicate_path = output_prefix.with_name(
        output_prefix.name + "_replicates.csv"
    )
    runs = result["runs"]
    with replicate_path.open("w", newline="", encoding="utf-8") as handle:
        fields = (
            "condition_id",
            "replicate_id",
            "replicate_seed",
            "experiment_type",
            "settings",
            "accuracy",
            "brier_score",
            "mean_confidence",
            "evaluated_count",
            "runtime_seconds",
        )
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for run in runs:
            aggregate = run["metrics"]["aggregate"]
            writer.writerow(
                {
                    "condition_id": run["condition_id"],
                    "replicate_id": run["replicate_id"],
                    "replicate_seed": run["replicate_seed"],
                    "experiment_type": run["experiment_type"],
                    "settings": json.dumps(run["settings"], sort_keys=True),
                    "accuracy": aggregate["accuracy"],
                    "brier_score": aggregate["brier_score"],
                    "mean_confidence": aggregate["mean_confidence"],
                    "evaluated_count": aggregate["evaluated_count"],
                    "runtime_seconds": run["runtime_seconds"],
                }
            )

    summary_path = output_prefix.with_name(
        output_prefix.name + "_conditions.csv"
    )
    summaries = result["condition_summaries"]
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        fields = (
            "condition_id",
            "settings",
            "replicate_count",
            "mean_accuracy",
            "sd_accuracy",
            "mean_major_allele_baseline_accuracy",
            "sd_major_allele_baseline_accuracy",
            "mean_hmm_minus_baseline_accuracy",
            "sd_hmm_minus_baseline_accuracy",
            "mean_brier_score",
            "sd_brier_score",
            "mean_major_allele_baseline_brier_score",
            "sd_major_allele_baseline_brier_score",
            "mean_posterior_confidence",
            "sd_posterior_confidence",
            "mean_empirical_dosage_r2",
            "sd_empirical_dosage_r2",
            "mean_estimated_quality_r2",
            "sd_estimated_quality_r2",
            "mean_quality_estimation_error",
            "sd_quality_estimation_error",
            "mean_absolute_quality_estimation_error",
            "sd_absolute_quality_estimation_error",
            "mean_paired_accuracy_difference_vs_first_condition",
            "sd_paired_accuracy_difference",
            "mean_paired_brier_difference_vs_first_condition",
            "sd_paired_brier_difference",
        )
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for summary_row in summaries:
            writer.writerow(
                {
                    **summary_row,
                    "settings": json.dumps(
                        summary_row["settings"], sort_keys=True
                    ),
                }
            )


def main(argv: Optional[Sequence[str]] = None) -> None:
    parser = argparse.ArgumentParser(
        description="Run a reproducible Mr. Imputation pilot experiment."
    )
    parser.add_argument("--experiment", choices=EXPERIMENT_TYPES, default="density")
    parser.add_argument("--seed", type=int, default=615)
    parser.add_argument("--replicates", type=int, default=2)
    parser.add_argument("--targets", type=int, default=12)
    parser.add_argument("--sites", type=int, default=80)
    parser.add_argument("--panel-size", type=int, default=40)
    parser.add_argument(
        "--output-prefix", type=Path, default=Path("mr-imputation-pilot")
    )
    args = parser.parse_args(argv)
    result = run_controlled_experiment(
        experiment_type=args.experiment,
        seed=args.seed,
        replicate_count=args.replicates,
        target_count=args.targets,
        site_count=args.sites,
        panel_size=args.panel_size,
    )
    _write_exports(result, args.output_prefix)
    print(
        json.dumps(
            {
                "experiment_id": result["experiment_id"],
                "runs": len(result["runs"]),
                "prediction_rows": len(result["prediction_rows"]),
                "runtime_seconds": result["total_runtime_seconds"],
                "json": str(args.output_prefix.with_suffix(".json")),
                "conditions_csv": str(
                    args.output_prefix.with_name(
                        args.output_prefix.name + "_conditions.csv"
                    )
                ),
                "replicates_csv": str(
                    args.output_prefix.with_name(
                        args.output_prefix.name + "_replicates.csv"
                    )
                ),
                "predictions_csv": str(
                    args.output_prefix.with_name(
                        args.output_prefix.name + "_predictions.csv"
                    )
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
