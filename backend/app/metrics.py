"""Evaluation metrics for masked haploid alternative-allele predictions."""

from typing import Dict, List, Optional, Sequence

import numpy as np


def _classification_metrics(
    truth: np.ndarray,
    calls: np.ndarray,
    dosages: np.ndarray,
    confidence_threshold: float = 0.9,
) -> Dict[str, object]:
    count = int(truth.size)
    if count == 0:
        return {
            "evaluated_count": 0,
            "correct_count": 0,
            "incorrect_count": 0,
            "accuracy": None,
            "sensitivity": None,
            "precision": None,
            "specificity": None,
            "balanced_accuracy": None,
            "mean_confidence": None,
            "mean_confidence_correct": None,
            "mean_confidence_incorrect": None,
            "high_confidence_prediction_count": 0,
            "high_confidence_incorrect_count": 0,
            "high_confidence_incorrect_fraction": None,
            "high_confidence_error_rate": None,
            "confusion_matrix": [[0, 0], [0, 0]],
        }

    confidence = np.maximum(dosages, 1.0 - dosages)
    correct = calls == truth
    true_positive = int(np.sum((truth == 1) & (calls == 1)))
    false_positive = int(np.sum((truth == 0) & (calls == 1)))
    true_negative = int(np.sum((truth == 0) & (calls == 0)))
    false_negative = int(np.sum((truth == 1) & (calls == 0)))
    sensitivity = (
        true_positive / (true_positive + false_negative)
        if true_positive + false_negative
        else None
    )
    precision = (
        true_positive / (true_positive + false_positive)
        if true_positive + false_positive
        else None
    )
    specificity = (
        true_negative / (true_negative + false_positive)
        if true_negative + false_positive
        else None
    )
    balanced_accuracy = (
        (sensitivity + specificity) / 2.0
        if sensitivity is not None and specificity is not None
        else None
    )
    incorrect_confidence = confidence[~correct]
    high_confidence_incorrect = int(
        np.sum(incorrect_confidence >= confidence_threshold)
    )
    high_confidence_count = int(np.sum(confidence >= confidence_threshold))

    return {
        "evaluated_count": count,
        "correct_count": int(np.sum(correct)),
        "incorrect_count": int(np.sum(~correct)),
        "accuracy": float(np.mean(correct)),
        "sensitivity": sensitivity,
        "precision": precision,
        "specificity": specificity,
        "balanced_accuracy": balanced_accuracy,
        "mean_confidence": float(np.mean(confidence)),
        "mean_confidence_correct": (
            float(np.mean(confidence[correct])) if np.any(correct) else None
        ),
        "mean_confidence_incorrect": (
            float(np.mean(incorrect_confidence))
            if incorrect_confidence.size
            else None
        ),
        "high_confidence_prediction_count": high_confidence_count,
        "high_confidence_incorrect_count": high_confidence_incorrect,
        "high_confidence_incorrect_fraction": (
            high_confidence_incorrect / count
        ),
        "high_confidence_error_rate": (
            high_confidence_incorrect / high_confidence_count
            if high_confidence_count
            else None
        ),
        "confusion_matrix": [
            [true_negative, false_positive],
            [false_negative, true_positive],
        ],
    }


def _validated_arrays(
    truth: Sequence[Sequence[int]],
    observed_mask: Sequence[Sequence[bool]],
    dosages: Sequence[Sequence[float]],
    hard_calls: Sequence[Sequence[int]],
    reference_haplotypes: Sequence[Sequence[int]],
) -> tuple:
    truth_array = np.asarray(truth, dtype=np.int8)
    mask_array = np.asarray(observed_mask, dtype=bool)
    dosage_array = np.asarray(dosages, dtype=np.float64)
    calls_array = np.asarray(hard_calls, dtype=np.int8)
    panel_array = np.asarray(reference_haplotypes, dtype=np.int8)
    if truth_array.ndim != 2 or truth_array.shape[0] == 0:
        raise ValueError("truth must be a nonempty samples-by-sites matrix")
    if mask_array.shape != truth_array.shape:
        raise ValueError("observed_mask must match the truth matrix shape")
    if dosage_array.shape != truth_array.shape:
        raise ValueError("dosages must match the truth matrix shape")
    if calls_array.shape != truth_array.shape:
        raise ValueError("hard_calls must match the truth matrix shape")
    if panel_array.ndim != 2 or panel_array.shape[0] == 0:
        raise ValueError("reference_haplotypes must be a nonempty matrix")
    if panel_array.shape[1] != truth_array.shape[1]:
        raise ValueError("reference and target site counts must match")
    if not np.all(np.isin(truth_array, (0, 1))):
        raise ValueError("truth alleles must be binary")
    if not np.all(np.isin(calls_array, (0, 1))):
        raise ValueError("hard calls must be binary")
    if not np.all(np.isin(panel_array, (0, 1))):
        raise ValueError("reference alleles must be binary")
    if not np.all(np.isfinite(dosage_array)) or np.any(
        (dosage_array < -1e-12) | (dosage_array > 1 + 1e-12)
    ):
        raise ValueError("dosages must be finite probabilities between 0 and 1")
    dosage_array = np.clip(dosage_array, 0.0, 1.0)
    return truth_array, mask_array, dosage_array, calls_array, panel_array


def evaluate_predictions(
    truth: Sequence[Sequence[int]],
    observed_mask: Sequence[Sequence[bool]],
    dosages: Sequence[Sequence[float]],
    hard_calls: Sequence[Sequence[int]],
    reference_haplotypes: Sequence[Sequence[int]],
    target_populations: Optional[Sequence[str]] = None,
    confidence_threshold: float = 0.9,
    min_r2_samples: int = 3,
    calibration_bins: int = 10,
) -> Dict[str, object]:
    """Evaluate only masked alleles; undefined metrics are returned as null."""
    truth_array, mask_array, dosage_array, calls_array, panel_array = (
        _validated_arrays(
            truth, observed_mask, dosages, hard_calls, reference_haplotypes
        )
    )
    if not 0 <= confidence_threshold <= 1:
        raise ValueError("confidence_threshold must be between 0 and 1")
    if min_r2_samples < 2:
        raise ValueError("min_r2_samples must be at least 2")
    if calibration_bins <= 0:
        raise ValueError("calibration_bins must be positive")
    sample_count, site_count = truth_array.shape
    if target_populations is None:
        populations = ["unspecified"] * sample_count
    else:
        populations = list(target_populations)
        if len(populations) != sample_count:
            raise ValueError("target_populations must have one label per sample")

    evaluated = ~mask_array
    flat_truth = truth_array[evaluated]
    flat_calls = calls_array[evaluated]
    flat_dosages = dosage_array[evaluated]
    aggregate = _classification_metrics(
        flat_truth, flat_calls, flat_dosages, confidence_threshold
    )
    aggregate["high_confidence_threshold"] = confidence_threshold

    sample_metrics = []
    for sample in range(sample_count):
        selected = evaluated[sample]
        result = _classification_metrics(
            truth_array[sample, selected],
            calls_array[sample, selected],
            dosage_array[sample, selected],
            confidence_threshold,
        )
        result["sample_index"] = sample
        result["target_population"] = populations[sample]
        sample_metrics.append(result)

    reference_frequency = np.mean(panel_array, axis=0)
    baseline_calls = np.broadcast_to(
        (reference_frequency > 0.5).astype(np.int8), truth_array.shape
    )
    baseline_dosages = np.broadcast_to(reference_frequency, truth_array.shape)
    baseline_metrics = _classification_metrics(
        truth_array[evaluated],
        baseline_calls[evaluated],
        baseline_dosages[evaluated],
        confidence_threshold,
    )
    locus_metrics = []
    for site in range(site_count):
        selected = evaluated[:, site]
        site_truth = truth_array[selected, site]
        site_dosages = dosage_array[selected, site]
        site_calls = calls_array[selected, site]
        result = _classification_metrics(
            site_truth, site_calls, site_dosages, confidence_threshold
        )
        empirical_r2 = None
        if site_truth.size < min_r2_samples:
            empirical_r2_status = "insufficient_samples"
        elif np.var(site_truth) == 0:
            empirical_r2_status = "constant_truth"
        elif np.var(site_dosages) == 0:
            empirical_r2_status = "constant_dosage"
        else:
            correlation = float(np.corrcoef(site_truth, site_dosages)[0, 1])
            if np.isfinite(correlation):
                empirical_r2 = correlation * correlation
                empirical_r2_status = "defined"
            else:
                empirical_r2_status = "nonfinite_correlation"

        mean_dosage = (
            float(np.mean(site_dosages)) if site_dosages.size else None
        )
        estimated_r2 = None
        if site_dosages.size < 2:
            estimated_r2_status = "insufficient_samples"
        elif mean_dosage is None:
            estimated_r2_status = "no_evaluable_samples"
        elif mean_dosage * (1.0 - mean_dosage) <= 1e-12:
            estimated_r2_status = "monomorphic_or_near_monomorphic"
        else:
            denominator = mean_dosage * (1.0 - mean_dosage)
            estimated_r2 = float(np.var(site_dosages) / denominator)
            estimated_r2_status = "defined"
        maf = min(float(reference_frequency[site]), 1.0 - float(reference_frequency[site]))
        maf_bin = "rare" if maf < 0.01 else "low" if maf < 0.05 else "common"
        result.update(
            {
                "site_index": site,
                "n_evaluable_samples": int(site_truth.size),
                "reference_allele_frequency": float(reference_frequency[site]),
                "reference_maf": maf,
                "maf_bin": maf_bin,
                "empirical_dosage_r2": empirical_r2,
                "empirical_dosage_r2_status": empirical_r2_status,
                "minimum_evaluable_samples_for_empirical_r2": min_r2_samples,
                "estimated_quality_r2": estimated_r2,
                "estimated_quality_r2_status": estimated_r2_status,
                "minimum_evaluable_samples_for_estimated_quality": 2,
                "quality_estimation_error": (
                    estimated_r2 - empirical_r2
                    if estimated_r2 is not None and empirical_r2 is not None
                    else None
                ),
                "major_allele_baseline_accuracy": (
                    float(np.mean(baseline_calls[selected, site] == site_truth))
                    if site_truth.size
                    else None
                ),
            }
        )
        locus_metrics.append(result)

    calibration = []
    confidence = np.maximum(flat_dosages, 1.0 - flat_dosages)
    correctness = flat_calls == flat_truth
    for index in range(calibration_bins):
        lower = index / calibration_bins
        upper = (index + 1) / calibration_bins
        selected = (confidence >= lower) & (
            confidence <= upper if index == calibration_bins - 1 else confidence < upper
        )
        calibration.append(
            {
                "lower": lower,
                "upper": upper,
                "count": int(np.sum(selected)),
                "mean_confidence": (
                    float(np.mean(confidence[selected]))
                    if np.any(selected)
                    else None
                ),
                "empirical_accuracy": (
                    float(np.mean(correctness[selected]))
                    if np.any(selected)
                    else None
                ),
            }
        )

    population_metrics = {}
    for population in sorted(set(populations)):
        selected = np.asarray([label == population for label in populations])
        population_metrics[population] = _classification_metrics(
            truth_array[selected, :][evaluated[selected, :]],
            calls_array[selected, :][evaluated[selected, :]],
            dosage_array[selected, :][evaluated[selected, :]],
            confidence_threshold,
        )

    maf_stratified = {}
    for maf_bin in ("rare", "low", "common"):
        loci = [item for item in locus_metrics if item["maf_bin"] == maf_bin]
        defined_r2 = [
            item["empirical_dosage_r2"]
            for item in loci
            if item["empirical_dosage_r2"] is not None
        ]
        defined_quality = [
            item["estimated_quality_r2"]
            for item in loci
            if item["estimated_quality_r2"] is not None
        ]
        quality_errors = [
            item["quality_estimation_error"]
            for item in loci
            if item["quality_estimation_error"] is not None
        ]
        maf_stratified[maf_bin] = {
            "locus_count": len(loci),
            "defined_empirical_r2_count": len(defined_r2),
            "mean_empirical_dosage_r2": (
                float(np.mean(defined_r2)) if defined_r2 else None
            ),
            "mean_accuracy": (
                float(
                    np.mean(
                        [item["accuracy"] for item in loci if item["accuracy"] is not None]
                    )
                )
                if any(item["accuracy"] is not None for item in loci)
                else None
            ),
            "defined_estimated_quality_count": len(defined_quality),
            "mean_estimated_quality_r2": (
                float(np.mean(defined_quality)) if defined_quality else None
            ),
            "defined_quality_error_count": len(quality_errors),
            "mean_quality_estimation_error": (
                float(np.mean(quality_errors)) if quality_errors else None
            ),
        }

    defined_errors = [
        item["quality_estimation_error"]
        for item in locus_metrics
        if item["quality_estimation_error"] is not None
    ]
    return {
        "aggregate": aggregate,
        "major_allele_baseline": baseline_metrics,
        "sample_metrics": sample_metrics,
        "locus_metrics": locus_metrics,
        "population_metrics": population_metrics,
        "maf_stratified": maf_stratified,
        "calibration": calibration,
        "quality_estimation_error_summary": {
            "defined_locus_count": len(defined_errors),
            "mean_signed_error": (
                float(np.mean(defined_errors)) if defined_errors else None
            ),
            "mean_absolute_error": (
                float(np.mean(np.abs(defined_errors)))
                if defined_errors
                else None
            ),
        },
        "metric_notes": {
            "empirical_dosage_r2": (
                "Squared across-sample dosage correlation at each site; requires "
                "at least min_r2_samples masked, variable truth, and variable dosage."
            ),
            "estimated_quality_r2": (
                "Haploid variance-ratio analogue Var(dosage)/[mean(dosage)*(1-mean(dosage))]; "
                "not equivalent to a production imputation-quality metric."
            ),
            "posterior_confidence": (
                "Mean max(p, 1-p) across masked predictions; confidence is not accuracy."
            ),
        },
    }
