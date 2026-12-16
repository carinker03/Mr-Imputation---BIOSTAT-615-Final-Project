"""FastAPI routes for the first Mr. Imputation vertical slice."""

import hashlib
import json
import os
from typing import Any, Optional

import numpy as np
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware

from .hmm import (
    call_alleles,
    distance_dependent_redraw_probabilities,
    run_forward_backward,
)
from .masking import create_batch_automatic_masks
from .metrics import evaluate_predictions
from .schemas import (
    ExperimentRequest,
    ExperimentResponse,
    ImputeRequest,
    ImputeResponse,
)
from .simulation import simulate_experiment


app = FastAPI(title="Mr. Imputation API", version="0.1.0")
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        os.getenv("FRONTEND_ORIGIN", "http://localhost:5173"),
    ],
    allow_credentials=False,
    allow_methods=["GET", "POST"],
    allow_headers=["*"],
)


def _stable_id(prefix: str, values: Any) -> str:
    serialized = json.dumps(values, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(serialized.encode("utf-8")).hexdigest()[:12]
    return f"{prefix}-{digest}"


def _derive_mask_seed(seed: int, explicit_mask_seed: Optional[int]) -> int:
    if explicit_mask_seed is not None:
        return explicit_mask_seed
    sequence = np.random.SeedSequence(seed).spawn(2)
    return int(sequence[1].generate_state(1, dtype=np.uint32)[0])


@app.get("/health")
def health() -> dict:
    """Return a simple readiness response for local development."""
    return {"status": "ok", "service": "mr-imputation-api"}


@app.post("/experiments", response_model=ExperimentResponse)
def generate_experiment(request: ExperimentRequest) -> ExperimentResponse:
    """Generate synthetic data and apply an automatic observation mask."""
    mask_seed = _derive_mask_seed(request.seed, request.mask_seed)
    try:
        experiment = simulate_experiment(
            seed=request.seed,
            site_count=request.site_count,
            panel_size=request.panel_size,
            target_population=request.target_population,
            target_representation=request.target_representation,
            block_recombination_probability=request.block_recombination_probability,
            candidates_per_population=request.candidates_per_population,
            target_count=request.target_count,
            target_populations=request.target_populations,
        )
        masked_targets = create_batch_automatic_masks(
            experiment.target_haplotypes.tolist(),
            observed_fraction=request.observed_fraction,
            seed=mask_seed,
            mode=request.masking_mode,
        )
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error)) from error

    identity = {
        "seed": request.seed,
        "site_count": request.site_count,
        "panel_size": request.panel_size,
        "target_population": request.target_population,
        "target_representation": request.target_representation,
        "observed_fraction": request.observed_fraction,
        "block_recombination_probability": request.block_recombination_probability,
        "target_population_labels": list(experiment.target_population_labels),
        "masking_mode": request.masking_mode,
        "mask_seed": mask_seed,
    }
    return ExperimentResponse(
        experiment_id=_stable_id("experiment", {"seed": request.seed}),
        input_id=_stable_id("input", identity),
        seed=request.seed,
        mask_seed=mask_seed,
        target_population=request.target_population,
        target_count=len(masked_targets),
        target_population_labels=list(experiment.target_population_labels),
        site_count=experiment.site_count,
        panel_size=experiment.reference_haplotypes.shape[0],
        target_representation=request.target_representation,
        observed_fraction=request.observed_fraction,
        target_truth=list(masked_targets[0].truth),
        target_truths=[list(target.truth) for target in masked_targets],
        observed_target=list(masked_targets[0].hmm_target),
        observed_targets=[list(target.hmm_target) for target in masked_targets],
        observed_mask=list(masked_targets[0].observed_mask),
        observed_masks=[list(target.observed_mask) for target in masked_targets],
        masking_mode=request.masking_mode,
        block_recombination_probability=request.block_recombination_probability,
        reference_haplotypes=experiment.reference_haplotypes.tolist(),
        reference_population_labels=list(experiment.reference_population_labels),
        reference_ids=list(experiment.reference_ids),
        population_counts=dict(experiment.population_counts),
        site_alleles=[list(pair) for pair in experiment.site_alleles],
    )


@app.post("/impute", response_model=ImputeResponse)
def impute(request: ImputeRequest) -> ImputeResponse:
    """Impute observed targets; evaluate separately when truth is supplied."""
    observed_targets = (
        [request.observed_target]
        if request.observed_target is not None
        else request.observed_targets
    )
    if not observed_targets:
        raise HTTPException(status_code=422, detail="at least one target is required")
    if request.trace_sample_index >= len(observed_targets):
        raise HTTPException(
            status_code=422,
            detail="trace_sample_index is outside the target batch",
        )

    site_count = len(observed_targets[0])
    if site_count == 0 or any(
        len(target) != site_count for target in observed_targets
    ):
        raise HTTPException(
            status_code=422,
            detail="all observed targets must have the same nonzero site count",
        )

    try:
        if request.genetic_positions is not None:
            if len(request.genetic_positions) != site_count:
                raise ValueError(
                    "genetic_positions must contain one value per site"
                )
            redraw_probabilities = distance_dependent_redraw_probabilities(
                request.genetic_positions, request.reset_rate
            )
        elif request.redraw_probabilities is not None:
            redraw_probabilities = request.redraw_probabilities
        else:
            redraw_probabilities = request.redraw_probability

        sample_predictions = []
        trace_result = None
        for sample_index, observed_target in enumerate(observed_targets):
            result = run_forward_backward(
                observed_target,
                request.reference_haplotypes,
                epsilon=request.epsilon,
                redraw_probability=redraw_probabilities,
                include_viterbi=sample_index == request.trace_sample_index,
            )
            sample_predictions.append(
                {
                    "allele_probabilities": result.allele_probabilities,
                    "allele_calls": call_alleles(result.allele_probabilities),
                }
            )
            if sample_index == request.trace_sample_index:
                trace_result = result

        metrics = {}
        if request.evaluation_truth is not None:
            metrics = evaluate_predictions(
                truth=request.evaluation_truth,
                observed_mask=request.observed_masks,
                dosages=[
                    [probability[1] for probability in sample["allele_probabilities"]]
                    for sample in sample_predictions
                ],
                hard_calls=[
                    sample["allele_calls"] for sample in sample_predictions
                ],
                reference_haplotypes=request.reference_haplotypes,
                target_populations=request.target_populations,
                confidence_threshold=request.confidence_threshold,
            )
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error)) from error

    if trace_result is None:
        raise HTTPException(status_code=500, detail="selected trace was not computed")

    return ImputeResponse(
        alpha=trace_result.alpha,
        beta=trace_result.beta,
        gamma=trace_result.gamma,
        scaling_factors=trace_result.scaling_factors,
        allele_probabilities=trace_result.allele_probabilities,
        allele_calls=call_alleles(trace_result.allele_probabilities),
        viterbi_path=trace_result.viterbi_path,
        marginal_state_modes=trace_result.marginal_state_modes,
        trace_sample_index=request.trace_sample_index,
        sample_predictions=sample_predictions,
        metrics=metrics,
    )
