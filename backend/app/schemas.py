"""Validated request and response models for the local Mr. Imputation API."""

from typing import List, Literal, Optional

from pydantic import BaseModel, Field, model_validator


class ExperimentRequest(BaseModel):
    """Settings used to generate one deterministic synthetic experiment."""

    seed: int = Field(default=615)
    site_count: int = Field(default=40, ge=1, le=400)
    panel_size: int = Field(default=40, ge=1, le=300)
    target_population: Literal["A", "B", "C"] = "A"
    target_representation: float = Field(default=0.5, ge=0.0, le=1.0)
    observed_fraction: float = Field(default=0.4, ge=0.0, le=1.0)
    block_recombination_probability: float = Field(
        default=1.0, ge=0.0, le=1.0
    )
    target_count: int = Field(default=1, ge=1, le=100)
    target_populations: Optional[List[Literal["A", "B", "C"]]] = None
    masking_mode: Literal["shared", "independent"] = "shared"
    candidates_per_population: int = Field(default=100, ge=1, le=1000)
    mask_seed: Optional[int] = None

    @model_validator(mode="after")
    def validate_target_populations(self):
        if (
            self.target_populations is not None
            and len(self.target_populations) != self.target_count
        ):
            raise ValueError(
                "target_populations must contain one label per target"
            )
        return self


class ExperimentResponse(BaseModel):
    """JSON-safe synthetic data and its exact generated settings."""

    experiment_id: str
    input_id: str
    seed: int
    mask_seed: int
    target_population: str
    target_count: int
    target_population_labels: List[str]
    site_count: int
    panel_size: int
    target_representation: float
    observed_fraction: float
    target_truth: List[int]
    target_truths: List[List[int]]
    observed_target: List[Optional[int]]
    observed_targets: List[List[Optional[int]]]
    observed_mask: List[bool]
    observed_masks: List[List[bool]]
    masking_mode: str
    block_recombination_probability: float
    reference_haplotypes: List[List[int]]
    reference_population_labels: List[str]
    reference_ids: List[str]
    population_counts: dict
    site_alleles: List[List[str]]


class ImputeRequest(BaseModel):
    """One or more observed targets and a shared reference panel."""

    observed_target: Optional[List[Optional[int]]] = None
    observed_targets: Optional[List[List[Optional[int]]]] = None
    reference_haplotypes: List[List[int]]
    epsilon: float = Field(default=0.01, ge=0.0, le=1.0)
    redraw_probability: float = Field(default=0.03, ge=0.0, le=1.0)
    redraw_probabilities: Optional[List[float]] = None
    genetic_positions: Optional[List[float]] = None
    reset_rate: Optional[float] = Field(default=None, ge=0.0)
    trace_sample_index: int = Field(default=0, ge=0, le=99)
    confidence_threshold: float = Field(default=0.9, ge=0.0, le=1.0)
    evaluation_truth: Optional[List[List[int]]] = None
    observed_masks: Optional[List[List[bool]]] = None
    target_populations: Optional[List[str]] = None

    @model_validator(mode="after")
    def validate_targets_and_transitions(self):
        if (self.observed_target is None) == (self.observed_targets is None):
            raise ValueError(
                "provide exactly one of observed_target or observed_targets"
            )
        if self.redraw_probabilities is not None and (
            self.genetic_positions is not None or self.reset_rate is not None
        ):
            raise ValueError(
                "provide redraw_probabilities or distance inputs, not both"
            )
        if (self.genetic_positions is None) != (self.reset_rate is None):
            raise ValueError(
                "genetic_positions and reset_rate must be provided together"
            )
        if (self.evaluation_truth is None) != (self.observed_masks is None):
            raise ValueError(
                "evaluation_truth and observed_masks must be provided together"
            )
        return self


class SamplePrediction(BaseModel):
    """Per-sample allele probabilities and hard calls."""

    allele_probabilities: List[List[float]]
    allele_calls: List[int]


class ImputeResponse(BaseModel):
    """Selected trace, batch predictions, and masked-only evaluation."""

    alpha: List[List[float]]
    beta: List[List[float]]
    gamma: List[List[float]]
    scaling_factors: List[float]
    allele_probabilities: List[List[float]]
    allele_calls: List[int]
    viterbi_path: List[int]
    marginal_state_modes: List[int]
    trace_sample_index: int
    sample_predictions: List[SamplePrediction]
    metrics: dict
