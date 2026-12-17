"""A small, inspectable haploid reference-copying HMM.

The implementation uses Python lists rather than an API or global state so the
recurrences can be read directly and tested independently of FastAPI.
"""

from dataclasses import dataclass
from math import expm1, isfinite, log
from typing import List, Optional, Sequence, Union


@dataclass
class HMMResult:
    """Scaled posteriors, allele predictions, and hidden-state summaries."""

    alpha: List[List[float]]
    beta: List[List[float]]
    gamma: List[List[float]]
    scaling_factors: List[float]
    allele_probabilities: List[List[float]]
    viterbi_path: List[int]
    marginal_state_modes: List[int]


def _validate_inputs(
    target: Sequence[Optional[int]],
    panel: Sequence[Sequence[int]],
    epsilon: float,
    redraw_probabilities: Sequence[float],
) -> None:
    """Validate the bounded binary fixture inputs before running recurrences."""
    if not target:
        raise ValueError("target must contain at least one site")
    if not panel:
        raise ValueError("panel must contain at least one haplotype")
    site_count = len(target)
    if any(len(haplotype) != site_count for haplotype in panel):
        raise ValueError("every panel haplotype must match target length")
    if any(allele not in (0, 1, None) for allele in target):
        raise ValueError("target alleles must be 0, 1, or None for missing")
    if any(allele not in (0, 1) for haplotype in panel for allele in haplotype):
        raise ValueError("panel alleles must be binary")
    if not 0 <= epsilon <= 1:
        raise ValueError("epsilon must be between 0 and 1")
    if len(redraw_probabilities) != site_count - 1:
        raise ValueError(
            "redraw_probabilities must contain one value per adjacent-site pair"
        )
    if any(
        not isfinite(probability) or not 0 <= probability <= 1
        for probability in redraw_probabilities
    ):
        raise ValueError("redraw probabilities must be between 0 and 1")


def _expand_redraw_probabilities(
    redraw_probability: Union[float, Sequence[float]],
    site_count: int,
) -> List[float]:
    if isinstance(redraw_probability, (int, float)):
        if not isfinite(redraw_probability) or not 0 <= redraw_probability <= 1:
            raise ValueError("redraw_probability must be between 0 and 1")
        return [float(redraw_probability)] * (site_count - 1)
    probabilities = list(redraw_probability)
    if len(probabilities) != site_count - 1:
        raise ValueError(
            "redraw_probability sequence must contain one value per adjacent-site pair"
        )
    return [float(probability) for probability in probabilities]


def distance_dependent_redraw_probabilities(
    genetic_positions: Sequence[float],
    reset_rate: float,
) -> List[float]:
    """Convert nondecreasing genetic coordinates to reset probabilities.

    ``reset_rate`` is expressed per unit of the supplied coordinates; this
    is a model-specific copying reset, not a biological recombination rate.
    """
    if len(genetic_positions) == 0:
        raise ValueError("genetic_positions must contain at least one site")
    if not isfinite(reset_rate) or reset_rate < 0:
        raise ValueError("reset_rate must be finite and nonnegative")
    positions = [float(position) for position in genetic_positions]
    if any(not isfinite(position) for position in positions):
        raise ValueError("genetic positions must be finite")
    distances = [
        current - previous
        for previous, current in zip(positions, positions[1:])
    ]
    if any(distance < 0 for distance in distances):
        raise ValueError("genetic_positions must be nondecreasing")
    return [-expm1(-reset_rate * distance) for distance in distances]


def _viterbi_path(
    target: Sequence[Optional[int]],
    panel: Sequence[Sequence[int]],
    epsilon: float,
    redraw_probabilities: Sequence[float],
) -> List[int]:
    """Find the most probable joint state path in O(LK) time and memory."""
    site_count = len(target)
    panel_size = len(panel)
    previous = [
        -log(panel_size)
        + log(_emission(target[0], panel[state][0], epsilon))
        if _emission(target[0], panel[state][0], epsilon) > 0
        else float("-inf")
        for state in range(panel_size)
    ]
    backpointers = [[0] * panel_size for _ in range(site_count)]

    for site in range(1, site_count):
        best_state = max(range(panel_size), key=lambda state: previous[state])
        best_value = previous[best_state]
        second_state = -1
        second_value = float("-inf")
        for state, value in enumerate(previous):
            if state == best_state:
                continue
            if value > second_value:
                second_state = state
                second_value = value

        probability = redraw_probabilities[site - 1]
        log_same = log(1.0 - probability + probability / panel_size)
        log_redraw = (
            log(probability / panel_size)
            if probability > 0
            else float("-inf")
        )
        current = [float("-inf")] * panel_size
        for state in range(panel_size):
            other_state = second_state if best_state == state else best_state
            same_score = previous[state] + log_same
            other_score = (
                previous[other_state] + log_redraw
                if other_state >= 0
                else float("-inf")
            )
            if same_score >= other_score:
                predecessor = state
                score = same_score
            else:
                predecessor = other_state
                score = other_score
            emission = _emission(target[site], panel[state][site], epsilon)
            current[state] = (
                score + log(emission) if emission > 0 else float("-inf")
            )
            backpointers[site][state] = predecessor
        previous = current

    state = max(range(panel_size), key=lambda candidate: previous[candidate])
    path = [0] * site_count
    path[-1] = state
    for site in range(site_count - 1, 0, -1):
        path[site - 1] = backpointers[site][path[site]]
    return path


def _emission(
    target_allele: Optional[int],
    panel_allele: int,
    epsilon: float,
) -> float:
    """Return the observation likelihood for one hidden reference state."""
    if target_allele is None:
        return 1.0
    return 1.0 - epsilon if target_allele == panel_allele else epsilon


def call_alleles(allele_probabilities: Sequence[Sequence[float]]) -> List[int]:
    """Choose the most probable allele, resolving exact ties to allele 0."""
    return [
        1 if probabilities[1] > probabilities[0] else 0
        for probabilities in allele_probabilities
    ]


def run_forward_backward(
    target: Sequence[Optional[int]],
    panel: Sequence[Sequence[int]],
    epsilon: float = 0.01,
    redraw_probability: Union[float, Sequence[float]] = 0.03,
    include_viterbi: bool = True,
) -> HMMResult:
    """Compute scaled forward-backward posteriors for a binary haploid target.

    ``None`` denotes a missing target observation. The uniform-redraw
    transition permits an O(K) update by separating the same-row term from
    the sum over all previous states.
    """
    redraw_probabilities = _expand_redraw_probabilities(
        redraw_probability, len(target)
    )
    _validate_inputs(target, panel, epsilon, redraw_probabilities)

    site_count = len(target)
    panel_size = len(panel)
    initial_probability = 1.0 / panel_size
    alpha = [[0.0] * panel_size for _ in range(site_count)]
    beta = [[0.0] * panel_size for _ in range(site_count)]
    scaling_factors = [0.0] * site_count

    for state in range(panel_size):
        alpha[0][state] = initial_probability * _emission(
            target[0], panel[state][0], epsilon
        )
    scaling_factors[0] = sum(alpha[0])
    if scaling_factors[0] == 0:
        raise ValueError("initial evidence has zero probability")
    alpha[0] = [value / scaling_factors[0] for value in alpha[0]]

    for site in range(1, site_count):
        previous_total = sum(alpha[site - 1])
        for state in range(panel_size):
            transition_sum = (
                (1.0 - redraw_probabilities[site - 1])
                * alpha[site - 1][state]
                + redraw_probabilities[site - 1]
                * previous_total
                / panel_size
            )
            alpha[site][state] = transition_sum * _emission(
                target[site], panel[state][site], epsilon
            )
        scaling_factors[site] = sum(alpha[site])
        if scaling_factors[site] == 0:
            raise ValueError("site evidence has zero probability")
        alpha[site] = [
            value / scaling_factors[site] for value in alpha[site]
        ]

    beta[-1] = [1.0] * panel_size
    for site in range(site_count - 2, -1, -1):
        next_total = 0.0
        for next_state in range(panel_size):
            next_total += _emission(
                target[site + 1], panel[next_state][site + 1], epsilon
            ) * beta[site + 1][next_state]
        for state in range(panel_size):
            same_state_term = (
                (1.0 - redraw_probabilities[site])
                * _emission(target[site + 1], panel[state][site + 1], epsilon)
                * beta[site + 1][state]
            )
            redraw_term = (
                redraw_probabilities[site] * next_total / panel_size
            )
            beta[site][state] = (
                same_state_term + redraw_term
            ) / scaling_factors[site + 1]

    gamma = []
    for site in range(site_count):
        unnormalized = [
            alpha[site][state] * beta[site][state]
            for state in range(panel_size)
        ]
        gamma_total = sum(unnormalized)
        gamma.append([value / gamma_total for value in unnormalized])

    allele_probabilities = []
    for site in range(site_count):
        probability_one = sum(
            gamma[site][state]
            for state in range(panel_size)
            if panel[state][site] == 1
        )
        allele_probabilities.append([1.0 - probability_one, probability_one])

    viterbi_path = (
        _viterbi_path(target, panel, epsilon, redraw_probabilities)
        if include_viterbi
        else []
    )
    marginal_state_modes = [
        max(range(panel_size), key=lambda state: gamma[site][state])
        for site in range(site_count)
    ]
    all_values = alpha + beta + gamma + [scaling_factors] + allele_probabilities
    if not all(isfinite(value) for row in all_values for value in row):
        raise ValueError("inference produced a non-finite value")

    return HMMResult(
        alpha=alpha,
        beta=beta,
        gamma=gamma,
        scaling_factors=scaling_factors,
        allele_probabilities=allele_probabilities,
        viterbi_path=viterbi_path,
        marginal_state_modes=marginal_state_modes,
    )
