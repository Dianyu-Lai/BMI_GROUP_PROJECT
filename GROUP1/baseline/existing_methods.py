"""Published column-wise conservation and variability scoring methods."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
from math import fsum, inf, isfinite, log, log2
from statistics import mean
from typing import TYPE_CHECKING, Iterator, Sequence

from .blosum62 import REFERENCE_DIR, blosum62_integer_scores, load_blosum62
from .column_wise_scoring import AMINO_ACIDS, GAPS, Alignment, column_profiles, henikoff_weights

if TYPE_CHECKING:
    import numpy as np


SIZE = len(AMINO_ACIDS)
LOG_SIZE = log(SIZE)
PSD_TOLERANCE = 1e-12
TENTHS = tuple(i / 10 for i in range(11))


def shannon_entropy(frequencies: Sequence[float]) -> float:
    """Return Shannon variability on a fixed 20-residue alphabet."""
    value = fsum(-p * log(p) for p in frequencies if p > 0) / LOG_SIZE
    return min(1.0, value)


def kl_divergence(frequencies: Sequence[float], background: Sequence[float]) -> float:
    """Return the KL divergence in bits."""
    terms = (
        p * (log2(p) - log2(q)) if q > 0 else inf
        for p, q in zip(frequencies, background, strict=True)
        if p > 0
    )
    return max(0.0, fsum(terms))


def jensen_shannon_divergence(frequencies: Sequence[float], background: Sequence[float]) -> float:
    """Return the equal-weight Jensen-Shannon divergence in bits."""
    midpoint = tuple((p + q) / 2 for p, q in zip(frequencies, background, strict=True))
    return (kl_divergence(frequencies, midpoint) + kl_divergence(background, midpoint)) / 2


@lru_cache(maxsize=1)
def _blosum62_mean_off_diagonal() -> tuple[float, ...]:
    return tuple(
        mean(score for j, score in enumerate(row) if i != j)
        for i, row in enumerate(blosum62_integer_scores())
    )


def adjusted_entropy(frequencies: Sequence[float]) -> float:
    """Return Zhang et al.'s Shannon entropy divided by a similarity coefficient."""
    observed = [i for i, frequency in enumerate(frequencies) if frequency > 0]
    if len(observed) < 2:
        return 0.0
    matrix = blosum62_integer_scores()
    row_means = _blosum62_mean_off_diagonal()
    observed_similarity = mean(matrix[i][j] for i, j in combinations(observed, 2))
    expected_similarity = mean(row_means[i] for i in observed)
    coefficient = 2 ** ((observed_similarity - expected_similarity) / 2)
    entropy = fsum(-frequencies[i] * log(frequencies[i]) for i in observed)
    return entropy / coefficient


def blosum62_sum_of_pairs(
    frequencies: Sequence[float], same_residue_pair_mass: Sequence[float]
) -> float | None:
    """Return mean BLOSUM62 similarity over distinct pairs of sequences."""
    matrix = blosum62_integer_scores()
    observed = [(i, frequency) for i, frequency in enumerate(frequencies) if frequency > 0]
    masses = [same_residue_pair_mass[i] for i, _ in observed]
    scores = [mass * matrix[i][i] for mass, (i, _) in zip(masses, observed)]
    for (i, p), (j, q) in combinations(observed, 2):
        pair_mass = p * q
        masses.append(pair_mass)
        scores.append(pair_mass * matrix[i][j])
    total_mass = fsum(masses)
    return fsum(scores) / total_mass if total_mass else None


@dataclass(frozen=True)
class SiteScore:
    position: int
    nongap_coverage: float
    canonical_coverage: float
    entropy_variability: float | None


@dataclass(frozen=True)
class ReferenceSiteScore(SiteScore):
    kl_variability: float | None
    jsd_variability: float | None
    blosum62_sop_variability: float | None
    adjusted_entropy_variability: float | None


def score_alignment(
    alignment: Alignment,
    *,
    weights: Sequence[float] | None = None,
    gap_penalty: float = 0.0,
    reference_baselines: bool = False,
) -> Iterator[SiteScore]:
    """Yield site scores in alignment order. Higher means more variable."""
    if not isfinite(gap_penalty) or gap_penalty < 0:
        raise ValueError("gap penalty must be finite and non-negative")
    background = load_blosum62().background if reference_baselines else None
    profiles = column_profiles(alignment, weights, include_pair_mass=reference_baselines)
    for position, column in enumerate(profiles, 1):
        frequencies = column.frequencies
        penalty = gap_penalty * (1 - column.nongap_coverage)
        has_residues = column.canonical_coverage > 0
        shannon = shannon_entropy(frequencies) + penalty if has_residues else None
        scores = (position, column.nongap_coverage, column.canonical_coverage, shannon)
        if background is None:
            yield SiteScore(*scores)
        elif not has_residues:
            yield ReferenceSiteScore(*scores, None, None, None, None)
        else:
            sop = blosum62_sum_of_pairs(frequencies, column.same_residue_pair_mass)
            yield ReferenceSiteScore(
                *scores,
                kl_variability=-kl_divergence(frequencies, background) + penalty,
                jsd_variability=-jensen_shannon_divergence(frequencies, background) + penalty,
                blosum62_sop_variability=-sop + penalty if sop is not None else None,
                adjusted_entropy_variability=adjusted_entropy(frequencies) + penalty,
            )


# Published relative von Neumann entropy (RVNE).
@dataclass(frozen=True, order=True)
class RVNEParameters:
    """Background relativity, observed similarity and background similarity."""

    r: float = 0.8
    s1: float = 0.8
    s2: float = 0.8

    def __post_init__(self) -> None:
        if not (0 <= self.r <= 1 and 0 <= self.s1 <= 1 and 0 <= self.s2 < 1):
            raise ValueError("require 0 <= r,s1 <= 1 and 0 <= s2 < 1")


DEFAULT_PARAMETERS = RVNEParameters()


@dataclass(frozen=True)
class SiteProfiles:
    """Column probabilities and unweighted nongap fraction, in alignment order."""

    probabilities: np.ndarray
    coverage: np.ndarray
    valid: np.ndarray


@lru_cache(maxsize=1)
def blosum_pair_frequencies() -> np.ndarray:
    """Read the symmetric joint frequencies from the rounded original qij table."""
    import numpy as np

    source = REFERENCE_DIR / "blosum62.qij"
    lines = [line.split() for line in source.read_text(encoding="ascii").splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if "".join(lines[0]) != AMINO_ACIDS or len(lines[1:]) != SIZE:
        raise ValueError("unexpected BLOSUM62 qij alphabet or matrix size")
    matrix = np.zeros((SIZE, SIZE))
    for i, row in enumerate(lines[1:]):
        if len(row) != i + 1:
            raise ValueError("expected a lower-triangular qij table")
        matrix[i, :i + 1] = matrix[:i + 1, i] = tuple(map(float, row))
    if not np.all(np.isfinite(matrix) & (matrix > 0)) or abs(matrix.sum() - 1) > 0.02:
        raise ValueError("invalid BLOSUM62 qij probabilities")
    matrix.setflags(write=False)
    return matrix


@lru_cache(maxsize=64)
def similarity(s: float) -> np.ndarray:
    """Construct A(s), verifying positive semidefiniteness with a symmetric solver."""
    import numpy as np

    if not 0 <= s <= 1:
        raise ValueError("similarity must be in [0, 1]")
    if s == 0:
        matrix = np.eye(SIZE)
    elif s == 1:
        matrix = np.ones((SIZE, SIZE))
    else:
        joint = blosum_pair_frequencies()
        normalized = joint / np.sqrt(np.outer(joint.diagonal(), joint.diagonal()))
        matrix = normalized ** ((1 - s) / s)
    if np.linalg.eigvalsh(matrix)[0] < -PSD_TOLERANCE:
        raise ValueError("A(s) is not positive semidefinite")
    matrix.setflags(write=False)
    return matrix


def background(r: float) -> np.ndarray:
    """Interpolate between the uniform and normalized BLOSUM62 marginals."""
    if not 0 <= r <= 1:
        raise ValueError("background relativity must be in [0, 1]")
    joint = blosum_pair_frequencies()
    return (1 - r) / SIZE + r * joint.sum(axis=1) / joint.sum()


def density(probabilities: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Construct one density matrix or a batch from normalized probabilities."""
    import numpy as np

    roots = np.sqrt(probabilities)
    return roots[..., :, None] * matrix * roots[..., None, :]


def _spectral_entropy_terms(values: np.ndarray) -> np.ndarray:
    """Evaluate sum λ log_20(λ) along the last axis."""
    import numpy as np

    if np.any(values < -PSD_TOLERANCE):
        raise ValueError("observed density has a materially negative eigenvalue")
    positive = values > 0
    logs = np.log(values, out=np.zeros_like(values), where=positive)
    return np.sum(values * logs, axis=-1) / LOG_SIZE


def _background_eigenpairs(sigma: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    import numpy as np

    eigenvalues, vectors = np.linalg.eigh(sigma)
    if np.any(eigenvalues <= 0):
        raise ValueError("background density must be numerically positive definite")
    return np.log(eigenvalues) / LOG_SIZE, vectors


def rvne_relative_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Calculate the original eigenvector-overlap expression (equation 11)."""
    import numpy as np

    values, vectors = np.linalg.eigh(rho)
    log_background, background_vectors = _background_eigenpairs(sigma)
    overlaps = (vectors.T @ background_vectors) ** 2
    return float(_spectral_entropy_terms(values) - np.maximum(values, 0) @ (overlaps @ log_background))


def rvne_relative_entropy_trace(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Calculate the equivalent matrix trace expression for baseline validation."""
    import numpy as np

    log_values, vectors = _background_eigenpairs(sigma)
    log_sigma = (vectors * log_values) @ vectors.T
    return float(_spectral_entropy_terms(np.linalg.eigvalsh(rho)) - np.trace(rho @ log_sigma))


def site_profiles(alignment: Alignment, max_gap: float = 0.3) -> SiteProfiles:
    """Calculate Henikoff-weighted frequencies and the paper's gap mask."""
    import numpy as np

    if not 0 <= max_gap <= 1:
        raise ValueError("maximum gap fraction must be in [0, 1]")
    weights = henikoff_weights(alignment)
    probabilities = np.array([site.frequencies for site in column_profiles(alignment, weights)])
    gap_fractions = np.fromiter(
        (sum(residue in GAPS for residue in column) / alignment.size
         for column in zip(*alignment.sequences)),
        dtype=float, count=alignment.length,
    )
    valid = (gap_fractions <= max_gap) & (probabilities.sum(axis=1) > 0)
    return SiteProfiles(probabilities, 1 - gap_fractions, valid)


def score_reference(
    sites: SiteProfiles, parameters: RVNEParameters = DEFAULT_PARAMETERS
) -> np.ndarray:
    """Return raw base-20 RVNE, marking excluded columns NaN."""
    import numpy as np

    observed = similarity(parameters.s1)
    sigma = density(background(parameters.r), similarity(parameters.s2))
    scores = np.full(len(sites.valid), np.nan)
    for i in np.flatnonzero(sites.valid):
        scores[i] = rvne_relative_entropy(density(sites.probabilities[i], observed), sigma)
    return scores


def paper_parameter_grid() -> tuple[RVNEParameters, ...]:
    """Return the 1,331 settings from the published search."""
    return tuple(RVNEParameters(*values) for values in product(TENTHS, TENTHS, (*TENTHS[:-1], 0.99)))
