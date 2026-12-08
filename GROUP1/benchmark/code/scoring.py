"""Frozen parameters and baseline profiles shared by both benchmarks."""

import json

import numpy as np

from baseline.blosum62 import blosum62_integer_scores, blosum62_severity
from baseline.column_wise_scoring import AMINO_ACIDS, Alignment, column_profiles, henikoff_weights
from baseline.existing_methods import (
    LOG_SIZE, RVNEParameters, SiteProfiles, adjusted_entropy, background, blosum62_sum_of_pairs,
)
from scaw_rvne.scaw import METHOD_VERSION, context_from_settings
from .storage import PROJECT


DEFAULT_SETTINGS = PROJECT / "parameter_tuning" / "results" / "parameters.json"


def load_settings(path):
    saved = json.loads(path.read_text(encoding="utf-8"))
    if saved["context_version"] != METHOD_VERSION or set(saved["rvne"]) != {"r", "s1", "s2"}:
        raise ValueError("expected the frozen SCAW v2 retuning output")
    column = saved.get("column_rvne")
    if column is not None and set(column) != {"r", "s1", "s2"}:
        raise ValueError("column_rvne must specify r, s1, and s2")
    return (RVNEParameters(**saved["rvne"]), context_from_settings(saved["context"]),
            saved["rvne_tuning"], RVNEParameters(**column) if column is not None else None)


# ClustalW conservation symbols, applied to the supplied alignment without realigning it.
_CLUSTAL_STRONG = tuple(map(frozenset, "STA NEQK NHQK NDEQ QHRK MILV MILF HY FYW".split()))
_CLUSTAL_WEAK = tuple(map(frozenset, "CSA ATV SAG STNK STPA SGND SNDEQK NDEQHK NEQHRK FVLIM HFY".split()))


def _clustal_consensus(column: tuple[str, ...]) -> int:
    residues = set(column)
    if not residues.issubset(AMINO_ACIDS):
        return 0
    if len(residues) == 1:
        return 3
    if any(residues <= group for group in _CLUSTAL_STRONG):
        return 2
    return int(any(residues <= group for group in _CLUSTAL_WEAK))


def _al2co_variance(alignment: Alignment) -> np.ndarray:
    """Score the unweighted AL2CO variance measure using pooled canonical counts."""
    profiles = list(column_profiles(alignment))
    probabilities = np.array([site.frequencies for site in profiles])
    canonical_coverage = np.array([site.canonical_coverage for site in profiles])
    total = canonical_coverage.sum()
    if total == 0:
        return np.full(alignment.length, np.nan)
    pooled = (canonical_coverage @ probabilities) / total
    return np.square(probabilities - pooled).sum(axis=1)


COMPARATOR_IDS = {
    "Shannon": "shannon",
    "KL": "kl",
    "JSD": "jsd",
    "BLOSUM62": "blosum62_cost",
    "ClustalW consensus": "clustalw_consensus",
    "AL2CO variance": "al2co_variance",
}
STANDALONE_IDS = ("blosum62_sop", "adjusted_entropy")
BASELINE_IDS = (*COMPARATOR_IDS.values(), *STANDALONE_IDS)


def comparator_profiles(sites: SiteProfiles, alignment: Alignment, methods=COMPARATOR_IDS) -> dict[str, np.ndarray]:
    """Score the requested comparators with the shared RVNE mask and coverage multiplier."""
    p = sites.probabilities
    scores = {}
    if any(method in methods for method in ("Shannon", "KL", "JSD")):
        log_p = np.log(p, where=p > 0, out=np.zeros_like(p))
        if "Shannon" in methods:
            scores["Shannon"] = 1 + (p * log_p).sum(axis=1) / LOG_SIZE
        if "KL" in methods or "JSD" in methods:
            q = background(1)
            if "KL" in methods:
                scores["KL"] = (p * (log_p - np.log(q))).sum(axis=1) / np.log(2)
            if "JSD" in methods:
                middle = (p + q) / 2
                scores["JSD"] = ((p * (log_p - np.log(middle))).sum(axis=1)
                                 + (q * np.log(q / middle)).sum(axis=1)) / (2 * np.log(2))
    if "BLOSUM62" in methods:
        severity_matrix = np.asarray(blosum62_severity())
        severity = np.einsum("li,ij,lj->l", p, severity_matrix, p)
        scores["BLOSUM62"] = 1 - severity / np.max(severity_matrix)
    if "ClustalW consensus" in methods:
        scores["ClustalW consensus"] = np.fromiter(map(_clustal_consensus, zip(*alignment.sequences)),
                                                   dtype=float, count=alignment.length)
    if "AL2CO variance" in methods:
        scores["AL2CO variance"] = _al2co_variance(alignment)
    return {method: np.where(sites.valid, profile * sites.coverage, np.nan)
            for method, profile in scores.items()}


def standalone_profiles(alignment, sites, methods=STANDALONE_IDS):
    """Use the baseline package's distinct-pair and adjusted-entropy scores."""
    scores = {}
    if "blosum62_sop" in methods:
        profiles = column_profiles(alignment, henikoff_weights(alignment), include_pair_mass=True)
        matrix = blosum62_integer_scores()
        minimum, maximum = min(map(min, matrix)), max(map(max, matrix))
        sop = np.array([blosum62_sum_of_pairs(site.frequencies, site.same_residue_pair_mass)
                        if site.canonical_coverage > 0 else None for site in profiles], dtype=float)
        scores["blosum62_sop"] = (sop - minimum) / (maximum - minimum)
    if "adjusted_entropy" in methods:
        entropy = np.array([adjusted_entropy(row.tolist()) for row in sites.probabilities])
        scores["adjusted_entropy"] = 1 / (1 + entropy)
    return {method: np.where(sites.valid, profile * sites.coverage, np.nan)
            for method, profile in scores.items()}


def named_baselines(sites, alignment, methods=BASELINE_IDS):
    names = tuple(name for name, method in COMPARATOR_IDS.items() if method in methods)
    profiles = comparator_profiles(sites, alignment, names)
    return {**{COMPARATOR_IDS[name]: scores for name, scores in profiles.items()},
            **standalone_profiles(alignment, sites, methods)}
