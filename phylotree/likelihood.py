"""Felsenstein's pruning algorithm for phylogenetic likelihoods.

Likelihoods are computed under a substitution model providing stationary
frequencies ``pi`` and a branch-length-dependent transition matrix
``transition(t)``. Branch lengths come from the tree's node ages (parent age
minus child age), so trees used by the MCMC sampler can be scored directly
when tip data are available.

``JukesCantor`` is provided as a ready-to-use model. Partial likelihoods are
rescaled at every internal node, with log scale factors accumulated, so long
alignments or large trees do not underflow. Tips annotated with ``-``, ``.``
or ``?`` are treated as missing data; IUPAC ambiguity codes are supported.
"""

import math

from .tree import Node, Tree

BASES = "ACGT"

_IUPAC = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("CG"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}


class JukesCantor:
    """JC69 model: equal off-diagonal rate ``rate``, uniform frequencies."""

    def __init__(self, rate: float = 1.0):
        self.rate = rate
        self.pi = (0.25, 0.25, 0.25, 0.25)

    def transition(self, t: float) -> list[list[float]]:
        p_same = 0.25 + 0.75 * math.exp(-4.0 * self.rate * t)
        p_diff = 0.25 - 0.25 * math.exp(-4.0 * self.rate * t)
        return [
            [p_same if i == j else p_diff for j in range(4)]
            for i in range(4)
        ]


def _tip_vector(state: str) -> list[float]:
    if state in "-.?":
        return [1.0] * 4
    states = _IUPAC.get(state.upper())
    if states is None:
        raise ValueError(f"unknown state: {state!r}")
    return [1.0 if base in states else 0.0 for base in BASES]


def _site_log_likelihood(tree: Tree, states: dict, model) -> float:
    log_scales = {}

    def rec(node: Node) -> list[float]:
        if node.is_tip:
            log_scales[node] = 0.0
            return _tip_vector(states[node.label])
        left, right = node.children
        left_vector = rec(left)
        right_vector = rec(right)
        left_P = model.transition(node.age - left.age)
        right_P = model.transition(node.age - right.age)
        vector = [
            sum(left_P[i][j] * left_vector[j] for j in range(4))
            * sum(right_P[i][j] * right_vector[j] for j in range(4))
            for i in range(4)
        ]
        scale = max(vector)
        if scale <= 0.0:
            log_scales[node] = -math.inf
            return vector
        log_scales[node] = log_scales[left] + log_scales[right] + math.log(scale)
        return [value / scale for value in vector]

    root_vector = rec(tree.root)
    root_sum = sum(p * v for p, v in zip(model.pi, root_vector))
    if root_sum <= 0.0:
        return -math.inf
    return math.log(root_sum) + log_scales[tree.root]


def _n_sites(tree: Tree, alignment: dict) -> int:
    labels = {tip.label for tip in tree.tips()}
    if set(alignment) != labels:
        raise ValueError("alignment tip labels do not match the tree tips")
    lengths = {len(sequence) for sequence in alignment.values()}
    if len(lengths) != 1:
        raise ValueError("all sequences must have the same length")
    return lengths.pop()


def site_log_likelihoods(tree: Tree, alignment: dict, model) -> list[float]:
    """Log-likelihood of each alignment site under the given model."""
    n_sites = _n_sites(tree, alignment)
    labels = [tip.label for tip in tree.tips()]
    return [
        _site_log_likelihood(
            tree, {label: alignment[label][site] for label in labels}, model
        )
        for site in range(n_sites)
    ]


def log_likelihood(tree: Tree, alignment: dict, model) -> float:
    """Total log-likelihood of an alignment: dict of tip label -> sequence."""
    return sum(site_log_likelihoods(tree, alignment, model))
