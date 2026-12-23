import itertools
import math
import random
import unittest

from phylotree import JukesCantor, Tree, log_likelihood, site_log_likelihoods
from phylotree.likelihood import BASES
from phylotree.tree import Node


def two_tip_tree(root_age):
    a = Node(age=0.0, label="a")
    b = Node(age=0.0, label="b")
    root = Node(age=root_age, children=[a, b])
    a.parent = root
    b.parent = root
    return Tree(root)


def balanced_four_tip_tree():
    a, b, c, d = (Node(age=0.0, label=x) for x in "abcd")
    left = Node(age=1.0, children=[a, b])
    right = Node(age=2.0, children=[c, d])
    root = Node(age=3.0, children=[left, right])
    for node in (a, b):
        node.parent = left
    for node in (c, d):
        node.parent = right
    left.parent = root
    right.parent = root
    return Tree(root)


def mat_mul(A, B):
    return [
        [sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)]
        for i in range(4)
    ]


def mat_exp(M):
    """Matrix exponential by scaling and squaring with a Taylor series."""
    norm = max(sum(abs(x) for x in row) for row in M)
    s = max(0, math.ceil(math.log2(norm / 0.5))) if norm > 0.5 else 0
    A = [[x / 2**s for x in row] for row in M]
    result = [[float(i == j) for j in range(4)] for i in range(4)]
    term = [row[:] for row in result]
    for n in range(1, 40):
        term = [[x / n for x in row] for row in mat_mul(term, A)]
        result = [[result[i][j] + term[i][j] for j in range(4)] for i in range(4)]
    for _ in range(s):
        result = mat_mul(result, result)
    return result


def brute_force_log_likelihood(tree, states, model):
    """Likelihood by explicit summation over all internal node states."""
    internal = tree.internal_nodes()
    branch_P = {
        node: model.transition(node.parent.age - node.age)
        for node in tree.nodes()
        if node.parent is not None
    }
    total = 0.0
    for values in itertools.product(range(4), repeat=len(internal)):
        assignment = dict(zip(internal, values))

        def state_of(node):
            if node.is_tip:
                return BASES.index(states[node.label])
            return assignment[node]

        probability = model.pi[assignment[tree.root]]
        for node, P in branch_P.items():
            probability *= P[state_of(node.parent)][state_of(node)]
        total += probability
    return math.log(total) if total > 0.0 else -math.inf


class JukesCantorTest(unittest.TestCase):
    def test_transition_matches_matrix_exponential(self):
        rate = 0.7
        model = JukesCantor(rate)
        Q = [
            [rate if i != j else -3.0 * rate for j in range(4)]
            for i in range(4)
        ]
        for t in (0.0, 0.1, 1.0, 5.0):
            expected = mat_exp([[Q[i][j] * t for j in range(4)] for i in range(4)])
            actual = model.transition(t)
            for i in range(4):
                for j in range(4):
                    self.assertAlmostEqual(actual[i][j], expected[i][j], places=9)
                self.assertAlmostEqual(sum(actual[i]), 1.0, places=12)


class PruningTest(unittest.TestCase):
    def test_zero_branch_lengths(self):
        tree = two_tip_tree(root_age=0.0)
        model = JukesCantor(rate=1.0)
        same = log_likelihood(tree, {"a": "A", "b": "A"}, model)
        self.assertAlmostEqual(same, math.log(0.25), places=12)
        different = log_likelihood(tree, {"a": "A", "b": "C"}, model)
        self.assertEqual(different, -math.inf)

    def test_pruning_matches_brute_force(self):
        tree = balanced_four_tip_tree()
        model = JukesCantor(rate=0.7)
        for states in (
            {"a": "A", "b": "C", "c": "G", "d": "T"},
            {"a": "A", "b": "A", "c": "C", "d": "G"},
            {"a": "T", "b": "T", "c": "T", "d": "T"},
        ):
            expected = brute_force_log_likelihood(tree, states, model)
            actual = log_likelihood(tree, states, model)
            self.assertAlmostEqual(actual, expected, places=9)

    def test_missing_and_ambiguous_states(self):
        tree = balanced_four_tip_tree()
        model = JukesCantor(rate=1.0)
        alignment = {"a": "-N.?", "b": "--??", "c": "....", "d": "NNNN"}
        self.assertAlmostEqual(log_likelihood(tree, alignment, model), 0.0, places=12)
        ambiguous = log_likelihood(tree, {"a": "R", "b": "A", "c": "A", "d": "A"}, model)
        explicit = log_likelihood(tree, {"a": "A", "b": "A", "c": "A", "d": "A"}, model)
        self.assertTrue(math.isfinite(ambiguous))
        self.assertGreater(ambiguous, explicit)

    def test_multisite_is_sum_of_sites(self):
        tree = balanced_four_tip_tree()
        model = JukesCantor(rate=0.5)
        alignment = {"a": "AC", "b": "AG", "c": "GT", "d": "AA"}
        sites = site_log_likelihoods(tree, alignment, model)
        self.assertEqual(len(sites), 2)
        self.assertAlmostEqual(log_likelihood(tree, alignment, model), sum(sites), places=12)

    def test_scaling_prevents_underflow(self):
        rng = random.Random(17)
        labels = [f"t{i}" for i in range(200)]
        tree = Tree.random(labels, rng)
        alignment = {
            label: "".join(rng.choice(BASES) for _ in range(3)) for label in labels
        }
        model = JukesCantor(rate=1.0)
        for value in site_log_likelihoods(tree, alignment, model):
            self.assertTrue(math.isfinite(value))
        self.assertTrue(math.isfinite(log_likelihood(tree, alignment, model)))

    def test_validation(self):
        tree = balanced_four_tip_tree()
        model = JukesCantor()
        with self.assertRaises(ValueError):
            log_likelihood(tree, {"a": "A", "b": "A", "c": "A"}, model)
        with self.assertRaises(ValueError):
            log_likelihood(
                tree, {"a": "AA", "b": "A", "c": "A", "d": "A"}, model
            )
        with self.assertRaises(ValueError):
            log_likelihood(tree, {"a": "X", "b": "A", "c": "A", "d": "A"}, model)


if __name__ == "__main__":
    unittest.main()
