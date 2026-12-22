import math
import random
import unittest

from phylotree import (
    Tree,
    coupled_meeting_times,
    draw_randomness,
    propose_rescale,
    propose_spr,
    run_mcmc,
)
from phylotree.moves import Randomness
from phylotree.tree import Node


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


def rand_with(**overrides):
    values = dict(
        move=0.0,
        prune=0.5,
        regraft=0.5,
        node=0.5,
        log_step=0.5,
        interval=0.5,
        accept=0.5,
    )
    values.update(overrides)
    return Randomness(**values)


def eligible_prune_nodes(tree):
    return [
        n for n in tree.nodes() if n is not tree.root and n.parent is not tree.root
    ]


def prune_copy(tree, subtree_index):
    """Copy tree and prune the eligible subtree at the given index.

    Returns the copy, the suppressed parent, the sibling and the grandparent
    (all in original-tree coordinates) plus the edges of the pruned copy.
    """
    work = tree.copy()
    nodes = tree.nodes()
    work_nodes = work.nodes()
    eligible = eligible_prune_nodes(tree)
    subtree = eligible[subtree_index]
    sub_w = work_nodes[nodes.index(subtree)]
    parent = subtree.parent
    sibling = parent.children[0] if parent.children[1] is subtree else parent.children[1]
    grandparent = parent.parent
    parent_w = work_nodes[nodes.index(parent)]
    sibling_w = work_nodes[nodes.index(sibling)]
    grandparent_w = work_nodes[nodes.index(grandparent)]
    parent_w.children.remove(sub_w)
    grandparent_w.children[grandparent_w.children.index(parent_w)] = sibling_w
    sub_w.parent = None
    edges = [(n, c) for n in work.nodes() for c in n.children]
    return work, edges, parent, sibling, grandparent


class TreeTest(unittest.TestCase):
    def test_total_length(self):
        tree = balanced_four_tip_tree()
        self.assertAlmostEqual(tree.total_length(), 9.0)
        self.assertTrue(tree.is_valid())

    def test_copy_is_independent(self):
        tree = balanced_four_tip_tree()
        clone = tree.copy()
        self.assertEqual(clone.canonical(), tree.canonical())
        self.assertEqual(clone.topology_key(), tree.topology_key())
        clone.root.age = 10.0
        self.assertEqual(tree.root.age, 3.0)

    def test_child_order_does_not_matter(self):
        tree = balanced_four_tip_tree()
        swapped = tree.copy()
        swapped.root.children.reverse()
        self.assertEqual(swapped.topology_key(), tree.topology_key())
        self.assertEqual(swapped.canonical(), tree.canonical())

    def test_random_tree_is_binary_and_valid(self):
        rng = random.Random(7)
        tree = Tree.random([f"t{i}" for i in range(6)], rng)
        self.assertTrue(tree.is_valid())
        self.assertEqual(len(tree.nodes()), 11)
        self.assertEqual(len(tree.tips()), 6)
        for node in tree.internal_nodes():
            self.assertEqual(len(node.children), 2)


class SprTest(unittest.TestCase):
    def test_revert_move_recovers_state_with_zero_ratio(self):
        tree = balanced_four_tip_tree()
        eligible = eligible_prune_nodes(tree)
        index = 0
        _, edges, parent, sibling, grandparent = prune_copy(tree, index)
        target = next(
            k
            for k, (u, v) in enumerate(edges)
            if u.age == grandparent.age and v.age == sibling.age
        )
        interval = (parent.age - sibling.age) / (grandparent.age - sibling.age)
        rand = rand_with(
            prune=(index + 0.5) / len(eligible),
            regraft=(target + 0.5) / len(edges),
            interval=interval,
        )
        proposal = propose_spr(tree, rand, lam=1.0)
        self.assertTrue(math.isfinite(proposal.log_ratio))
        self.assertAlmostEqual(proposal.log_ratio, 0.0)
        self.assertEqual(proposal.tree.canonical(), tree.canonical())
        self.assertEqual(proposal.tree.topology_key(), tree.topology_key())

    def test_general_move_reverse_has_negated_ratio(self):
        rng = random.Random(23)
        tree = Tree.random(["a", "b", "c", "d", "e"], rng)
        lam = 0.7
        eligible = eligible_prune_nodes(tree)
        forward = None
        for index in range(len(eligible)):
            _, edges, parent, sibling, grandparent = prune_copy(tree, index)
            for target in range(len(edges)):
                if (
                    edges[target][0].age == grandparent.age
                    and edges[target][1].age == sibling.age
                ):
                    continue
                rand = rand_with(
                    prune=(index + 0.5) / len(eligible),
                    regraft=(target + 0.5) / len(edges),
                    interval=0.5,
                )
                candidate = propose_spr(tree, rand, lam)
                if math.isfinite(candidate.log_ratio):
                    forward = candidate
                    break
            if forward is not None:
                break
        self.assertIsNotNone(forward)

        subtree = eligible[index]
        subtree_clade = tree.clade(subtree)
        sibling_clade = tree.clade(sibling)
        new_tree = forward.tree
        eligible_new = eligible_prune_nodes(new_tree)
        index_new = next(
            j for j, n in enumerate(eligible_new) if new_tree.clade(n) == subtree_clade
        )
        work, edges_new, _, _, _ = prune_copy(new_tree, index_new)
        target_new = next(
            k for k, (u, v) in enumerate(edges_new) if work.clade(v) == sibling_clade
        )
        interval = (parent.age - sibling.age) / (grandparent.age - sibling.age)
        reverse_rand = rand_with(
            prune=(index_new + 0.5) / len(eligible_new),
            regraft=(target_new + 0.5) / len(edges_new),
            interval=interval,
        )
        reverse = propose_spr(new_tree, reverse_rand, lam)
        self.assertTrue(math.isfinite(reverse.log_ratio))
        self.assertAlmostEqual(reverse.log_ratio, -forward.log_ratio, places=9)
        self.assertEqual(reverse.tree.topology_key(), tree.topology_key())
        self.assertAlmostEqual(
            reverse.tree.total_length(), tree.total_length(), places=9
        )

    def test_proposals_are_valid_or_rejected(self):
        rng = random.Random(11)
        for _ in range(200):
            tree = Tree.random(["a", "b", "c", "d", "e"], rng)
            proposal = propose_spr(tree, draw_randomness(rng), lam=1.0)
            if math.isfinite(proposal.log_ratio):
                self.assertTrue(proposal.tree.is_valid())
                self.assertEqual(len(proposal.tree.tips()), 5)
            else:
                self.assertIs(proposal.tree, tree)


class RescaleTest(unittest.TestCase):
    def test_reverse_proposal_recovers_state(self):
        tree = balanced_four_tip_tree()
        eligible = [n for n in tree.internal_nodes() if n is not tree.root]
        index = 0
        delta = 0.1
        u = 0.6
        rand = rand_with(node=(index + 0.5) / len(eligible), log_step=u)
        forward = propose_rescale(tree, rand, lam=1.0, delta=delta)
        self.assertTrue(math.isfinite(forward.log_ratio))

        reverse_rand = rand_with(node=(index + 0.5) / len(eligible), log_step=1.0 - u)
        reverse = propose_rescale(forward.tree, reverse_rand, lam=1.0, delta=delta)
        self.assertAlmostEqual(
            reverse.tree.total_length(), tree.total_length(), places=9
        )
        self.assertAlmostEqual(reverse.log_ratio, -forward.log_ratio, places=9)

    def test_out_of_bounds_proposal_is_rejected(self):
        tree = balanced_four_tip_tree()
        rand = rand_with(node=0.0, log_step=1.0)
        proposal = propose_rescale(tree, rand, lam=1.0, delta=100.0)
        self.assertEqual(proposal.log_ratio, -math.inf)
        self.assertIs(proposal.tree, tree)


class MCMCTest(unittest.TestCase):
    def test_run(self):
        rng = random.Random(3)
        tree = Tree.random(["a", "b", "c", "d", "e"], rng)
        result = run_mcmc(tree, n_steps=2000, burn=500, seed=5)
        self.assertEqual(len(result.samples), 1500)
        self.assertEqual(sum(result.proposal_counts.values()), 2000)
        for sample in result.samples:
            self.assertTrue(sample.is_valid())
        for rate in result.acceptance_rates().values():
            self.assertGreater(rate, 0.0)
            self.assertLess(rate, 1.0)


class CoupledTest(unittest.TestCase):
    def test_identical_starts_meet_at_step_one(self):
        tree = balanced_four_tip_tree()
        initial = [tree.copy(), tree.copy(), tree.copy()]
        for meeting in ("topology", "exact"):
            result = coupled_meeting_times(
                initial, n_replicates=5, max_steps=100, meeting=meeting, seed=1
            )
            self.assertEqual(result.meeting_times, [1] * 5)

    def test_random_starts_produce_meeting_time_distribution(self):
        def make_initial(rng):
            return [
                Tree.random(["a", "b", "c", "d"], rng),
                Tree.random(["a", "b", "c", "d"], rng),
            ]

        result = coupled_meeting_times(
            make_initial, n_replicates=20, max_steps=5000, seed=2
        )
        self.assertEqual(len(result.meeting_times), 20)
        for t in result.completed():
            self.assertGreaterEqual(t, 1)
            self.assertLessEqual(t, 5000)
        summary = result.summary()
        self.assertEqual(summary["replicates"], 20)
        self.assertEqual(summary["met"] + summary["censored"], 20)


if __name__ == "__main__":
    unittest.main()
