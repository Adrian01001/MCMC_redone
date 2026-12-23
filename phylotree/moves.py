"""SPR and node age rescaling proposals with Metropolis-Hastings ratios.

Both proposal types consume a :class:`Randomness` value. Drawing one shared
``Randomness`` per step and feeding it to several chains is what couples them
in :mod:`phylotree.coupled`.

The target distribution has a uniform prior over rooted binary topologies and
independent exponential(prior rate ``lam``) priors on branch lengths, so the
prior ratio of two states is ``exp(-lam * (L1 - L0))`` with ``L`` the total
tree length.

SPR move
    A subtree rooted at a non-root node whose parent is not the root is
    pruned (its parent is suppressed), and it is regrafted onto a uniformly
    chosen branch of the remaining tree. The age of the new internal node is
    drawn uniformly from the target branch's age interval. Prune choice and
    regraft target counts are identical for the forward and reverse moves,
    so they cancel in the Hastings ratio; what remains is the prior ratio
    times the ratio of the forward and reverse age-interval lengths.

Node age rescaling
    The age ``a`` of a non-root internal node is multiplied by
    ``exp(delta * U)`` with ``U`` uniform on ``(-1, 1)``. The proposal density
    is ``1 / (2 * delta * a)`` in age space, giving the Hastings factor
    ``a_new / a``. Proposals violating the age ordering constraints have
    prior zero and are rejected.
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass

from .tree import Node, Tree


@dataclass
class Randomness:
    """One step's worth of uniform draws, shared across coupled chains."""

    move: float
    prune: float
    regraft: float
    node: float
    log_step: float
    interval: float
    accept: float


def draw_randomness(rng: random.Random) -> Randomness:
    return Randomness(
        move=rng.random(),
        prune=rng.random(),
        regraft=rng.random(),
        node=rng.random(),
        log_step=rng.random(),
        interval=rng.random(),
        accept=1.0 - rng.random(),
    )


@dataclass
class Proposal:
    """A proposed state and its log Metropolis-Hastings ratio.

    ``log_ratio`` is the log of ``prior ratio * proposal ratio``; it is
    ``-inf`` when the proposal is outside the support of the prior.
    ``tree`` is the current tree unchanged when the proposal is invalid.
    """

    tree: Tree
    log_ratio: float
    kind: str


def _pick(u: float, n: int) -> int:
    return min(int(u * n), n - 1)


def propose_spr(tree: Tree, rand: Randomness, lam: float) -> Proposal:
    work = tree.copy()
    root = work.root
    eligible = [
        node
        for node in work.nodes()
        if node is not root and node.parent is not root
    ]
    if not eligible:
        return Proposal(tree=tree, log_ratio=-math.inf, kind="spr")
    subtree = eligible[_pick(rand.prune, len(eligible))]
    parent = subtree.parent
    sibling = parent.children[0] if parent.children[1] is subtree else parent.children[1]
    grandparent = parent.parent

    parent.children.remove(subtree)
    grandparent.children[grandparent.children.index(parent)] = sibling
    sibling.parent = grandparent
    subtree.parent = None

    edges = [
        (node, child) for node in work.nodes() for child in node.children
    ]
    target_parent, target_child = edges[_pick(rand.regraft, len(edges))]
    forward_interval = target_parent.age - target_child.age
    new_node = Node(
        age=target_child.age + rand.interval * forward_interval,
        children=[subtree, target_child],
    )
    if new_node.age <= subtree.age:
        return Proposal(tree=tree, log_ratio=-math.inf, kind="spr")
    target_parent.children[target_parent.children.index(target_child)] = new_node
    new_node.parent = target_parent
    target_child.parent = new_node
    subtree.parent = new_node

    reverse_interval = grandparent.age - sibling.age
    length_change = work.total_length() - tree.total_length()
    log_ratio = (
        -lam * length_change
        + math.log(forward_interval)
        - math.log(reverse_interval)
    )
    return Proposal(tree=work, log_ratio=log_ratio, kind="spr")


def propose_rescale(
    tree: Tree, rand: Randomness, lam: float, delta: float
) -> Proposal:
    eligible = [
        node
        for node in tree.internal_nodes()
        if node is not tree.root
    ]
    if not eligible:
        return Proposal(tree=tree, log_ratio=-math.inf, kind="rescale")
    node = eligible[_pick(rand.node, len(eligible))]
    old_age = node.age
    new_age = math.exp(
        math.log(old_age) + delta * (2.0 * rand.log_step - 1.0)
    )
    if new_age >= node.parent.age or new_age <= max(
        child.age for child in node.children
    ):
        return Proposal(tree=tree, log_ratio=-math.inf, kind="rescale")

    work = tree.copy()
    copy_node = work.nodes()[tree.nodes().index(node)]
    copy_node.age = new_age
    length_change = work.total_length() - tree.total_length()
    log_ratio = -lam * length_change + math.log(new_age) - math.log(old_age)
    return Proposal(tree=work, log_ratio=log_ratio, kind="rescale")
