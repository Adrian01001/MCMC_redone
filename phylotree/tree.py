"""Binary phylogenetic tree data structure.

Trees are rooted and binary: the root and every other internal node have
exactly two children. Node ages are times before present, so tips have age
zero and a node's parent is always older than the node itself. The length of
the branch above a node is ``parent.age - node.age``; the root has no branch
above it.
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field
from typing import Optional


@dataclass(eq=False)
class Node:
    age: float
    label: Optional[str] = None
    children: list["Node"] = field(default_factory=list)
    parent: Optional["Node"] = None

    @property
    def is_tip(self) -> bool:
        return not self.children


class Tree:
    def __init__(self, root: Node):
        self.root = root

    @classmethod
    def random(cls, labels: list[str], rng: random.Random) -> "Tree":
        """Random binary topology with random valid node ages."""
        clusters = [Node(age=0.0, label=label) for label in labels]
        while len(clusters) > 1:
            i, j = sorted(rng.sample(range(len(clusters)), 2))
            first, second = clusters[i], clusters[j]
            age = max(first.age, second.age) + rng.expovariate(1.0) + 1e-3
            parent = Node(age=age, children=[first, second])
            first.parent = parent
            second.parent = parent
            clusters = [
                c for k, c in enumerate(clusters) if k not in (i, j)
            ] + [parent]
        return cls(clusters[0])

    def copy(self) -> "Tree":
        def rec(node: Node, parent: Optional[Node]) -> Node:
            clone = Node(age=node.age, label=node.label, parent=parent)
            clone.children = [rec(child, clone) for child in node.children]
            return clone

        return Tree(rec(self.root, None))

    def nodes(self) -> list[Node]:
        order = []

        def rec(node: Node) -> None:
            order.append(node)
            for child in node.children:
                rec(child)

        rec(self.root)
        return order

    def tips(self) -> list[Node]:
        return [node for node in self.nodes() if node.is_tip]

    def internal_nodes(self) -> list[Node]:
        return [node for node in self.nodes() if not node.is_tip]

    def total_length(self) -> float:
        """Sum of all branch lengths."""
        return sum(
            node.parent.age - node.age
            for node in self.nodes()
            if node.parent is not None
        )

    def is_valid(self) -> bool:
        """True if every branch length is strictly positive."""
        return all(
            node.parent.age > node.age
            for node in self.nodes()
            if node.parent is not None
        )

    def clade(self, node: Node) -> frozenset:
        if node.is_tip:
            return frozenset({node.label})
        labels = set()
        for child in node.children:
            labels |= self.clade(child)
        return frozenset(labels)

    def topology_key(self) -> frozenset:
        """Hashable identifier of the rooted topology (set of clades)."""
        return frozenset(self.clade(node) for node in self.internal_nodes())

    def canonical(self, with_ages: bool = True) -> str:
        """Canonical string representation, independent of child ordering."""

        def rec(node: Node) -> str:
            if node.is_tip:
                out = str(node.label)
            else:
                out = "(" + ",".join(sorted(rec(c) for c in node.children)) + ")"
            if with_ages:
                out += "@" + repr(node.age)
            return out

        return rec(self.root)

    def newick(self, with_branch_lengths: bool = False) -> str:
        def rec(node: Node) -> str:
            if node.is_tip:
                out = str(node.label)
            else:
                out = "(" + ",".join(rec(c) for c in node.children) + ")"
            if with_branch_lengths and node.parent is not None:
                out += ":" + repr(node.parent.age - node.age)
            return out

        return rec(self.root) + ";"
