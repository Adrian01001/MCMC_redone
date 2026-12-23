"""Coupled MCMC template for meeting times on the tree space.

Each replicate runs several chains from different starting trees. Every step
draws a single :class:`~phylotree.moves.Randomness` value that is fed to all
chains, so they see the same move type, the same indexed prune/regraft/node
choices (mapped through each chain's own state) and the same acceptance
uniform. Each chain still applies its own Metropolis-Hastings ratio, which
makes this a valid coupling of the individual kernels.

The meeting time of a replicate is the first step at which all chains agree,
under one of two tests:

``topology``
    All chains share the same rooted topology (set of clades). This is the
    practical choice: node ages are continuous, so exact state meetings have
    probability zero.
``exact``
    All chains share topology and every node age. Once chains meet exactly
    and thereafter receive identical randomness they would remain identical,
    but with continuous age proposals exact meetings essentially never
    occur; use this only with discretised ages.

Repeating replicates gives an empirical distribution of meeting times. A
replicate that has not met by ``max_steps`` is right-censored and reported
as ``None``.
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from typing import Callable, Optional

from .mcmc import mcmc_step
from .moves import draw_randomness
from .tree import Tree


@dataclass
class CoupledResult:
    meeting_times: list[Optional[int]]

    def completed(self) -> list[int]:
        return [t for t in self.meeting_times if t is not None]

    def summary(self) -> dict:
        done = self.completed()
        out = {
            "replicates": len(self.meeting_times),
            "met": len(done),
            "censored": len(self.meeting_times) - len(done),
        }
        if done:
            ordered = sorted(done)
            out["mean"] = sum(done) / len(done)
            out["median"] = ordered[len(ordered) // 2]
            out["max"] = ordered[-1]
        return out


def _meeting_key(tree: Tree, how: str):
    if how == "topology":
        return tree.topology_key()
    if how == "exact":
        return tree.canonical(with_ages=True)
    raise ValueError(f"unknown meeting test: {how}")


def coupled_meeting_times(
    initial_trees: list[Tree] | Callable[[random.Random], list[Tree]],
    n_replicates: int = 100,
    max_steps: int = 10_000,
    lam: float = 1.0,
    delta: float = 0.5,
    spr_prob: float = 0.5,
    meeting: str = "topology",
    seed: int | None = None,
) -> CoupledResult:
    rng = random.Random(seed)
    times: list[Optional[int]] = []
    for _ in range(n_replicates):
        if callable(initial_trees):
            chains = [t.copy() for t in initial_trees(rng)]
        else:
            chains = [t.copy() for t in initial_trees]
        met = None
        for step in range(1, max_steps + 1):
            rand = draw_randomness(rng)
            for i, chain in enumerate(chains):
                chains[i], _, _ = mcmc_step(chain, rand, lam, delta, spr_prob)
            keys = [_meeting_key(chain, meeting) for chain in chains]
            if all(key == keys[0] for key in keys):
                met = step
                break
        times.append(met)
    return CoupledResult(times)
