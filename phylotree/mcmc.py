"""Metropolis-Hastings MCMC on the space of binary phylogenetic trees.

At each step one of the two moves in :mod:`phylotree.moves` is chosen (SPR
with probability ``spr_prob``, node age rescaling otherwise) and accepted or
rejected with the Metropolis-Hastings ratio derived there, targeting a uniform
topology prior with independent exponential(``lam``) branch length priors.
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass

from .moves import Proposal, Randomness, draw_randomness, propose_rescale, propose_spr
from .tree import Tree


@dataclass
class ChainResult:
    samples: list[Tree]
    accept_counts: dict
    proposal_counts: dict

    def acceptance_rates(self) -> dict:
        return {
            kind: self.accept_counts[kind] / self.proposal_counts[kind]
            if self.proposal_counts[kind]
            else 0.0
            for kind in self.proposal_counts
        }


def propose(tree: Tree, rand: Randomness, lam: float, delta: float, spr_prob: float) -> Proposal:
    if rand.move < spr_prob:
        return propose_spr(tree, rand, lam)
    return propose_rescale(tree, rand, lam, delta)


def accept(proposal: Proposal, rand: Randomness) -> bool:
    return math.log(rand.accept) <= proposal.log_ratio


def mcmc_step(
    tree: Tree, rand: Randomness, lam: float, delta: float, spr_prob: float
) -> tuple:
    proposal = propose(tree, rand, lam, delta, spr_prob)
    if accept(proposal, rand):
        return proposal.tree, proposal.kind, True
    return tree, proposal.kind, False


def run_mcmc(
    tree: Tree,
    n_steps: int,
    lam: float = 1.0,
    delta: float = 0.5,
    spr_prob: float = 0.5,
    burn: int = 0,
    thin: int = 1,
    seed: int | None = None,
) -> ChainResult:
    rng = random.Random(seed)
    current = tree
    samples = []
    accept_counts = {"spr": 0, "rescale": 0}
    proposal_counts = {"spr": 0, "rescale": 0}
    for step in range(n_steps):
        current, kind, was_accepted = mcmc_step(current, draw_randomness(rng), lam, delta, spr_prob)
        proposal_counts[kind] += 1
        accept_counts[kind] += int(was_accepted)
        if step >= burn and (step - burn) % thin == 0:
            samples.append(current.copy())
    return ChainResult(samples, accept_counts, proposal_counts)
