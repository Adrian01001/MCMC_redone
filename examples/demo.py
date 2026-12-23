"""Run a single chain and a coupled-chain meeting-time experiment."""

import random

from phylotree import Tree, coupled_meeting_times, run_mcmc

LABELS = ["a", "b", "c", "d", "e"]


def make_initial(rng):
    return [Tree.random(LABELS, rng), Tree.random(LABELS, rng)]


def main():
    rng = random.Random(0)
    tree = Tree.random(LABELS, rng)
    print("Starting tree:", tree.newick(with_branch_lengths=True))

    result = run_mcmc(tree, n_steps=10_000, burn=1_000, seed=1)
    print("Acceptance rates:", result.acceptance_rates())
    print("Sampled topologies:", len({t.topology_key() for t in result.samples}))

    coupled = coupled_meeting_times(
        make_initial, n_replicates=100, max_steps=10_000, seed=2
    )
    print("Coupled summary:", coupled.summary())


if __name__ == "__main__":
    main()
