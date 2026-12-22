# MCMC_redone

Markov chain Monte Carlo methods on the space of binary phylogenetic trees.

## Contents

- `phylotree/` — Python package:
  - `tree.py` — binary phylogenetic tree data structure
  - `moves.py` — SPR (subtree prune and regraft) and node age rescaling moves
  - `mcmc.py` — Metropolis-Hastings sampler with a uniform topology prior and
    exponential branch length priors
  - `coupled.py` — coupled MCMC template for computing meeting times of
    coupled chains

## Status

Under construction — see the pull request for the current implementation.
