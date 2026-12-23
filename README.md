# MCMC_redone

Markov chain Monte Carlo methods on the space of binary phylogenetic trees,
with a coupled-MCMC template for meeting-time distributions.

## Package layout

- `phylotree/tree.py` — `Tree`/`Node`: rooted binary trees with node ages
  (times before present). Branch lengths are parent age minus child age.
  Provides copying, total branch length, clade-based topology keys, canonical
  string forms and Newick export, plus random tree generation.
- `phylotree/moves.py` — proposals and their log Metropolis-Hastings ratios:
  - `propose_spr`: subtree prune and regraft. A subtree is pruned (its parent
    suppressed) and regrafted onto a uniform branch of the remaining tree,
    with the new node's age uniform on the target branch's age interval.
  - `propose_rescale`: multiplies a non-root internal node's age by
    `exp(delta * U)`, `U` uniform on `(-1, 1)`.
  - Both target a uniform topology prior with independent exponential(`lam`)
    branch length priors; invalid proposals (negative branch lengths) are
    rejected.
- `phylotree/mcmc.py` — `run_mcmc`: picks SPR with probability `spr_prob`
  (node rescaling otherwise) at each step and applies the MH accept/reject.
- `phylotree/coupled.py` — `coupled_meeting_times`: runs replicate pairs (or
  larger sets) of chains fed one shared `Randomness` draw per step, and
  records the first step at which all chains agree. Because node ages are
  continuous, the default `meeting="topology"` test compares rooted
  topologies; `meeting="exact"` additionally requires identical ages.
  Replicates that do not meet by `max_steps` are right-censored (`None`).

## Example

```python
import random
from phylotree import Tree, run_mcmc, coupled_meeting_times

rng = random.Random(0)
tree = Tree.random(["a", "b", "c", "d", "e"], rng)

result = run_mcmc(tree, n_steps=10_000, burn=1_000, lam=1.0, delta=0.5, seed=1)
print(result.acceptance_rates())

def make_initial(rng):
    labels = ["a", "b", "c", "d", "e"]
    return [Tree.random(labels, rng), Tree.random(labels, rng)]

coupled = coupled_meeting_times(make_initial, n_replicates=100, max_steps=10_000, seed=2)
print(coupled.summary())
```

See `examples/demo.py` for a runnable version.

## Tests

```
python3 -m unittest discover -s tests -v
```

The suite checks tree invariants, exact forward/reverse reversibility of both
proposal types (including the SPR age-interval Hastings factor), validity of
sampled states, and the coupled meeting-time template.
