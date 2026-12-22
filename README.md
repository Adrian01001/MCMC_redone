# MCMC_redone

Markov chain Monte Carlo methods on the space of binary phylogenetic trees,
with a coupled-MCMC template for meeting-time distributions. Implemented in
Kotlin (JVM 17) as a Gradle project.

## Layout

- `src/main/kotlin/phylotree/Tree.kt` — `Tree`/`Node`: rooted binary trees with
  node ages (times before present). Branch lengths are parent age minus child
  age. Provides copying, total branch length, clade-based topology keys,
  canonical string forms, Newick export, and random tree generation.
- `src/main/kotlin/phylotree/Moves.kt` — proposals and their log
  Metropolis-Hastings ratios:
  - `proposeSpr`: subtree prune and regraft. A subtree is pruned (its parent
    suppressed) and regrafted onto a uniform branch of the remaining tree,
    with the new node's age uniform on the target branch's age interval.
  - `proposeRescale`: multiplies a non-root internal node's age by
    `exp(delta * U)`, `U` uniform on `(-1, 1)`.
  - Both target a uniform topology prior with independent exponential(`lam`)
    branch length priors; invalid proposals (negative branch lengths) are
    rejected.
- `src/main/kotlin/phylotree/Mcmc.kt` — `runMcmc`: picks SPR with probability
  `sprProb` (node rescaling otherwise) at each step and applies the MH
  accept/reject, with burn-in/thinning and acceptance diagnostics.
- `src/main/kotlin/phylotree/Coupled.kt` — `coupledMeetingTimes`: runs
  replicate chains fed one shared `Randomness` draw per step and records the
  first step at which all chains agree. Because node ages are continuous, the
  default `meeting = "topology"` test compares rooted topologies;
  `meeting = "exact"` additionally requires identical ages. Replicates that do
  not meet by `maxSteps` are right-censored (`null`).
- `src/main/kotlin/phylotree/demo/Demo.kt` — runnable demo (`./gradlew runDemo`).
- `src/test/kotlin/phylotree/` — JUnit 5 suite.

## Example

```kotlin
import kotlin.random.Random
import phylotree.Tree
import phylotree.coupledMeetingTimes
import phylotree.runMcmc

val rng = Random(0)
val tree = Tree.random(listOf("a", "b", "c", "d", "e"), rng)

val result = runMcmc(tree, nSteps = 10_000, burn = 1_000, lam = 1.0, delta = 0.5, seed = 1)
println(result.acceptanceRates())

val coupled = coupledMeetingTimes(
    makeInitial = { r ->
        listOf(
            Tree.random(listOf("a", "b", "c", "d", "e"), r),
            Tree.random(listOf("a", "b", "c", "d", "e"), r),
        )
    },
    nReplicates = 100,
    maxSteps = 10_000,
    seed = 2,
)
println(coupled.summary())
```

## Build and test

Requires JDK 17+. The Gradle wrapper is checked in.

```
./gradlew test       # run the test suite
./gradlew runDemo    # single chain + coupled meeting-time demo
```

The suite checks tree invariants, exact forward/reverse reversibility of both
proposal types (the SPR test covers the age-interval Hastings factor), validity
of sampled states, and the coupled meeting-time template. The demo samples all
105 rooted binary topologies on 5 tips and meets in 100/100 coupled replicates.
