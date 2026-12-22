// Metropolis-Hastings MCMC on the space of binary phylogenetic trees.
//
// At each step one of the two moves in Moves.kt is chosen (SPR with probability
// sprProb, node age rescaling otherwise) and accepted or rejected with the
// Metropolis-Hastings ratio derived there, targeting a uniform topology prior
// with independent exponential(lam) branch length priors.

package phylotree

import kotlin.math.ln
import kotlin.random.Random

data class ChainResult(
    val samples: List<Tree>,
    val acceptCounts: Map<String, Int>,
    val proposalCounts: Map<String, Int>,
) {
    fun acceptanceRates(): Map<String, Double> =
        proposalCounts.mapValues { (kind, n) ->
            if (n == 0) 0.0 else acceptCounts.getValue(kind).toDouble() / n
        }
}

fun propose(
    tree: Tree,
    rand: Randomness,
    lam: Double,
    delta: Double,
    sprProb: Double,
): Proposal =
    if (rand.move < sprProb) proposeSpr(tree, rand, lam)
    else proposeRescale(tree, rand, lam, delta)

fun accept(proposal: Proposal, rand: Randomness): Boolean =
    ln(rand.accept) <= proposal.logRatio

fun mcmcStep(
    tree: Tree,
    rand: Randomness,
    lam: Double,
    delta: Double,
    sprProb: Double,
): Triple<Tree, String, Boolean> {
    val proposal = propose(tree, rand, lam, delta, sprProb)
    return if (accept(proposal, rand)) {
        Triple(proposal.tree, proposal.kind, true)
    } else {
        Triple(tree, proposal.kind, false)
    }
}

fun runMcmc(
    tree: Tree,
    nSteps: Int,
    lam: Double = 1.0,
    delta: Double = 0.5,
    sprProb: Double = 0.5,
    burn: Int = 0,
    thin: Int = 1,
    seed: Long? = null,
): ChainResult {
    val rng = seed?.let { Random(it) } ?: Random.Default
    var current = tree
    val samples = mutableListOf<Tree>()
    val acceptCounts = mutableMapOf("spr" to 0, "rescale" to 0)
    val proposalCounts = mutableMapOf("spr" to 0, "rescale" to 0)
    for (step in 0 until nSteps) {
        val (next, kind, wasAccepted) = mcmcStep(current, drawRandomness(rng), lam, delta, sprProb)
        current = next
        proposalCounts[kind] = proposalCounts.getValue(kind) + 1
        if (wasAccepted) acceptCounts[kind] = acceptCounts.getValue(kind) + 1
        if (step >= burn && (step - burn) % thin == 0) samples.add(current.copy())
    }
    return ChainResult(samples, acceptCounts, proposalCounts)
}
