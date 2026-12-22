// Coupled MCMC template for meeting times on the tree space.
//
// Each replicate runs several chains from different starting trees. Every step
// draws a single [Randomness] value that is fed to all chains, so they see the
// same move type, the same indexed prune/regraft/node choices (mapped through
// each chain's own state) and the same acceptance uniform. Each chain still
// applies its own Metropolis-Hastings ratio, which makes this a valid coupling
// of the individual kernels.
//
// The meeting time of a replicate is the first step at which all chains agree,
// under one of two tests:
//
// topology: all chains share the same rooted topology (set of clades). This is
// the practical choice: node ages are continuous, so exact state meetings have
// probability zero.
//
// exact: all chains share topology and every node age. Once chains meet exactly
// and thereafter receive identical randomness they would remain identical, but
// with continuous age proposals exact meetings essentially never occur; use
// this only with discretised ages.
//
// Repeating replicates gives an empirical distribution of meeting times. A
// replicate that has not met by maxSteps is right-censored and reported as
// null.

package phylotree

import kotlin.random.Random

data class CoupledSummary(
    val replicates: Int,
    val met: Int,
    val censored: Int,
    val mean: Double?,
    val median: Int?,
    val max: Int?,
)

data class CoupledResult(val meetingTimes: List<Int?>) {
    fun completed(): List<Int> = meetingTimes.filterNotNull()

    fun summary(): CoupledSummary {
        val done = completed()
        val ordered = done.sorted()
        return CoupledSummary(
            replicates = meetingTimes.size,
            met = done.size,
            censored = meetingTimes.size - done.size,
            mean = if (done.isEmpty()) null else done.average(),
            median = if (ordered.isEmpty()) null else ordered[ordered.size / 2],
            max = ordered.lastOrNull(),
        )
    }
}

private fun meetingKey(tree: Tree, how: String): Any = when (how) {
    "topology" -> tree.topologyKey()
    "exact" -> tree.canonical(withAges = true)
    else -> throw IllegalArgumentException("unknown meeting test: $how")
}

fun coupledMeetingTimes(
    initialTrees: List<Tree>,
    nReplicates: Int = 100,
    maxSteps: Int = 10_000,
    lam: Double = 1.0,
    delta: Double = 0.5,
    sprProb: Double = 0.5,
    meeting: String = "topology",
    seed: Long? = null,
): CoupledResult =
    coupledMeetingTimes({ initialTrees }, nReplicates, maxSteps, lam, delta, sprProb, meeting, seed)

fun coupledMeetingTimes(
    makeInitial: (Random) -> List<Tree>,
    nReplicates: Int = 100,
    maxSteps: Int = 10_000,
    lam: Double = 1.0,
    delta: Double = 0.5,
    sprProb: Double = 0.5,
    meeting: String = "topology",
    seed: Long? = null,
): CoupledResult {
    val rng = seed?.let { Random(it) } ?: Random.Default
    val times = mutableListOf<Int?>()
    repeat(nReplicates) {
        val chains = makeInitial(rng).map { it.copy() }.toMutableList()
        var met: Int? = null
        for (step in 1..maxSteps) {
            val rand = drawRandomness(rng)
            for (i in chains.indices) {
                chains[i] = mcmcStep(chains[i], rand, lam, delta, sprProb).first
            }
            val keys = chains.map { meetingKey(it, meeting) }
            if (keys.all { it == keys[0] }) {
                met = step
                break
            }
        }
        times.add(met)
    }
    return CoupledResult(times)
}
