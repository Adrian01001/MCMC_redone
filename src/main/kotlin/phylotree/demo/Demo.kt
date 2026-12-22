package phylotree.demo

import kotlin.random.Random
import phylotree.Tree
import phylotree.coupledMeetingTimes
import phylotree.runMcmc

private val labels = listOf("a", "b", "c", "d", "e")

private fun makeInitial(rng: Random): List<Tree> =
    listOf(Tree.random(labels, rng), Tree.random(labels, rng))

fun main() {
    val rng = Random(0)
    val tree = Tree.random(labels, rng)
    println("Starting tree: ${tree.newick(withBranchLengths = true)}")

    val result = runMcmc(tree, nSteps = 10_000, burn = 1_000, seed = 1)
    println("Acceptance rates: ${result.acceptanceRates()}")
    println("Sampled topologies: ${result.samples.map { it.topologyKey() }.toSet().size}")

    val coupled = coupledMeetingTimes(::makeInitial, nReplicates = 100, maxSteps = 10_000, seed = 2)
    println("Coupled summary: ${coupled.summary()}")
}
