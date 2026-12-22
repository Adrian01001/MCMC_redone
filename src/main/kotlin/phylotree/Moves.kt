// SPR and node age rescaling proposals with Metropolis-Hastings ratios.
//
// Both proposal types consume a [Randomness] value. Drawing one shared
// [Randomness] per step and feeding it to several chains is what couples them
// in [phylotree.coupledMeetingTimes].
//
// The target distribution has a uniform prior over rooted binary topologies and
// independent exponential(prior rate lam) priors on branch lengths, so the
// prior ratio of two states is exp(-lam * (L1 - L0)) with L the total tree
// length.
//
// SPR move: a subtree rooted at a non-root node whose parent is not the root is
// pruned (its parent is suppressed), and it is regrafted onto a uniformly
// chosen branch of the remaining tree. The age of the new internal node is
// drawn uniformly from the target branch's age interval. Prune choice and
// regraft target counts are identical for the forward and reverse moves, so
// they cancel in the Hastings ratio; what remains is the prior ratio times the
// ratio of the forward and reverse age-interval lengths.
//
// Node age rescaling: the age a of a non-root internal node is multiplied by
// exp(delta * U) with U uniform on (-1, 1). The proposal density is
// 1 / (2 * delta * a) in age space, giving the Hastings factor a_new / a.
// Proposals violating the age ordering constraints have prior zero and are
// rejected.

package phylotree

import kotlin.math.exp
import kotlin.math.ln
import kotlin.random.Random

data class Randomness(
    val move: Double,
    val prune: Double,
    val regraft: Double,
    val node: Double,
    val logStep: Double,
    val interval: Double,
    val accept: Double,
)

fun drawRandomness(rng: Random): Randomness = Randomness(
    move = rng.nextDouble(),
    prune = rng.nextDouble(),
    regraft = rng.nextDouble(),
    node = rng.nextDouble(),
    logStep = rng.nextDouble(),
    interval = rng.nextDouble(),
    accept = 1.0 - rng.nextDouble(),
)

data class Proposal(
    val tree: Tree,
    val logRatio: Double,
    val kind: String,
)

private fun pick(u: Double, n: Int): Int = minOf((u * n).toInt(), n - 1)

fun proposeSpr(tree: Tree, rand: Randomness, lam: Double): Proposal {
    val work = tree.copy()
    val root = work.root
    val eligible = work.nodes().filter { it !== root && it.parent !== root }
    if (eligible.isEmpty()) return Proposal(tree, Double.NEGATIVE_INFINITY, "spr")
    val subtree = eligible[pick(rand.prune, eligible.size)]
    val parent = subtree.parent!!
    val sibling = if (parent.children[1] === subtree) parent.children[0] else parent.children[1]
    val grandparent = parent.parent!!

    parent.children.remove(subtree)
    grandparent.children[grandparent.children.indexOf(parent)] = sibling
    sibling.parent = grandparent
    subtree.parent = null

    val edges = work.nodes().flatMap { node -> node.children.map { child -> node to child } }
    val (targetParent, targetChild) = edges[pick(rand.regraft, edges.size)]
    val forwardInterval = targetParent.age - targetChild.age
    val newNode = Node(
        age = targetChild.age + rand.interval * forwardInterval,
        children = mutableListOf(subtree, targetChild),
    )
    if (newNode.age <= subtree.age) return Proposal(tree, Double.NEGATIVE_INFINITY, "spr")
    targetParent.children[targetParent.children.indexOf(targetChild)] = newNode
    newNode.parent = targetParent
    targetChild.parent = newNode
    subtree.parent = newNode

    val reverseInterval = grandparent.age - sibling.age
    val lengthChange = work.totalLength() - tree.totalLength()
    val logRatio = -lam * lengthChange + ln(forwardInterval) - ln(reverseInterval)
    return Proposal(work, logRatio, "spr")
}

fun proposeRescale(tree: Tree, rand: Randomness, lam: Double, delta: Double): Proposal {
    val eligible = tree.internalNodes().filter { it !== tree.root }
    if (eligible.isEmpty()) return Proposal(tree, Double.NEGATIVE_INFINITY, "rescale")
    val node = eligible[pick(rand.node, eligible.size)]
    val oldAge = node.age
    val newAge = exp(ln(oldAge) + delta * (2.0 * rand.logStep - 1.0))
    if (newAge >= node.parent!!.age || newAge <= node.children.maxOf { it.age }) {
        return Proposal(tree, Double.NEGATIVE_INFINITY, "rescale")
    }

    val work = tree.copy()
    val copyNode = work.nodes()[tree.nodes().indexOf(node)]
    copyNode.age = newAge
    val lengthChange = work.totalLength() - tree.totalLength()
    val logRatio = -lam * lengthChange + ln(newAge) - ln(oldAge)
    return Proposal(work, logRatio, "rescale")
}
