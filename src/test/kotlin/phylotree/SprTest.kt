package phylotree

import kotlin.random.Random
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertNotNull
import org.junit.jupiter.api.Assertions.assertSame
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test

class SprTest {
    @Test
    fun revertMoveRecoversStateWithZeroRatio() {
        val tree = balancedFourTipTree()
        val eligible = eligiblePruneNodes(tree)
        val index = 0
        val pruned = pruneCopy(tree, index)
        val target = pruned.edges.indexOfFirst {
            it.first.age == pruned.grandparent.age && it.second.age == pruned.sibling.age
        }
        val interval =
            (pruned.parent.age - pruned.sibling.age) / (pruned.grandparent.age - pruned.sibling.age)
        val rand = randWith(
            prune = (index + 0.5) / eligible.size,
            regraft = (target + 0.5) / pruned.edges.size,
            interval = interval,
        )
        val proposal = proposeSpr(tree, rand, lam = 1.0)
        assertTrue(proposal.logRatio.isFinite())
        assertEquals(0.0, proposal.logRatio, 1e-12)
        assertEquals(tree.canonical(), proposal.tree.canonical())
        assertEquals(tree.topologyKey(), proposal.tree.topologyKey())
    }

    @Test
    fun generalMoveReverseHasNegatedRatio() {
        val rng = Random(23)
        val tree = Tree.random(listOf("a", "b", "c", "d", "e"), rng)
        val lam = 0.7
        val eligible = eligiblePruneNodes(tree)
        var forward: Proposal? = null
        var index = -1
        var pruned = pruneCopy(tree, 0)
        for (i in eligible.indices) {
            pruned = pruneCopy(tree, i)
            for (target in pruned.edges.indices) {
                if (
                    pruned.edges[target].first.age == pruned.grandparent.age &&
                    pruned.edges[target].second.age == pruned.sibling.age
                ) {
                    continue
                }
                val rand = randWith(
                    prune = (i + 0.5) / eligible.size,
                    regraft = (target + 0.5) / pruned.edges.size,
                    interval = 0.5,
                )
                val candidate = proposeSpr(tree, rand, lam)
                if (candidate.logRatio.isFinite()) {
                    forward = candidate
                    index = i
                    break
                }
            }
            if (forward != null) break
        }
        assertNotNull(forward)

        val subtree = eligible[index]
        val subtreeClade = tree.clade(subtree)
        val siblingClade = tree.clade(pruned.sibling)
        val newTree = forward!!.tree
        val eligibleNew = eligiblePruneNodes(newTree)
        val indexNew = eligibleNew.indexOfFirst { newTree.clade(it) == subtreeClade }
        val prunedNew = pruneCopy(newTree, indexNew)
        val targetNew = prunedNew.edges.indexOfFirst { prunedNew.work.clade(it.second) == siblingClade }
        val interval =
            (pruned.parent.age - pruned.sibling.age) / (pruned.grandparent.age - pruned.sibling.age)
        val reverseRand = randWith(
            prune = (indexNew + 0.5) / eligibleNew.size,
            regraft = (targetNew + 0.5) / prunedNew.edges.size,
            interval = interval,
        )
        val reverse = proposeSpr(newTree, reverseRand, lam)
        assertTrue(reverse.logRatio.isFinite())
        assertEquals(-forward!!.logRatio, reverse.logRatio, 1e-9)
        assertEquals(tree.topologyKey(), reverse.tree.topologyKey())
        assertEquals(tree.totalLength(), reverse.tree.totalLength(), 1e-9)
    }

    @Test
    fun proposalsAreValidOrRejected() {
        val rng = Random(11)
        repeat(200) {
            val tree = Tree.random(listOf("a", "b", "c", "d", "e"), rng)
            val proposal = proposeSpr(tree, drawRandomness(rng), lam = 1.0)
            if (proposal.logRatio.isFinite()) {
                assertTrue(proposal.tree.isValid())
                assertEquals(5, proposal.tree.tips().size)
            } else {
                assertSame(tree, proposal.tree)
            }
        }
    }
}
