package phylotree

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertSame
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test

class RescaleTest {
    @Test
    fun reverseProposalRecoversState() {
        val tree = balancedFourTipTree()
        val eligible = tree.internalNodes().filter { it !== tree.root }
        val index = 0
        val delta = 0.1
        val u = 0.6
        val rand = randWith(node = (index + 0.5) / eligible.size, logStep = u)
        val forward = proposeRescale(tree, rand, lam = 1.0, delta = delta)
        assertTrue(forward.logRatio.isFinite())

        val reverseRand = randWith(node = (index + 0.5) / eligible.size, logStep = 1.0 - u)
        val reverse = proposeRescale(forward.tree, reverseRand, lam = 1.0, delta = delta)
        assertEquals(tree.totalLength(), reverse.tree.totalLength(), 1e-9)
        assertEquals(-forward.logRatio, reverse.logRatio, 1e-9)
    }

    @Test
    fun outOfBoundsProposalIsRejected() {
        val tree = balancedFourTipTree()
        val rand = randWith(node = 0.0, logStep = 1.0)
        val proposal = proposeRescale(tree, rand, lam = 1.0, delta = 100.0)
        assertEquals(Double.NEGATIVE_INFINITY, proposal.logRatio)
        assertSame(tree, proposal.tree)
    }
}
