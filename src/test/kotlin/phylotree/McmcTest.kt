package phylotree

import kotlin.random.Random
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test

class McmcTest {
    @Test
    fun run() {
        val rng = Random(3)
        val tree = Tree.random(listOf("a", "b", "c", "d", "e"), rng)
        val result = runMcmc(tree, nSteps = 2000, burn = 500, seed = 5)
        assertEquals(1500, result.samples.size)
        assertEquals(2000, result.proposalCounts.values.sum())
        result.samples.forEach { assertTrue(it.isValid()) }
        result.acceptanceRates().values.forEach { rate ->
            assertTrue(rate > 0.0)
            assertTrue(rate < 1.0)
        }
    }
}
