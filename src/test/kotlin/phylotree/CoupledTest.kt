package phylotree

import kotlin.random.Random
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test

class CoupledTest {
    @Test
    fun identicalStartsMeetAtStepOne() {
        val tree = balancedFourTipTree()
        val initial = listOf(tree.copy(), tree.copy(), tree.copy())
        for (meeting in listOf("topology", "exact")) {
            val result = coupledMeetingTimes(
                initial, nReplicates = 5, maxSteps = 100, meeting = meeting, seed = 1
            )
            assertEquals(List(5) { 1 }, result.meetingTimes)
        }
    }

    @Test
    fun randomStartsProduceMeetingTimeDistribution() {
        val makeInitial = { rng: Random ->
            listOf(
                Tree.random(listOf("a", "b", "c", "d"), rng),
                Tree.random(listOf("a", "b", "c", "d"), rng),
            )
        }
        val result = coupledMeetingTimes(makeInitial, nReplicates = 20, maxSteps = 5000, seed = 2)
        assertEquals(20, result.meetingTimes.size)
        result.completed().forEach { t ->
            assertTrue(t >= 1)
            assertTrue(t <= 5000)
        }
        val summary = result.summary()
        assertEquals(20, summary.replicates)
        assertEquals(20, summary.met + summary.censored)
    }
}
