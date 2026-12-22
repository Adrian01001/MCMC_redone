package phylotree

import kotlin.random.Random
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test

class TreeTest {
    @Test
    fun totalLength() {
        val tree = balancedFourTipTree()
        assertEquals(9.0, tree.totalLength(), 1e-12)
        assertTrue(tree.isValid())
    }

    @Test
    fun copyIsIndependent() {
        val tree = balancedFourTipTree()
        val clone = tree.copy()
        assertEquals(tree.canonical(), clone.canonical())
        assertEquals(tree.topologyKey(), clone.topologyKey())
        clone.root.age = 10.0
        assertEquals(3.0, tree.root.age, 1e-12)
    }

    @Test
    fun childOrderDoesNotMatter() {
        val tree = balancedFourTipTree()
        val swapped = tree.copy()
        swapped.root.children.reverse()
        assertEquals(tree.topologyKey(), swapped.topologyKey())
        assertEquals(tree.canonical(), swapped.canonical())
    }

    @Test
    fun randomTreeIsBinaryAndValid() {
        val rng = Random(7)
        val tree = Tree.random((0 until 6).map { "t$it" }, rng)
        assertTrue(tree.isValid())
        assertEquals(11, tree.nodes().size)
        assertEquals(6, tree.tips().size)
        tree.internalNodes().forEach { assertEquals(2, it.children.size) }
    }
}
