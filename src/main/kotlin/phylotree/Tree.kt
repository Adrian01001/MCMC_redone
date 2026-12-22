// Binary phylogenetic tree data structure.
//
// Trees are rooted and binary: the root and every other internal node have
// exactly two children. Node ages are times before present, so tips have age
// zero and a node's parent is always older than the node itself. The length of
// the branch above a node is parent.age - node.age; the root has no branch
// above it.

package phylotree

import kotlin.math.ln
import kotlin.random.Random

class Node(
    var age: Double,
    var label: String? = null,
    val children: MutableList<Node> = mutableListOf(),
    var parent: Node? = null,
) {
    val isTip: Boolean
        get() = children.isEmpty()
}

class Tree(val root: Node) {
    fun copy(): Tree {
        fun rec(node: Node, parent: Node?): Node {
            val clone = Node(age = node.age, label = node.label, parent = parent)
            node.children.forEach { clone.children.add(rec(it, clone)) }
            return clone
        }
        return Tree(rec(root, null))
    }

    fun nodes(): List<Node> {
        val order = mutableListOf<Node>()
        fun rec(node: Node) {
            order.add(node)
            node.children.forEach { rec(it) }
        }
        rec(root)
        return order
    }

    fun tips(): List<Node> = nodes().filter { it.isTip }

    fun internalNodes(): List<Node> = nodes().filter { !it.isTip }

    fun totalLength(): Double =
        nodes().filter { it.parent != null }.sumOf { it.parent!!.age - it.age }

    fun isValid(): Boolean =
        nodes().filter { it.parent != null }.all { it.parent!!.age > it.age }

    fun clade(node: Node): Set<String?> =
        if (node.isTip) setOf(node.label)
        else node.children.fold(emptySet()) { acc, child -> acc + clade(child) }

    fun topologyKey(): Set<Set<String?>> = internalNodes().map { clade(it) }.toSet()

    fun canonical(withAges: Boolean = true): String {
        fun rec(node: Node): String {
            val out =
                if (node.isTip) node.label.toString()
                else node.children.map { rec(it) }.sorted().joinToString(",", "(", ")")
            return if (withAges) "$out@${node.age}" else out
        }
        return rec(root)
    }

    fun newick(withBranchLengths: Boolean = false): String {
        fun rec(node: Node): String {
            val out =
                if (node.isTip) node.label.toString()
                else node.children.joinToString(",", "(", ")") { rec(it) }
            return if (withBranchLengths && node.parent != null) {
                "$out:${node.parent!!.age - node.age}"
            } else out
        }
        return rec(root) + ";"
    }

    companion object {
        fun random(labels: List<String>, rng: Random): Tree {
            var clusters = labels.map { Node(age = 0.0, label = it) }.toMutableList()
            while (clusters.size > 1) {
                val i = rng.nextInt(clusters.size)
                var j = rng.nextInt(clusters.size)
                while (j == i) j = rng.nextInt(clusters.size)
                val first = clusters[i]
                val second = clusters[j]
                val age = maxOf(first.age, second.age) + exponential(rng) + 1e-3
                val parent = Node(age = age, children = mutableListOf(first, second))
                first.parent = parent
                second.parent = parent
                clusters = clusters.filterIndexed { k, _ -> k != i && k != j }.toMutableList()
                clusters.add(parent)
            }
            return Tree(clusters[0])
        }

        private fun exponential(rng: Random): Double = -ln(1.0 - rng.nextDouble())
    }
}
