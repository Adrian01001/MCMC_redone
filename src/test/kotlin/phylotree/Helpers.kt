package phylotree

fun balancedFourTipTree(): Tree {
    val a = Node(age = 0.0, label = "a")
    val b = Node(age = 0.0, label = "b")
    val c = Node(age = 0.0, label = "c")
    val d = Node(age = 0.0, label = "d")
    val left = Node(age = 1.0, children = mutableListOf(a, b))
    val right = Node(age = 2.0, children = mutableListOf(c, d))
    val root = Node(age = 3.0, children = mutableListOf(left, right))
    a.parent = left
    b.parent = left
    c.parent = right
    d.parent = right
    left.parent = root
    right.parent = root
    return Tree(root)
}

fun randWith(
    move: Double = 0.0,
    prune: Double = 0.5,
    regraft: Double = 0.5,
    node: Double = 0.5,
    logStep: Double = 0.5,
    interval: Double = 0.5,
    accept: Double = 0.5,
) = Randomness(move, prune, regraft, node, logStep, interval, accept)

fun eligiblePruneNodes(tree: Tree): List<Node> =
    tree.nodes().filter { it !== tree.root && it.parent !== tree.root }

data class Pruned(
    val work: Tree,
    val edges: List<Pair<Node, Node>>,
    val parent: Node,
    val sibling: Node,
    val grandparent: Node,
)

fun pruneCopy(tree: Tree, subtreeIndex: Int): Pruned {
    val work = tree.copy()
    val nodes = tree.nodes()
    val workNodes = work.nodes()
    val subtree = eligiblePruneNodes(tree)[subtreeIndex]
    val subW = workNodes[nodes.indexOf(subtree)]
    val parent = subtree.parent!!
    val sibling = if (parent.children[1] === subtree) parent.children[0] else parent.children[1]
    val grandparent = parent.parent!!
    val parentW = workNodes[nodes.indexOf(parent)]
    val siblingW = workNodes[nodes.indexOf(sibling)]
    val grandparentW = workNodes[nodes.indexOf(grandparent)]
    parentW.children.remove(subW)
    grandparentW.children[grandparentW.children.indexOf(parentW)] = siblingW
    subW.parent = null
    val edges = work.nodes().flatMap { n -> n.children.map { c -> n to c } }
    return Pruned(work, edges, parent, sibling, grandparent)
}
