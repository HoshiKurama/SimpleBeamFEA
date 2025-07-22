import space.kscience.kmath.UnstableKMathAPI
import space.kscience.kmath.linear.*
import space.kscience.kmath.linear.Float64LinearSpace.dot
import space.kscience.kmath.linear.Float64LinearSpace.times
import space.kscience.kmath.operations.toList
import space.kscience.kmath.structures.Float64Buffer
import kotlin.math.*

const val digitCount = 4
const val stressMultiplier = 1000.0 // Does not impact Load
const val loadMultiplier = 1.0

fun exampleSetup() {
    val node2Coords = listOf(
        NodeCoord(0, 0),    // Node 0
        NodeCoord(3000,0),     // Node 1
        NodeCoord(3000, 4000),    // Node 2
    )

    val elements2Nodes = listOf(
        ElementInfo(100.0,200.0e3, 0, 1),    // Element 0
        ElementInfo(100.0, 200.0e3, 1, 2),    // Element 1
        ElementInfo(100.0, 200.0e3, 0, 2),    // Element 2
    )

    val node2DOF = listOf(
        DOF(0, 1),
        DOF(2, 3),
        DOF(4, 5),
    )

    val DOF2KnownDisplacements = listOf(
        0 to 0.0,
        1 to 0.0,
        3 to 0.0,
    )

    val DOF2KnownExternalForce = listOf(
        4 to 100.0,
        5 to 0.0,
        3 to 0.0,
    )

    // Create object and solve
    val truss = LinkElementTruss(node2Coords, elements2Nodes, node2DOF, DOF2KnownDisplacements, DOF2KnownExternalForce)
    truss.solve()
}

data class DOF(val xIndex: Int, val yIndex: Int)

data class ElementInfo(
    val area: Double,
    val e: Double,
    val node1Index: Int,
    val node2Index: Int,
)

data class ElementInfoTimoshenko(
    val area: Double,
    val e: Double,
    val i: Double,
    val g: Double,
    val node1Index: Int,
    val node2Index: Int,
)

data class NodeCoord(val x: Double, val y: Double) {
    constructor(x: Int, y: Int): this(x.toDouble(), y.toDouble())
    constructor(x: Double, y: Int): this(x, y.toDouble())
    constructor(x: Int, y: Double): this(x.toDouble(), y)
}

/**
 * @param load Pos = Tension; Neg = Compression
 * @param stress Pos = Tension; Neg = Compression
 * @param strain Pos = Elongation; Neg = Contraction
 */
data class ElementEffectAxial(val load: Double, val stress: Double, val strain: Double)