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

fun main2() {
    // Timoshenko
    val length = 1000.0 // mm

    var numElements = 2
    val values = mutableListOf<Double>()

    while (true) {
        print("Starting Iteration with $numElements elements...")

        val stepSize = length / numElements
        val node2Coords = (0..numElements)
            .map { NodeCoord(stepSize * it, 0.0) }

        val elements2Nodes = (0..<numElements)
            .map { ElementInfoTimoshenko(20.0.pow(2), 200.0, 20.0.pow(4)/12.0,1.0, it, it+1) } // Element info too

        val node2DOF = (0..2*numElements step 2)
            .map { DOF(it, it+1) }

        val DOF2KnownDisplacements = listOf(
            0 to 0.0,
            2*numElements to 0.0,
        )

        val DOF2KnownExternalForce = listOf(
            numElements to -1.0 // 10 N applied downwards at mid-span
        )


        val beam = TimoshenkoBeam(node2Coords, elements2Nodes, node2DOF, DOF2KnownDisplacements, DOF2KnownExternalForce)
        val midspanDeflection = beam.solve().apply(values::add)

        print(" Complete!")
        println(" Maximum Displacement: $midspanDeflection")
        numElements += 10
    }

    /*
    val node2Coords = listOf(
        NodeCoord(0, 0),
        NodeCoord(1.0, 0),
        NodeCoord(1.0, 1.0),
        NodeCoord(1.0, 0.0 - (1.0 / 5.0))
    )

    val elements2Nodes = listOf(
        ElementInfo(1.0, 1.0, 0, 1),
        ElementInfo(1.0, 1.0, 1, 2),
        ElementInfo(1.0, 1.0, 0, 2),
        ElementInfo(1.0, 1.0, 3, 1),
    )

    val node2DOF = listOf(
        DOF(0, 1),
        DOF(2, 3),
        DOF(4, 5),
        DOF(6, 7),
    )

    val DOF2KnownDisplacements = listOf(
        0 to 0.0,
        1 to 0.0,
        2 to 0.0,
        6 to 0.0,
        7 to 0.0,
    )

    val DOF2KnownExternalForce = listOf(
        4 to 1.0,
    )

    // Create object and solve
    val truss = LinkElementTruss(node2Coords, elements2Nodes, node2DOF, DOF2KnownDisplacements, DOF2KnownExternalForce)
    truss.solve()

     */
}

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


class TimoshenkoBeam(
    val node2Coords: List<NodeCoord>,
    val elements2Nodes: List<ElementInfoTimoshenko>,
    val node2DOF: List<DOF>,
    val DOF2KnownDisplacements: List<Pair<Int, Double>>,
    val DOF2KnownExternalForce: List<Pair<Int, Double>>,
) {
    fun solve(): Double {
        val localKsGlobalCoords = buildLocalKGlobalCoordsTimoshenko()
        val globalK = assembleGlobalK(localKsGlobalCoords)
        val (dofsRetained, dofsRemovedDesc) = determineRetainedAndRemovedDOFs(globalK)
        val reducedDisplacements = solveReducedDisplacements(
            reducedK = reduceK(globalK, dofsRemovedDesc),
            reducedReactions = reduceReactions(globalK, dofsRemovedDesc)
        )

        // Generate full vectors for reactions and displacements, then element effects
        val fullDisplacements = MutableList(globalK.colNum) { 0.0 }.apply {
            reducedDisplacements.toList().forEachIndexed { index, disp ->
                this[dofsRetained[index]] = disp
            }
        }.asVector()

        return fullDisplacements.toList()
            .filterIndexed { index, _ -> index % 2 == 0 }
            .min()
        //val fullReactions = globalK dot fullDisplacements
        //val elementResults = calculateElementEffects(localKsGlobalCoords, fullDisplacements)
        //printPretty(fullDisplacements, fullReactions, elementResults)
    }

    private fun formatRounded(value: Double): String {
        val tolerance = 10.0.pow(-digitCount)

        if (abs(value) < tolerance) return "0"  // Treat small values as zero

        val absVal = abs(value)
        val log10 = log10(absVal)
        val intDigits = floor(log10).toInt() + 1

        return if (absVal >= 1) {
            if (intDigits > digitCount) {
                "%.${digitCount - 1}e".format(value)
            } else {
                val decimalPlaces = digitCount - intDigits
                "%.${decimalPlaces}f".format(value)
            }
        } else {
            val rounded = roundToSigFigs(value, digitCount)
            if (abs(rounded) < tolerance && absVal < tolerance) {
                "%.${digitCount - 1}e".format(value)
            } else {
                val decimalPlaces = digitCount - floor(log10(absVal)).toInt() - 1
                "%.${decimalPlaces}f".format(rounded)
            }
        }
    }

    // Helper function to round to n significant figures
    private fun roundToSigFigs(value: Double, sigFigs: Int): Double {
        if (value == 0.0) return 0.0
        val scale = 10.0.pow(sigFigs - ceil(log10(abs(value))).toInt())
        return round(value * scale) / scale
    }

    private fun printPretty(
        fullDisplacements: Float64Buffer,
        fullReactions: Float64Buffer,
        elementResults: List<ElementEffectAxial>
    ) {
        println("=====Global Node Displacements=====")
        println("Sign Convention: + -> Right/Up or CCW")
        println("                 - -> Left/Down or CW")
        for (i in 0..<fullDisplacements.size-1 step 2) {
            println("  Node ${i/2}:")
            println("    dw=${formatRounded(fullDisplacements[i])}")
            println("    dθ=${formatRounded(fullDisplacements[i+1])}")
        }
        println()

        println("=====Global External Node Reactions=====")
        println("Sign Convention: + -> Right/Up or CCW")
        println("                 - -> Left/Down or CW")
        for (i in 0..<fullReactions.size-1 step 2) {
            println("  Node ${i/2}:")
            println("    dw=${formatRounded(fullReactions[i])}")
            println("    dθ=${formatRounded(fullReactions[i+1])}")
        }
        println()

        println("=====Element Responses=====")
        //println("Sign Convention: + -> Tension")
       // println("                 - -> Compression")
        elementResults.forEachIndexed { index, element ->
            val (load, stress, strain) = element
            println("  Element $index:")
            println("    Load = ${formatRounded(load)}")
            println("    Stress = ${formatRounded(stress)}")
            println("    Strain = ${formatRounded(strain)}")
        }
    }


    @OptIn(UnstableKMathAPI::class)
    private fun calculateElementEffects(
        localKsGlobalCoords: List<Matrix<Double>>,
        fullDisplacements: Float64Buffer
    ): List<ElementEffectAxial> {
        val elementAnglesRad = calculateElementAnglesRad()

        return List(localKsGlobalCoords.size) { elementIndex ->
            val element = elements2Nodes[elementIndex]
            val dispVector = Float64LinearSpace.vector(
                fullDisplacements[node2DOF[element.node1Index].xIndex],
                fullDisplacements[node2DOF[element.node1Index].yIndex],
                fullDisplacements[node2DOF[element.node2Index].xIndex],
                fullDisplacements[node2DOF[element.node2Index].yIndex]
            )

            val node1 = node2Coords[element.node1Index]
            val node2 = node2Coords[element.node2Index]
            val length = sqrt((node2.y - node1.y).pow(2) + (node2.x - node1.x).pow(2))
            val c = cos(elementAnglesRad[elementIndex])
            val s = sin(elementAnglesRad[elementIndex])

            val strain = matrixOf(listOf(-c, -s, c, s)).times(1.0/length).dot(dispVector)[0]
            val stress = element.e * strain // + = Elongation;
            val load = stress * element.area
            ElementEffectAxial(load*loadMultiplier, stress*stressMultiplier, strain)
        }
    }

    private fun calculateElementAnglesRad(): List<Double> {
        return elements2Nodes.map { element ->
            // Calculate angle node makes from x-axis (CCW = +, CW = -)
            val node1 = node2Coords[element.node1Index]
            val node2 = node2Coords[element.node2Index]
            atan2(
                y = node2.y - node1.y,
                x = node2.x - node1.x,
            )
        }
    }

    private fun buildLocalKGlobalCoordsTimoshenko(): List<Matrix<Double>> {
        val ks = elements2Nodes.map { element ->
            val node1 = node2Coords[element.node1Index]
            val node2 = node2Coords[element.node2Index]


            val length = sqrt((node2.y - node1.y).pow(2) + (node2.x - node1.x).pow(2))
            val ga = element.g * element.area
            val ei = element.e * element.i

            val eiOverL = ei/length
            val eiOverL2 = eiOverL/length
            val eiOverL3 = eiOverL2/length


            val alpha = 12.0*ei/(ga*length.pow(2))
            matrixOf(
                listOf(12.0*eiOverL3, 6.0*eiOverL2, -12.0*eiOverL3, 6.0*eiOverL2),
                listOf(6.0*eiOverL2, (4.0 + alpha)*eiOverL, -6.0*eiOverL2, (2.0 - alpha)*eiOverL),
                listOf(-12.0*eiOverL3, -6.0*eiOverL2, 12*eiOverL3, -6.0*eiOverL2),
                listOf(6.0*eiOverL2, (2.0 - alpha)*eiOverL, -6.0*eiOverL2, (4.0 + alpha)*eiOverL)
            ).times(1.0/(1.0 + alpha))
            /*
            TODO: THIS IS MY TIMOSHENKO, but it's erratic
            matrixOf(
                listOf(ga/length, ga/2, -ga/length, ga/2),
                listOf(ga/2, ei/length + ga*length/3, -ga/2, -ei/length + ga*length/6),
                listOf(-ga/2, -ga/2, ga/length, -ga/2),
                listOf(ga/2, -ei/length + ga*length/6, -ga/2, ei/length + ga*length/3),
            )

             */
        }

        return ks
    } // Verified

    private fun assembleGlobalK(ks: List<Matrix<Double>>): Matrix<Double> { // Verified
        val globalMatrix = MutableList(2 * node2Coords.size) {
            MutableList(2 * node2Coords.size) { 0.0 }
        }

        for (elemIndex in elements2Nodes.indices) {
            val element = elements2Nodes[elemIndex]
            val local = ks[elemIndex]

            val dofIndices = listOf(
                node2DOF[element.node1Index].xIndex,
                node2DOF[element.node1Index].yIndex,
                node2DOF[element.node2Index].xIndex,
                node2DOF[element.node2Index].yIndex,
            )

            for (i in 0..3) {
                for (j in 0..3) {
                    val row = dofIndices[i]
                    val col = dofIndices[j]
                    globalMatrix[row][col] += local[i, j]
                }
            }
        }

        return Float64LinearSpace.buildMatrix(globalMatrix.size, globalMatrix.size) { i, j ->
            globalMatrix[i][j]
        }
    }

    private fun reduceK(globalK: Matrix<Double>, dofsRemovedDesc: List<Int>): Matrix<Double> {
        var reducedK = globalK
        dofsRemovedDesc.forEach { dof ->
            reducedK = reducedK.removeRowAndCol(dof)    // Reduces Matrix
        }

        return reducedK
    }

    private fun determineRetainedAndRemovedDOFs(globalK: Matrix<Double>): Pair<List<Int>, List<Int>> {
        val dofsRetained = MutableList(globalK.colNum) { it }
        val dofsRemovedDesc = DOF2KnownDisplacements
            .filter { it.second == 0.0 }
            .map(Pair<Int, Double>::first)
            .onEach(dofsRetained::remove)
            .sortedDescending()

        return dofsRetained to dofsRemovedDesc
    }

    private fun reduceReactions(globalK: Matrix<Double>, dofsRemovedDesc: List<Int>): Float64Buffer {
        val externalReactionForce = MutableList(globalK.colNum) { 0.0 }
        DOF2KnownExternalForce.forEach { (dof, force) ->
            externalReactionForce[dof] = force
        }

        dofsRemovedDesc.forEach(externalReactionForce::removeAt)
        return Float64LinearSpace.buildVector(externalReactionForce.size) { externalReactionForce[it] }
    }

    private fun solveReducedDisplacements(reducedK: Matrix<Double>, reducedReactions: Float64Buffer): Float64Buffer {
        return reducedK.inversed() dot reducedReactions
    }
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