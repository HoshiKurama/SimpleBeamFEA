import space.kscience.kmath.UnstableKMathAPI
import space.kscience.kmath.linear.Float64LinearSpace
import space.kscience.kmath.linear.Float64LinearSpace.dot
import space.kscience.kmath.linear.Float64LinearSpace.times
import space.kscience.kmath.linear.Matrix
import space.kscience.kmath.linear.vector
import space.kscience.kmath.operations.toList
import space.kscience.kmath.structures.Float64Buffer
import kotlin.math.*

class LinkElementTruss(
    val node2Coords: List<NodeCoord>,
    val elements2Nodes: List<ElementInfo>,
    val node2DOF: List<DOF>,
    val DOF2KnownDisplacements: List<Pair<Int, Double>>,
    val DOF2KnownExternalForce: List<Pair<Int, Double>>,
) {
    fun solve() {
        val localKsGlobalCoords = buildLocalKGlobalCoordsAxial()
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
        val fullReactions = globalK dot fullDisplacements
        val elementResults = calculateElementEffects(localKsGlobalCoords, fullDisplacements)
        printPretty(fullDisplacements, fullReactions, elementResults)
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
        println("Sign Convention: + -> Right/Up")
        println("                 - -> Left/Down")
        for (i in 0..<fullDisplacements.size-1 step 2) {
            println("  Node ${i/2}:")
            println("    dx=${formatRounded(fullDisplacements[i])}")
            println("    dy=${formatRounded(fullDisplacements[i+1])}")
        }
        println()

        println("=====Global External Node Reactions=====")
        println("Sign Convention: + -> Right/Up")
        println("                 - -> Left/Down")
        for (i in 0..<fullReactions.size-1 step 2) {
            println("  Node ${i/2}:")
            println("    dx=${formatRounded(fullReactions[i])}")
            println("    dy=${formatRounded(fullReactions[i+1])}")
        }
        println()

        println("=====Element Responses=====")
        println("Sign Convention: + -> Tension")
        println("                 - -> Compression")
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

    private fun buildLocalKGlobalCoordsAxial(): List<Matrix<Double>> {
        val ks = elements2Nodes.map { element ->
            // Calculate angle node makes from x-axis (CCW = +, CW = -)
            val node1 = node2Coords[element.node1Index]
            val node2 = node2Coords[element.node2Index]
            val angleRad = atan2(
                y = node2.y - node1.y,
                x = node2.x - node1.x,
            )
            val length = sqrt((node2.y - node1.y).pow(2) + (node2.x - node1.x).pow(2))

            val c = cos(angleRad)
            val s = sin(angleRad)
            val c2 = c.pow(2)
            val s2 = s.pow(2)
            val sc = s * c

            matrixOf(
                listOf(c2, sc, -c2, -sc),
                listOf(sc, s2, -sc, -s2),
                listOf(-c2, -sc, c2, sc),
                listOf(-sc, -s2, sc, s2),
            ).times(element.e * element.area / length)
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