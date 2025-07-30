package threeplyclt

import common.Beam
import common.Constraint
import common.Layer
import common.SectionProperties
import org.nd4j.linalg.api.ndarray.INDArray
import org.nd4j.linalg.factory.Nd4j
import simplebeam.mapNeighboursIndexed
import toINDArray
import kotlin.math.pow

class Ribbed3PlyCLT(
    length: Double,
    private val targetElementCount: Int,
    private val constraints: List<Constraint>,
    private val knownExternalLoads: List<Constraint>,
    private val outerLayerNoITransform: Layer,
    private val innerLayerNoITransform: Layer,
): Beam {
    private val nodes = NodeData(stepSize = length / targetElementCount)
    private val kElementList = mutableListOf<INDArray>()

    private fun assembleGlobalK(): MutableList<MutableList<Double>> {
        // Mutable location to perform assembly in
        val globalMatrix = MutableList(2*nodes.count) {
            MutableList(2*nodes.count) { 0.0 }
        }

        val neutralAxisFromBottom = 510.836231
        val dTop = neutralAxisFromBottom - 186.6637689
        val dMid = neutralAxisFromBottom - 151.6637689
        val dBottom = neutralAxisFromBottom - 116.6637689
        val dGlulam = neutralAxisFromBottom - 205.8362311

        fun Layer.changeI(d: Double) = Layer(
            section = SectionProperties(
                e = section.e,
                i = section.i + section.a*(d.pow(2)),
                g = section.g,
                a = section.a
            ),
            generateKElement = generateKElement
        )

        for (i in 0..<nodes.count-1) {
            val topKElement = outerLayerNoITransform.changeI(dTop)
                .run { generateKElement(section, nodes.elementLengthMap[i]!!) }
                .toINDArray()
            val midKElement = innerLayerNoITransform.changeI(dMid)
                .run { generateKElement(section, nodes.elementLengthMap[i]!!) }
                .toINDArray()
            val bottomKElement = outerLayerNoITransform.changeI(dBottom)
                .run { generateKElement(section, nodes.elementLengthMap[i]!!) }
                .toINDArray()

            val bottomGlulams = Layer( // Manual Input
                section = SectionProperties(
                    e = outerLayerNoITransform.section.e,
                    i = (260.0 * 610.0.pow(3) / 12.0) + (260.0 * 610.0 * dGlulam.pow(2)),
                    g = outerLayerNoITransform.section.g,
                    a = 260.0 * 610.0,
                ),
                generateKElement = outerLayerNoITransform.generateKElement
            )
            val bottomGlulamsKElement = bottomGlulams.generateKElement(bottomGlulams.section, nodes.elementLengthMap[i]!!).toINDArray()

            val kElement = topKElement
                .add(midKElement)
                .addi(bottomKElement)
                .addi(bottomGlulamsKElement)
                .also(kElementList::add)

            for (row in 0..3) {
                for (col in 0..3) {
                    // This is fine since I'm certain of iteration path
                    globalMatrix[2*i+row][2*i+col] += kElement.getDouble(row, col)
                }
            }
        }

        return globalMatrix
    }

    private fun calcReducedDOFsDesc(): List<Int> {
        return constraints
            .filter { it.value == 0.0 }             // Zero terms
            .map { nodes.getDOF(it.dist, it.type)}  // Get DOF
            .sortedDescending()                     // Essential
    }

    private fun calcKeptDOFs(reducedDOFsDesc: List<Int>): IntArray {
        return (0..<2*nodes.count)
            .filter { it !in reducedDOFsDesc }
            .toIntArray()
    }

    private fun reducedK( // Note: This mutates!
        globalK: MutableList<MutableList<Double>>,
        reducedDOFsDesc: List<Int>
    ): INDArray {
        reducedDOFsDesc.forEach { index ->
            globalK.removeAt(index)                 // Remove Rows
            globalK.forEach { it.removeAt(index) }  // Removes Cols
        }

        return globalK.toINDArray()
    }

    private fun reducedReactions(keptDOFs: IntArray): INDArray {
        val knownExtReactions = knownExternalLoads
            .map { nodes.getDOF(it.dist, it.type) to it.value }

        val reactions = Nd4j.zeros(2*nodes.count, 1)                                            // Start with full size
        knownExtReactions.forEach { (dof, value) -> reactions.putScalar(dof.toLong(), 0, value) }   // Set Known Values
        return reactions.getRows(*keptDOFs)                                                             // Only retain desired DOFs
    }

    private fun calcFullU(
        reducedU: INDArray,
        keptDOFs: IntArray,
    ): INDArray {
        val sortedDOFsAsc = keptDOFs.sorted()  // To have indices correlate with reducedU
        val fullU = Nd4j.zeros(2*nodes.count, 1)

        // Incorporates constraint-provided values
        constraints
            .map { nodes.getDOF(it.dist, it.type) to it.value }
            .forEach { (dof, value) -> fullU.putScalar(dof.toLong(), 0, value) }

        // Incorporates reducedU-provided values
        sortedDOFsAsc.forEachIndexed { index, dof ->
            val value = reducedU.getDouble(index)
            fullU.putScalar(dof.toLong(), 0, value)
        }

        return fullU
    }

    override fun solve(): Pair<INDArray, INDArray> {
        val mutatingK = assembleGlobalK()
        val globalK = mutatingK.toINDArray()  // Done now because K is mutated later

        // Reduced & Kept DOFs
        val reducedDOFsDesc = calcReducedDOFsDesc()
        val keptDOFs = calcKeptDOFs(reducedDOFsDesc)

        // Performing Reductions
        val reducedK = reducedK(mutatingK, reducedDOFsDesc) // mutates mutatingK
        val reducedF = reducedReactions(keptDOFs)

        // Solve
        val reducedU = Nd4j.linalg.solve(reducedK, reducedF)

        // Generate Full Displacements
        val fullU = calcFullU(reducedU, keptDOFs)

        // Generate Full Displacements
        val fullF = globalK.mmul(fullU)

        return fullF to fullU
    }

    // The multipliers are useful for converting to other units. This does NOT impact the position node units
    override fun generateBeamData(
        fullU: INDArray,
        shearMultiplier: Double,
        momentMultiplier: Double,
        positionMultiplier: Double,
        displacementMultiplier: Double,
    ): List<String> {
        val data = mutableListOf("position,shear,moment,displacement,angle")

        kElementList.forEachIndexed { index, k ->
            val startDOF = 2*index
            val u = fullU.getRows(startDOF, startDOF + 1, startDOF + 2, startDOF + 3)
            val f = k.mmul(u)

            val node1V = f.getDouble(0)*shearMultiplier     // Per convention, up+
            val node2V = -f.getDouble(2)*shearMultiplier    // Per convention, up-
            val node1M = -f.getDouble(1)*momentMultiplier   // Per convention, CCW-
            val node2M = f.getDouble(3)*momentMultiplier    // Per convention, CCW+
            val node1Pos = nodes.getDistFromDOF(startDOF)*positionMultiplier
            val node2Pos = nodes.getDistFromDOF(startDOF+2)*positionMultiplier
            val node1w = u.getDouble(0)*displacementMultiplier
            val node2w = u.getDouble(2)*displacementMultiplier
            val node1Theta = u.getDouble(1)
            val node2Theta = u.getDouble(3)

            data.add("$node1Pos,$node1V,$node1M,$node1w,$node1Theta")
            data.add("$node2Pos,$node2V,$node2M,$node2w,$node2Theta")
        }
        return data
    }


    inner class NodeData(stepSize: Double) {
        private val nodeLocations: List<Double>
        private val nodeIndexMap: Map<Double, Int>
        val elementLengthMap: Map<Int, Double>

        init {
            val baseNodes = List(targetElementCount + 1) { stepSize * it }
            nodeLocations = (baseNodes + constraints.map(Constraint::dist) + knownExternalLoads.map(Constraint::dist))
                .toSet()        // unique
                .sorted()       // ascending
            nodeIndexMap = nodeLocations
                .withIndex()
                .associate { it.value to it.index }
            elementLengthMap = nodeLocations
                .mapNeighboursIndexed { i, d1, d2 -> i to (d2 - d1) }
                .associate { it.first to it.second }


        }

        val count = nodeLocations.size

        fun getDistFromDOF(dof: Int): Double {
            val node = if (dof % 2 == 0) dof/2  // Displacement DOF
            else (dof-1)/2          // Rotation DOF
            return nodeLocations[node]
        }

        fun getDOF(dist: Double, type: Constraint.Type) = when (type) { // f(x) = 2x + a
            Constraint.Type.DISPLACEMENT -> nodeIndexMap[dist]?.times(2)
            Constraint.Type.ROTATION -> nodeIndexMap[dist]?.times(2)?.plus(1)
        } ?: error("Distance $dist not found in nodeLocations.")
    }
}