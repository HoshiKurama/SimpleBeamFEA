package threeplyclt

import org.nd4j.linalg.api.ndarray.INDArray
import writeToDesktopCsv
import kotlin.math.abs
import kotlin.math.pow

object ThreePlyCLTHelper {

    // Helpful Generator Functions

    fun buildForConvergence(
        length: Double,
        outerLayer: ThreePlyCLT.Layer,
        innerLayer: ThreePlyCLT.Layer,
        constraints: List<ThreePlyCLT.Constraint>,
        knownExternalLoads: List<ThreePlyCLT.Constraint>,
    ): (Int) -> ThreePlyCLT {
        return { elementCount ->
            ThreePlyCLT(
                length = length,
                targetElementCount = elementCount,
                constraints = constraints,
                knownExternalLoads = knownExternalLoads,
                outerLayer = outerLayer,
                innerLayer = innerLayer
            )
        }
    }
}


// Operations

fun findConvergence(
    element: (targetElementCount: Int) -> ThreePlyCLT,
    percentDiffLimit: Double,
    fileName: String = "convergence.csv",
    elementCountGen: (Int) -> Int = { 2.0.pow(it).toInt() }
) {
    var iteration = 1
    var prevDisplacement = 0.0
    val endDisplacements = mutableListOf("elements,w")

    while (true) {
        val elementCount = elementCountGen(iteration)
        print("Starting iteration $iteration with $elementCount elements... ")

        val beam = element(elementCount)

        val (_, fullU) = beam.solve()
        val maxDisplacement = fullU.getDouble(fullU.rows()-2)
        println("Complete! Max Displacement (mm): $maxDisplacement")

        endDisplacements.add("$elementCount,$maxDisplacement")

        // Skip comparison if on first iteration
        if (iteration == 1) {
            // Skip comparison if on first iteration
            iteration++
            prevDisplacement = maxDisplacement
            continue
        }

        // Otherwise perform comparison
        val percentDiff = abs((maxDisplacement-prevDisplacement)/prevDisplacement)*100
        print("    % Diff from prev. iteration: $percentDiff%... ")
        if (percentDiff < percentDiffLimit) {
            println("Value Converged within defined limit! Stopping iterations")
            break
        } else {
            println("Percent Diff limit exceeded! Continuing to next iteration.")
            iteration++
            prevDisplacement = maxDisplacement
        }
    }

    // Write Results File
    writeToDesktopCsv(endDisplacements, fileName)
}

fun sampleElementVSEndDisplacement(
    element: (targetElementCount: Int) -> ThreePlyCLT,
    fileName: String = "convergence.csv",
) {
    val endDisplacements = mutableListOf("elements,w")

    val samplePoints = listOf(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 30, 40, 50, 100, 200, 300, 500, 800, 1000)
    samplePoints.forEach { elementCount ->
        println("$elementCount") //TODO JUST TO WATCH

        val beam = element(elementCount)
        val (_, fullU) = beam.solve()
        val endDisplacement = fullU.getDouble(fullU.rows()-2)
        endDisplacements.add("$elementCount,$endDisplacement")
    }

    // Write Results File
    writeToDesktopCsv(endDisplacements, fileName)
}


// Other

fun printExternalLoadValues(beam: ThreePlyCLT, fullF: INDArray? = null) {
    val trueFullF = fullF ?: beam.solve().first

    (0..<trueFullF.rows() step 2).forEach { index ->
        println("Node ${index / 2}:")
        println("    Ext. Force: ${trueFullF.getDouble(index)}")
        println("    Ext. Moment: ${trueFullF.getDouble(index + 1)}")
    }
}

fun determineInternalNodalValuesIntoCSV(beam: ThreePlyCLT, filename: String = "data.csv", fullU: INDArray? = null) {
    val trueFullU = fullU ?: beam.solve().second
    writeToDesktopCsv(beam.generateBeamData(trueFullU, momentMultiplier = 1.0e-3), filename)
}