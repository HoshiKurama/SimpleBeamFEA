package simplebeam

import org.nd4j.linalg.api.ndarray.INDArray
import writeToDesktopCsv
import kotlin.math.abs
import kotlin.math.pow

object SimplerBeamHelper {

    // Helpful Beam Generator Functions

    fun build(
        length: Double,
        targetElementCount: Int,
        sectionProperties: SimpleBeam.SectionProperties,
        constraints: List<SimpleBeam.Constraint>,
        knownExternalLoads: List<SimpleBeam.Constraint>,
        kElementType: (SimpleBeam.SectionProperties, Double) -> List<List<Double>>
    ): SimpleBeam {
        return SimpleBeam(
            targetElementCount = targetElementCount,
            length = length,
            sectionProps = sectionProperties,
            constraints = constraints,
            knownExternalLoads = knownExternalLoads,
            generateKElement = kElementType
        )
    }

    fun buildForConvergence(
        length: Double,
        sectionProperties: SimpleBeam.SectionProperties,
        constraints: List<SimpleBeam.Constraint>,
        knownExternalLoads: List<SimpleBeam.Constraint>,
        kElementType: (SimpleBeam.SectionProperties, Double) -> List<List<Double>>
    ): (Int) -> SimpleBeam {
        return { elementCount ->
            SimpleBeam(
                targetElementCount = elementCount,
                length = length,
                sectionProps = sectionProperties,
                constraints = constraints,
                knownExternalLoads = knownExternalLoads,
                generateKElement = kElementType
            )
        }
    }


    // Operations


    fun findConvergence(
        element: (targetElementCount: Int) -> SimpleBeam,
        percentDiffLimit: Double,
        elementCountGen: (Int) -> Int = { 2.0.pow(it).toInt() }
    ) {
        var iteration = 1
        var prevDisplacement = 0.0

        while (true) {
            val elementCount = elementCountGen(iteration)
            print("Starting iteration $iteration with $elementCount elements... ")

            val beam = element(elementCount)

            val (_, fullU) = beam.solve()
            val maxDisplacement = fullU.getDouble(fullU.rows()-2)
            println("Complete! Max Displacement (mm): $maxDisplacement")

            // Skip comparison if on first iteration
            if (iteration == 1) {
                // Skip comparison if on first iteration
                iteration++
                prevDisplacement = maxDisplacement
                continue
            }

            // Otherwise perform comparison
            val percentDiff = abs((maxDisplacement-prevDisplacement)/prevDisplacement) *100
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
    }

    fun printExternalLoadValues(beam: SimpleBeam, fullF: INDArray? = null) {
        val trueFullF = fullF ?: beam.solve().first

        (0..<trueFullF.rows() step 2).forEach { index ->
            println("Node ${index / 2}:")
            println("    Ext. Force: ${trueFullF.getDouble(index)}")
            println("    Ext. Moment: ${trueFullF.getDouble(index + 1)}")
        }
    }
}

fun determineInternalNodalValuesIntoCSV(beam: SimpleBeam, filename: String = "data.csv", fullU: INDArray? = null) {
    val trueFullU = fullU ?: beam.solve().second
    writeToDesktopCsv(beam.generateBeamData(trueFullU, momentMultiplier = 1.0e-3), filename)
}