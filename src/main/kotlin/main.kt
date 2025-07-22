import SimpleBeam.Constraint.*
import org.nd4j.linalg.api.ndarray.INDArray
import org.nd4j.linalg.factory.Nd4j
import java.nio.file.Paths
import kotlin.math.abs
import kotlin.math.pow

val eulerKElement = { m: SimpleBeam.SectionProperties, l: Double ->
    val z = m.e*m.i / l.pow(3)

    listOf(
        listOf(z*12.0, z*6.0*l, z*-12.0, z*6.0*l),
        listOf(z*6.0*l, z*4.0*l.pow(2), z*-6.0*l, z*2.0*l.pow(2)),
        listOf(z*-12.0, z*-6.0*l, z*12.0, z*-6.0*l),
        listOf(z*6.0*l, z*2.0*l.pow(2), z*-6.0*l, z*4.0*l.pow(2)),
    )
}

val myTimoshenkoKElement = { m: SimpleBeam.SectionProperties, l: Double ->
    val GA = m.g*m.a
    val GAdiv2 = GA/2.0
    val GAdivL = GA/l
    val EIdivL = m.e*m.i/l

    listOf(
        listOf(GAdivL, GAdiv2, -GAdivL, GAdiv2),
        listOf(GAdiv2, EIdivL + GA*l/3.0, -GAdiv2, -EIdivL + GA*l/6.0),
        listOf(-GAdivL, -GAdiv2, GAdivL, -GAdiv2),
        listOf(GAdiv2, -EIdivL + GA*l/6.0, -GAdiv2, EIdivL + GA*l/3.0)
    )
}

val myTimoshenkoKElementWithK = { m: SimpleBeam.SectionProperties, l: Double ->
    val k = 5.0/6.0

    val kGA = k*m.g*m.a
    val kGAdiv2 = kGA/2.0
    val kGAdivL = kGA/l
    val EIdivL = m.e*m.i/l

    listOf(
        listOf(kGAdivL, kGAdiv2, -kGAdivL, kGAdiv2),
        listOf(kGAdiv2, EIdivL + kGA*l/3.0, -kGAdiv2, -EIdivL + kGA*l/6.0),
        listOf(-kGAdivL, -kGAdiv2, kGAdivL, -kGAdiv2),
        listOf(kGAdiv2, -EIdivL + kGA*l/6.0, -kGAdiv2, EIdivL + kGA*l/3.0)
    )
}

val suggestedTimoshenkoKElement = { m: SimpleBeam.SectionProperties, l: Double ->
    val k = 5.0/6.0

    val kGA = k*m.g*m.a
    val kGAdiv2 = kGA/2.0
    val kGAdivL = kGA/l
    val EIdivL = m.e*m.i/l

    listOf(
        listOf(kGAdivL, kGAdiv2, -kGAdivL, kGAdiv2),
        listOf(kGAdiv2, EIdivL + kGA*l/4.0, -kGAdiv2, -EIdivL + kGA*l/4.0),
        listOf(-kGAdivL, -kGAdiv2, kGAdivL, -kGAdiv2),
        listOf(kGAdiv2, -EIdivL + kGA*l/4.0, -kGAdiv2, EIdivL + kGA*l/4.0)
    )
}


fun main() {
    // IMPORTANT
    Nd4j.setDefaultDataTypes(org.nd4j.linalg.api.buffer.DataType.DOUBLE, org.nd4j.linalg.api.buffer.DataType.DOUBLE)

    // Establishing Problem (define using kN and mm)
    val length = 5000.0
    val sectionPropertiesWood = run {
        // Rectangle
        val b = 3000.0  // mm
        val h = 105.0  // mm

        // Using kN and mm
        SimpleBeam.SectionProperties(
            e = 14.740,
            i = b*h.pow(3)/12,
            g = 0.94336,
            a = b*h,
        )
    }

    val constraints = listOf(
        SimpleBeam.Constraint(Type.DISPLACEMENT, 0.0, 0.0),
        SimpleBeam.Constraint(Type.ROTATION, 0.0, 0.0),
    )
    val knownExternalLoads = listOf(
        SimpleBeam.Constraint(Type.DISPLACEMENT, length, -100.0)
    )

    // Actions

    // Suggested Improved Timoshenko
    val timoshenkoImproved = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, suggestedTimoshenkoKElement)
    determineInternalNodalValuesIntoCSV(timoshenkoImproved, "suggested.csv")

    // Euler
    val euler = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, eulerKElement)
    determineInternalNodalValuesIntoCSV(euler, "euler.csv")
}


// Helpful Beam Generator Functions


fun generateSimpleBeam(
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

fun generateSimpleBeamForConvergence(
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


fun findConvergence(element: (targetElementCount: Int) -> SimpleBeam, percentDiffLimit: Double) {
    var iteration = 1
    var prevDisplacement = 0.0

    while (true) {
        val elementCount = 2.0.pow(iteration).toInt()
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
}

fun determineInternalNodalValuesIntoCSV(beam: SimpleBeam, filename: String = "data.csv", fullU: INDArray? = null) {
    val trueFullU = fullU ?: beam.solve().second
    writeToDesktopCsv(beam.generateBeamData(trueFullU, momentMultiplier = 1.0e-3), filename)
}

fun printExternalLoadValues(beam: SimpleBeam, fullF: INDArray? = null) {
    val trueFullF = fullF ?: beam.solve().first

    (0..<trueFullF.rows() step 2).forEach { index ->
        println("Node ${index / 2}:")
        println("    Ext. Force: ${trueFullF.getDouble(index)}")
        println("    Ext. Moment: ${trueFullF.getDouble(index + 1)}")
    }
}


// Helper Functions


fun writeToDesktopCsv(lines: List<String>, filename: String = "data.csv") {
    val desktopPath = Paths.get(System.getProperty("user.home"), "Desktop", filename).toFile()
    desktopPath.writeText(lines.joinToString(separator = "\n"))
}

// FUNCTIONS PREVIOUSLY USED
/* For convergence testing

    println("My Timoshenko")
    val timoshenko = generateSimpleBeamForConvergence(length, sectionPropertiesWood,
        constraints, knownExternalLoads, myTimoshenkoKElement)
    findConvergence(timoshenko, percentDiffLimit = 0.1)

    println("\n My Timoshenko (including shear correction factor)")
    val timoshenkoK = generateSimpleBeamForConvergence(length, sectionPropertiesWood,
        constraints, knownExternalLoads, myTimoshenkoKElementWithK)
    findConvergence(timoshenkoK, percentDiffLimit = 0.1)

    println("\n Suggested Improved Timoshenko")
    val timoshenkoImproved = generateSimpleBeamForConvergence(length, sectionPropertiesWood,
        constraints, knownExternalLoads, suggestedTimoshenkoKElement)
    findConvergence(timoshenkoImproved, percentDiffLimit = 0.1)

    println("\n Euler")
    val euler = generateSimpleBeamForConvergence(length, sectionPropertiesWood,
        constraints, knownExternalLoads, eulerKElement)
    findConvergence(euler, percentDiffLimit = 0.1)
 */

/* Determining Which Element I would further explore
// My Timoshenko
    val timoshenko = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, myTimoshenkoKElement)
    determineInternalNodalValuesIntoCSV(timoshenko, "original.csv")

    // My Timoshenko (including shear correction factor)
    val timoshenkoK = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, myTimoshenkoKElementWithK)
    determineInternalNodalValuesIntoCSV(timoshenkoK, "originalPlusK.csv")

    // Suggested Improved Timoshenko
    val timoshenkoImproved = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, suggestedTimoshenkoKElement)
    determineInternalNodalValuesIntoCSV(timoshenkoImproved, "suggested.csv")

    // Euler
    val euler = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, eulerKElement)
    determineInternalNodalValuesIntoCSV(euler, "euler.csv")
 */