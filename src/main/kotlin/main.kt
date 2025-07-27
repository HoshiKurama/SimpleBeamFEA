import common.Constraint
import common.Constraint.*
import common.SectionProperties
import org.nd4j.linalg.factory.Nd4j
import common.Beam
import common.Layer
import org.nd4j.linalg.api.ndarray.INDArray
import threeplyclt.ThreePlyCLT
import threeplyclt.ThreePlyCLTHelper
import java.nio.file.Paths
import kotlin.math.abs
import kotlin.math.pow

val eulerKElement = { m: SectionProperties, l: Double ->
    val ei = m.e * m.i
    val twelveEIdivL3 = 12.0 * ei / l.pow(3)
    val sixEIdivL2 = 6.0 * ei / l.pow(2)
    val fourEIdivL = 4.0 * ei / l
    val twoEIdivL = 2.0 * ei / l

    listOf(
        listOf(twelveEIdivL3, sixEIdivL2, -twelveEIdivL3, sixEIdivL2),
        listOf(sixEIdivL2, fourEIdivL, -sixEIdivL2, twoEIdivL),
        listOf(-twelveEIdivL3, -sixEIdivL2, twelveEIdivL3, -sixEIdivL2),
        listOf(sixEIdivL2, twoEIdivL, -sixEIdivL2, fourEIdivL)
    )
}

val myTimoshenkoKElement = { m: SectionProperties, l: Double ->
    val k = 5.0/6.0

    val kGA = k*m.g*m.a
    val kGAdiv2 = kGA/2.0
    val kGAdivL = kGA/l
    val kEIdivL = m.e*m.i/l

    listOf(
        listOf(kGAdivL, kGAdiv2, -kGAdivL, kGAdiv2),
        listOf(kGAdiv2, kEIdivL + kGA*l/3.0, -kGAdiv2, -kEIdivL + kGA*l/6.0),
        listOf(-kGAdivL, -kGAdiv2, kGAdivL, -kGAdiv2),
        listOf(kGAdiv2, -kEIdivL + kGA*l/6.0, -kGAdiv2, kEIdivL + kGA*l/3.0)
    )
}

val alternateTimoshenkoKElement = { m: SectionProperties, l: Double ->
    val k = 5.0/6.0

    val kGA = k*m.g*m.a
    val kGAdiv2 = kGA/2.0
    val kGAdivL = kGA/l
    val kEIdivL = m.e*m.i/l

    listOf(
        listOf(kGAdivL, kGAdiv2, -kGAdivL, kGAdiv2),
        listOf(kGAdiv2, kEIdivL + kGA*l/4.0, -kGAdiv2, -kEIdivL + kGA*l/4.0),
        listOf(-kGAdivL, -kGAdiv2, kGAdivL, -kGAdiv2),
        listOf(kGAdiv2, -kEIdivL + kGA*l/4.0, -kGAdiv2, kEIdivL + kGA*l/4.0)
    )
}


fun main() {
    // IMPORTANT
    Nd4j.setDefaultDataTypes(org.nd4j.linalg.api.buffer.DataType.DOUBLE, org.nd4j.linalg.api.buffer.DataType.DOUBLE)

    // Establishing Problem (define using kN and mm)
    val length = 5000.0
    val width = 3000.0
    val layerHeight = 35.0 // Assuming all layers equal thickness (105/3 = 35)

    // Section Properties
    val innerSectionProps = SectionProperties(
        e = 0.737,
        i = width*(layerHeight.pow(3))/12.0,
        g = 0.10318,
        a = layerHeight * width
    )
    val outerSectionProps = SectionProperties(
        e = 14.740,
        i = width*(layerHeight.pow(3))/12.0 + layerHeight*width*(layerHeight.pow(2)), // Parallel Axis Theorem
        g = 0.94336,
        a = layerHeight * width,
    )

    // Constrarints
    val constraints = listOf(
        Constraint(Type.DISPLACEMENT, 0.0, 0.0),
        Constraint(Type.ROTATION, 0.0, 0.0),
    )
    val knownExternalLoads = listOf(
        Constraint(Type.DISPLACEMENT, length, -100.0)
    )

    // Actions Specific to Check
    //testingConvergence(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)
    //generatePartAPart1CSVs(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)
    //generatePartAPart2CSVs(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)
}

// Functions for generating report data

fun testingConvergence(
    length: Double,
    innerSectionProps: SectionProperties,
    outerSectionProps: SectionProperties,
    constraints: List<Constraint>,
    knownExternalLoads: List<Constraint>,
) {
    val myTimoshenkoGen = ThreePlyCLTHelper.buildForConvergence(
        length = length,
        outerLayer = Layer(outerSectionProps, myTimoshenkoKElement),
        innerLayer = Layer(innerSectionProps, myTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
    )
    val improvedTimoshenkoGen = ThreePlyCLTHelper.buildForConvergence(
        length = length,
        outerLayer = Layer(outerSectionProps, alternateTimoshenkoKElement),
        innerLayer = Layer(innerSectionProps, alternateTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
    )

    // Convergence
    println("My Timoshenko Formulation")
    sampleElementVSEndDisplacement(myTimoshenkoGen, "My_Timoshenko_Disp_Convergence.csv")

    println("\n Improved Timoshenko Formulation")
    sampleElementVSEndDisplacement(improvedTimoshenkoGen, "Improved_Timoshenko_Disp_Convergence.csv")
}

fun generatePartAPart1CSVs(
    length: Double,
    innerSectionProps: SectionProperties,
    outerSectionProps: SectionProperties,
    constraints: List<Constraint>,
    knownExternalLoads: List<Constraint>,
) {
    val myTimoshenkoGen = ThreePlyCLTHelper.buildForConvergence(
        length = length,
        outerLayer = Layer(outerSectionProps, myTimoshenkoKElement),
        innerLayer = Layer(innerSectionProps, myTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
    )

    // Generates Part 1 Results
    val elements = listOf(10, 100, 1000)
    val fileNames = elements.map { "DerivedTimoshenko-$it-Elements.csv" }
    elements
        .map(myTimoshenkoGen)
        .mapIndexed { index, threePlyCLT -> determineInternalNodalValuesIntoCSV(threePlyCLT, fileNames[index]) }
}

fun generatePartAPart2CSVs(
    length: Double,
    innerSectionProps: SectionProperties,
    outerSectionProps: SectionProperties,
    constraints: List<Constraint>,
    knownExternalLoads: List<Constraint>,
) {
    val targetElementCount = 20

    val myTimoshenko = ThreePlyCLT(
            length = length,
            outerLayer = Layer(outerSectionProps, myTimoshenkoKElement),
            innerLayer = Layer(innerSectionProps, myTimoshenkoKElement),
            constraints = constraints,
            knownExternalLoads = knownExternalLoads,
            targetElementCount = targetElementCount,
        )
    val alternateTimoshenko = ThreePlyCLT(
        length = length,
        outerLayer = Layer(outerSectionProps, alternateTimoshenkoKElement),
        innerLayer = Layer(innerSectionProps, alternateTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
        targetElementCount = targetElementCount,
    )

    determineInternalNodalValuesIntoCSV(myTimoshenko, "DerivedTimoshenko-20Elements.csv")
    determineInternalNodalValuesIntoCSV(alternateTimoshenko, "AlternateTimoshenko-20Elements.csv")
}

// Operations

fun findConvergence(
    element: (targetElementCount: Int) -> Beam,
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

    // Write Results File
    writeToDesktopCsv(endDisplacements, fileName)
}

fun sampleElementVSEndDisplacement(
    element: (targetElementCount: Int) -> Beam,
    fileName: String = "convergence.csv",
) {
    val endDisplacements = mutableListOf("elements,w")

    val samplePoints = listOf(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 30, 40, 50, 100, 200, 300, 500, 800, 1000)
    samplePoints.forEach { elementCount ->
        println("$elementCount") //Note: Just to watch progress

        val beam = element(elementCount)
        val (_, fullU) = beam.solve()
        val endDisplacement = fullU.getDouble(fullU.rows()-2)
        endDisplacements.add("$elementCount,$endDisplacement")
    }

    // Write Results File
    writeToDesktopCsv(endDisplacements, fileName)
}

fun determineInternalNodalValuesIntoCSV(beam: Beam, filename: String = "data.csv", fullU: INDArray? = null) {
    val trueFullU = fullU ?: beam.solve().second
    writeToDesktopCsv(beam.generateBeamData(trueFullU, momentMultiplier = 1.0e-3), filename)
}

fun printExternalLoadValues(
    beam: Beam,
    fullF: INDArray? = null,
    forceMultiplier: Double = 1.0,
    momentMultiplier: Double = 1.0,
) {
    val trueFullF = fullF ?: beam.solve().first

    val leftForce = trueFullF.getDouble(0) * forceMultiplier
    val leftMoment = trueFullF.getDouble(1) * momentMultiplier
    val rightForce = trueFullF.getDouble(trueFullF.rows()-2) * forceMultiplier
    val rightMoment = trueFullF.getDouble(trueFullF.rows()-1) * momentMultiplier

    println("   Left Side:")
    println("       F = $leftForce Upwards")
    println("       M = $leftMoment CCW")
    println("   Right Side:")
    println("       F = $rightForce Upwards")
    println("       M = $rightMoment CCW")
}


// Helper Functions

fun writeToDesktopCsv(lines: List<String>, filename: String = "data.csv") {
    val desktopPath = Paths.get(System.getProperty("user.home"), "Desktop", filename).toFile()
    desktopPath.writeText(lines.joinToString(separator = "\n"))
}