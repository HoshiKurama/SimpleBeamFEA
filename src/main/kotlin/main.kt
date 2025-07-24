import org.nd4j.linalg.factory.Nd4j
import threeplyclt.*
import threeplyclt.ThreePlyCLT.Constraint.*
import java.nio.file.Paths
import kotlin.math.pow

val eulerKElement = { m: ThreePlyCLT.SectionProperties, l: Double ->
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

val myTimoshenkoKElement = { m: ThreePlyCLT.SectionProperties, l: Double ->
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

val improvedTimoshenkoKElement = { m: ThreePlyCLT.SectionProperties, l: Double ->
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
    val innerSectionProps = ThreePlyCLT.SectionProperties(
        e = 0.737,
        i = width*(layerHeight.pow(3))/12.0,
        g = 0.10318,
        a = layerHeight * width
    )
    val outerSectionProps = ThreePlyCLT.SectionProperties(
        e = 14.740,
        i = width*(layerHeight.pow(3))/12.0 + layerHeight*width*(layerHeight.pow(2)), // Parallel Axis Theorem
        g = 0.94336,
        a = layerHeight * width,
    )

    // Constrarints
    val constraints = listOf(
        ThreePlyCLT.Constraint(Type.DISPLACEMENT, 0.0, 0.0),
        ThreePlyCLT.Constraint(Type.ROTATION, 0.0, 0.0),
    )
    val knownExternalLoads = listOf(
        ThreePlyCLT.Constraint(Type.DISPLACEMENT, length, -100.0)
    )

    // Actions Specific to Check
    //testingConvergence(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)

    val myTimoshenko = ThreePlyCLT(
        length = length,
        outerLayer = ThreePlyCLT.Layer(outerSectionProps, myTimoshenkoKElement),
        innerLayer = ThreePlyCLT.Layer(innerSectionProps, myTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
        targetElementCount = 800
    )
    val euler = ThreePlyCLT(
        length = length,
        outerLayer = ThreePlyCLT.Layer(outerSectionProps, eulerKElement),
        innerLayer = ThreePlyCLT.Layer(innerSectionProps, eulerKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
        targetElementCount = 800
    )

    determineInternalNodalValuesIntoCSV(myTimoshenko)
    determineInternalNodalValuesIntoCSV(euler)
}

// Testing Functions

fun testingConvergence(
    length: Double,
    innerSectionProps: ThreePlyCLT.SectionProperties,
    outerSectionProps: ThreePlyCLT.SectionProperties,
    constraints: List<ThreePlyCLT.Constraint>,
    knownExternalLoads: List<ThreePlyCLT.Constraint>,
) {
    val myTimoshenkoGen = ThreePlyCLTHelper.buildForConvergence(
        length = length,
        outerLayer = ThreePlyCLT.Layer(outerSectionProps, myTimoshenkoKElement),
        innerLayer = ThreePlyCLT.Layer(innerSectionProps, myTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
    )
    val improvedTimoshenkoGen = ThreePlyCLTHelper.buildForConvergence(
        length = length,
        outerLayer = ThreePlyCLT.Layer(outerSectionProps, improvedTimoshenkoKElement),
        innerLayer = ThreePlyCLT.Layer(innerSectionProps, improvedTimoshenkoKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
    )
    val eulerGen = ThreePlyCLTHelper.buildForConvergence(
        length = length,
        outerLayer = ThreePlyCLT.Layer(outerSectionProps, eulerKElement),
        innerLayer = ThreePlyCLT.Layer(innerSectionProps, eulerKElement),
        constraints = constraints,
        knownExternalLoads = knownExternalLoads,
    )

    // Convergence
    println("My Timoshenko Formulation")
    sampleElementVSEndDisplacement(myTimoshenkoGen, "My_Timoshenko_Disp_Convergence.csv")

    /*
    println("\n Improved Timoshenko Formulation")
    sampleElementVSEndDisplacement(improvedTimoshenkoGen, "Improved_Timoshenko_Disp_Convergence.csv")

     */

    println("\nEuler")
    findConvergence(eulerGen, 0.01, "Euler_Disp_Convergence.csv") { it } // Exact solution should immediately converge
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
        constraints, knownExternalLoads, improvedTimoshenkoKElement)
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
        constraints, knownExternalLoads, improvedTimoshenkoKElement)
    determineInternalNodalValuesIntoCSV(timoshenkoImproved, "suggested.csv")

    // Euler
    val euler = generateSimpleBeam(length, 1024, sectionPropertiesWood,
        constraints, knownExternalLoads, eulerKElement)
    determineInternalNodalValuesIntoCSV(euler, "euler.csv")
 */