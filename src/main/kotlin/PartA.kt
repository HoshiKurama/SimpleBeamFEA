import common.Constraint
import common.Constraint.Type
import common.Layer
import common.SectionProperties
import threeplyclt.ThreePlyCLT
import threeplyclt.ThreePlyCLTHelper
import kotlin.math.pow

fun performPartA() {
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
    testingConvergence(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)
    generatePartAPart1CSVs(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)
    generatePartAPart2CSVs(length, innerSectionProps, outerSectionProps, constraints, knownExternalLoads)
}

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