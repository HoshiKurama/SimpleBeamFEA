import SimpleBeam.Constraint.*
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
    val sectionProperties = run {
        // Rectangle
        val b = 3000.0  // mm
        val h = 105.0  // mm

        // Using kN and mm
        SimpleBeam.SectionProperties(
            e = 200.0,
            i = b*h.pow(3)/12,
            g = 79.3,
            a = b*h,
        )
    }
    val constraints = listOf(
        SimpleBeam.Constraint(Type.DISPLACEMENT, 0.0, 0.0),
        SimpleBeam.Constraint(Type.ROTATION, 0.0, 0.0),
    )
    val knownExternalLoads = listOf(
        SimpleBeam.Constraint(Type.DISPLACEMENT, 5000.0, -100.0)
    )

    // Generate Element Function
    val beam = { elementCount: Int ->
        SimpleBeam(
            targetElementCount = elementCount,
            length = length,
            sectionProps = sectionProperties,
            constraints = constraints,
            knownExternalLoads = knownExternalLoads,
            generateKElement = myTimoshenkoKElement
        )
    }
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
        val maxDisplacement = fullU.getDouble(2*elementCount-2)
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

fun determineNodalValuesIntoCSV(beam: SimpleBeam)

fun myDerivedTimoshenkoBeam() {
    // Rectangle
    val b = 3000.0  // mm
    val h = 105.0  // mm

    val a = b*h
    val i = b*h.pow(3)/12

    val timoshenko = SimpleBeam(
        targetElementCount = 64,
        length = 5000.0,
        sectionProps = SimpleBeam.SectionProperties(
            e = 9.87332,
            i = i,
            g = 0.127225,
            a = a,
        ),
        constraints = listOf(
            SimpleBeam.Constraint(Type.DISPLACEMENT, 0.0, 0.0),
            SimpleBeam.Constraint(Type.ROTATION, 0.0, 0.0),
        ),
        knownExternalLoads = listOf(
            SimpleBeam.Constraint(Type.DISPLACEMENT, 5000.0, -100.0)
        ),
        generateKElement = { m, l ->

            listOf(
                listOf(m.g*m.a/l, m.g*m.a/2, -m.g*m.a/l, m.g*m.a/2),
                listOf(m.g*m.a/2, m.e*m.i/l + m.g*m.a*l/3, -m.g*m.a/2, -m.e*m.i/l + m.g*m.a*l/6),
                listOf(-m.g*m.a/l, -m.g*m.a/2, m.g*m.a/l, -m.g*m.a/2),
                listOf(m.g*m.a/2, -m.e*m.i/l + m.g*m.a*l/6, -m.g*m.a/2, m.e*m.i/l + m.g*m.a*l/3)
            )
        }
    )

    val (fullF, fullU) = timoshenko.solve()

    //println("===Internal Forces===")
    timoshenko.generateBeamData(fullU, momentMultiplier = 1.0e-3)
        //.onEach(::println)
        .let { writeToDesktopCsv(it, "timoshenko.csv") }
}

fun eulerBeam() {
    // IMPORTANT
    //Nd4j.setDefaultDataTypes(org.nd4j.linalg.api.buffer.DataType.DOUBLE, org.nd4j.linalg.api.buffer.DataType.DOUBLE)


    // Rectangle
    val b = 3000.0  // mm
    val h = 105.0  // mm

    val a = b*h
    val i = b*h.pow(3)/12

    val euler = SimpleBeam(
        targetElementCount = 64,
        length = 5000.0,
        sectionProps = SimpleBeam.SectionProperties(
            e = 9.87332,
            i = i,
            g = 0.127225,
            a = a,
        ),
        constraints = listOf(
            SimpleBeam.Constraint(Type.DISPLACEMENT, 0.0, 0.0),
            SimpleBeam.Constraint(Type.ROTATION, 0.0, 0.0),
        ),
        knownExternalLoads = listOf(
            SimpleBeam.Constraint(Type.DISPLACEMENT, 5000.0, -100.0)
        ),
        generateKElement = { m, l ->
            val z = m.e*m.i / l.pow(3)

            listOf(
                listOf(z*12.0, z*6.0*l, z*-12.0, z*6.0*l),
                listOf(z*6.0*l, z*4.0*l.pow(2), z*-6.0*l, z*2.0*l.pow(2)),
                listOf(z*-12.0, z*-6.0*l, z*12.0, z*-6.0*l),
                listOf(z*6.0*l, z*2.0*l.pow(2), z*-6.0*l, z*4.0*l.pow(2)),
            )
        }
    )


    val (fullF, fullU) = euler.solve()
    /*
    (0..<fullF.rows() step 2).forEach { index ->
        println("Node ${index/2}:")
        //println("    Displacement: ${fullU.getDouble(index)}")
        //println("    Rotation: ${fullU.getDouble(index+1)}")
        println("    Ext. Force: ${fullF.getDouble(index)}")
        println("    Ext. Moment: ${fullF.getDouble(index+1)}")
    }
     */

    //println("===Internal Forces===")
    euler.generateBeamData(fullU, momentMultiplier = 1.0e-3)
        //.onEach(::println)
        .let { writeToDesktopCsv(it, "euler.csv") }
}

fun writeToDesktopCsv(lines: List<String>, filename: String = "data.csv") {
    val desktopPath = Paths.get(System.getProperty("user.home"), "Desktop", filename).toFile()
    desktopPath.writeText(lines.joinToString(separator = "\n"))
}