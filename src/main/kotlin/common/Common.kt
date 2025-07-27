package common

import org.nd4j.linalg.api.ndarray.INDArray

class SectionProperties(
    val e: Double,
    val i: Double,
    val g: Double,
    val a: Double,
)

data class Constraint(val type: Type, val dist: Double, val value: Double) {
    enum class Type { DISPLACEMENT, ROTATION }
}

data class Layer(
    val section: SectionProperties,
    val generateKElement: (SectionProperties, elementLength: Double) -> List<List<Double>>
)

interface Beam {
    fun solve(): Pair<INDArray, INDArray>
    fun generateBeamData(
        fullU: INDArray,
        shearMultiplier: Double = 1.0,
        momentMultiplier: Double = 1.0,
        positionMultiplier: Double = 1.0,
        displacementMultiplier: Double = 1.0,
    ): List<String>
}