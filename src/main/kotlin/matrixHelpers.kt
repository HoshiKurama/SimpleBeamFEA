import org.nd4j.linalg.api.ndarray.INDArray
import org.nd4j.linalg.factory.Nd4j
import space.kscience.kmath.linear.*
import space.kscience.kmath.operations.algebra
import space.kscience.kmath.structures.Float64Buffer

fun List<List<Double>>.toINDArray(): INDArray {
    val flat = Array(size) { this[it].toDoubleArray() }
    return Nd4j.create(flat)
}