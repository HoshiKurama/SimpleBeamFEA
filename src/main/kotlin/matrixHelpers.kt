import org.nd4j.linalg.api.ndarray.INDArray
import org.nd4j.linalg.factory.Nd4j
import space.kscience.kmath.linear.*
import space.kscience.kmath.operations.algebra
import space.kscience.kmath.structures.Float64Buffer

fun matrixOf(vararg entries: List<Double>): Matrix<Double> {
    return Float64ParallelLinearSpace.buildMatrix(
        rows = entries.size,
        columns = entries[0].size,
        initializer = { row, col -> entries[row][col] }
    )
}

fun List<Double>.asVector(): Float64Buffer = Float64ParallelLinearSpace.buildVector(size) { this@asVector[it] }

fun Matrix<Double>.removeRowAndCol(index: Int): Matrix<Double> {
    return Float64LinearSpace.buildMatrix(rowNum - 1, colNum - 1) { i, j ->
        val row = if (i < index) i else i + 1
        val col = if (j < index) j else j + 1
        this@removeRowAndCol[row, col]
    }
}

/*
fun identityMatrix(rows: Int, columns: Int): Matrix<Double> {
    return Float64LinearSpace.buildMatrix(rows, columns) { i, j -> if (i == j) 1.0 else 0.0 }
}
 */

fun Matrix<Double>.inversed(): Matrix<Double> {
    return Double.algebra.linearSpace.lupSolver().inverse(this)
}

fun List<List<Double>>.toINDArray(): INDArray {
    val flat = Array(size) { this[it].toDoubleArray() }
    return Nd4j.create(flat)
}

// Nd4j.solve(reducedK, reducedF)
