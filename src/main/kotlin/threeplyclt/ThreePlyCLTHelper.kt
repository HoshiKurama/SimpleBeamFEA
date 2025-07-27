package threeplyclt

import common.Constraint
import common.Layer
import org.nd4j.linalg.api.ndarray.INDArray
import writeToDesktopCsv
import kotlin.math.abs
import kotlin.math.pow

object ThreePlyCLTHelper {

    // Helpful Generator Functions

    fun buildForConvergence(
        length: Double,
        outerLayer: Layer,
        innerLayer: Layer,
        constraints: List<Constraint>,
        knownExternalLoads: List<Constraint>,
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