package simplebeam

import common.Constraint
import common.SectionProperties

object SimplerBeamHelper {

    // Helpful Beam Generator Functions

    fun build(
        length: Double,
        targetElementCount: Int,
        sectionProperties: SectionProperties,
        constraints: List<Constraint>,
        knownExternalLoads: List<Constraint>,
        kElementType: (SectionProperties, Double) -> List<List<Double>>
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
        sectionProperties: SectionProperties,
        constraints: List<Constraint>,
        knownExternalLoads: List<Constraint>,
        kElementType: (SectionProperties, Double) -> List<List<Double>>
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
}