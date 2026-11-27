import DocPpt
import Lean.Elab.Command
import Lean.Util.CollectAxioms

#print axioms DocPpt.addAssoc
#print axioms DocPpt.addComm
#print axioms DocPpt.multAssoc
#print axioms DocPpt.multComm
#print axioms DocPpt.leftDistrib
#print axioms DocPpt.rightDistrib
#print axioms DocPpt.starTimes
#print axioms DocPpt.starStar
#print axioms DocPpt.normTimes
#print axioms DocPpt.composeOff
#print axioms DocPpt.coefficientComposition
#print axioms DocPpt.coefficientGauge
#print axioms DocPpt.composeDiag
#print axioms DocPpt.filterOff
#print axioms DocPpt.middleGauge
#print axioms DocPpt.popGauge
#print axioms DocPpt.popGaugeScaled
#print axioms DocPpt.middleGaugeScaled
#print axioms DocPpt.filteredDeterminant
#print axioms DocPpt.signCoherence
#print axioms DocPpt.attenuationNumerator
#print axioms DocPpt.modulusDifference
#print axioms DocPpt.matchedModulus
#print axioms DocPpt.returnProduct
#print axioms DocPpt.edgeBudgetSquare
#print axioms DocPpt.edgeBudgetNonnegative
#print axioms DocPpt.squaredSlack
#print axioms DocPpt.slackNonnegative
#print axioms DocPpt.rearrangement
#print axioms DocPpt.atomFilter
#print axioms DocPpt.atomNorms
#print axioms DocPpt.choiCoherence
#print axioms DocPpt.flippedProductWitness
#print axioms DocPpt.coupledElimination
#print axioms DocPpt.realPlanePhases
#print axioms DocPpt.fourVertexBudget
#print axioms DocPpt.threePhaseProbe
#print axioms DocPpt.qubitFlatObstruction
#print axioms DocPpt.rankOneOuterSectors
#print axioms DocPpt.Kernel.atomKernel
#print axioms DocPpt.Kernel.momentKernel
#print axioms DocPpt.Kernel.populationKernel
#print axioms DocPpt.Kernel.classicalKernel
#print axioms DocPpt.Kernel.edgeKernel
#print axioms DocPpt.Kernel.pptKernel
#print axioms DocPpt.Kernel.hornKernel
#print axioms DocPpt.Kernel.gapPptKernel
#print axioms DocPpt.Kernel.gapProductKernel
#print axioms DocPpt.Kernel.gapObstructionKernel
#print axioms DocPpt.Kernel.tomographyKernel
#print axioms DocPpt.Kernel.familyPolynomialKernel
#print axioms DocPpt.Kernel.coreGapDenominator
#print axioms DocPpt.Kernel.rationalTPKernel
#print axioms DocPpt.Kernel.rationalTPPopulationKernel

-- Fail the build on any transitive kernel dependency outside the two allowed
-- foundational principles, including dependencies introduced by tactics.
open Lean Elab Command in
run_cmd do
  let env ← getEnv
  for (name, info) in env.constants.toList do
    if (`DocPpt).isPrefixOf name && !name.isInternalDetail then
      if let .thmInfo _ := info then
        for dep in ← collectAxioms name do
          unless dep == `propext || dep == `Quot.sound do
            throwError "unexpected kernel dependency {dep} in {name}"
