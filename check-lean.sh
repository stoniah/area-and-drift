#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for file in Atomic.lean Area.lean Drift.lean Gap.lean Total.lean SpectrumAC.lean ArcSupport.lean Triple.lean UniqueLaw.lean Lewis.lean LocalLaw.lean Mixing.lean MedianFilter.lean Plucker.lean GraphRegion.lean HaarRank.lean PowerTriple.lean BalancedCycles.lean Chord.lean Crossing.lean SmallPower.lean HaarTriple.lean FiniteGap.lean RankWindow.lean DiskContacts.lean Parabola.lean CollisionLift.lean EdgePhase.lean QuarticKernel.lean QuarticAtomic.lean Resonance.lean GlobalParabola.lean TwoJumps.lean PowerWindow.lean PowerTrace.lean RankPhase.lean EvenJump.lean JumpLadder.lean JumpProgression.lean PowerOrbit.lean PowerLocal.lean ChebJump.lean SparseJump.lean Horizontal.lean FourPlanes.lean ShortRelations.lean ArcParity.lean BlockArea.lean RankOrder.lean RankStability.lean KnotCount.lean BoundaryDefect.lean BarrierSplit.lean EllipticBarrier.lean Interlace.lean ResidueSigns.lean EdgeRoot.lean Roughness.lean PowerCenter.lean VolterraTest.lean Orthant.lean CausalClock.lean SignTrace.lean FractionalTail.lean Angular.lean Reach.lean Recovery.lean GramPower.lean LiftModes.lean WeightedFaces.lean PhaseInverse.lean RankOneSize.lean SignedArc.lean SmallMixtures.lean
do
  echo "Checking $file"
  lake env lean "$file"
done
