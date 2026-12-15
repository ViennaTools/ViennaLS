#include <lsDomain.hpp>
#include <lsGeometries.hpp>
#include <lsMakeGeometry.hpp>
#include <lsOxidationModel.hpp>
#include <lsOxidationPresets.hpp>
#include <lsTestAsserts.hpp>

#include <cmath>

namespace ls = viennals;

template <int D>
ls::SmartPointer<ls::OxidationDiffusion<double, D>> makeOxidationSolve(
    const ls::SmartPointer<ls::Domain<double, D>> &reactionInterface,
    const ls::SmartPointer<ls::Domain<double, D>> &ambientInterface,
    ls::OxidationParameters parameters, const viennahrle::Index<D> &minIndex,
    const viennahrle::Index<D> &maxIndex) {
  auto oxidation = ls::OxidationDiffusion<double, D>::New(
      reactionInterface, ambientInterface, parameters);
  oxidation->setSolveBounds(minIndex, maxIndex);
  oxidation->apply();
  return oxidation;
}

int main() {
  constexpr int D = 2;
  constexpr double gridDelta = 1.;
  constexpr double extent = 8.;
  constexpr double oxideThickness = 6.;

  double bounds[2 * D] = {-extent, extent, -1., oxideThickness + 1.};
  ls::Domain<double, D>::BoundaryType boundaryCons[D];
  boundaryCons[0] = ls::Domain<double, D>::BoundaryType::REFLECTIVE_BOUNDARY;
  boundaryCons[1] = ls::Domain<double, D>::BoundaryType::INFINITE_BOUNDARY;

  auto reactionInterface =
      ls::Domain<double, D>::New(bounds, boundaryCons, gridDelta);
  auto ambientInterface =
      ls::Domain<double, D>::New(bounds, boundaryCons, gridDelta);

  const ls::VectorType<double, D> reactionOrigin{0., 0.};
  const ls::VectorType<double, D> ambientOrigin{0., oxideThickness};
  const ls::VectorType<double, D> normal{0., 1.};

  ls::MakeGeometry<double, D>(reactionInterface,
                              ls::Plane<double, D>::New(reactionOrigin, normal))
      .apply();
  ls::MakeGeometry<double, D>(ambientInterface,
                              ls::Plane<double, D>::New(ambientOrigin, normal))
      .apply();

  ls::OxidationParameters parameters;
  parameters.diffusionCoefficient = 1.;
  parameters.reactionRate = 1.;
  parameters.transferCoefficient = 1.;
  parameters.equilibriumConcentration = 1.;
  parameters.expansionCoefficient = 2.27;
  parameters.maxIterations = 20000;
  parameters.tolerance = 1e-10;
  parameters.maxGridPoints = 100000;

  // Wet oxidation at 1000 °C on (100) (Deal 1978): B/2 = 0.1577 µm²/hr,
  // B/A = 0.7444 µm/hr; oxide viscosity 1.1e10 Pa·hr.
  const auto wetPreset = ls::OxidationPresets::wet1000CDealGrove100();
  VC_TEST_ASSERT(std::abs(wetPreset.diffusionCoefficient - 0.1577) < 1e-4)
  VC_TEST_ASSERT(std::abs(wetPreset.reactionRate - 0.7444) < 1e-4)
  VC_TEST_ASSERT(wetPreset.reactionActivationVolume > 0.)
  const auto oxidePreset = ls::OxidationPresets::oxideMechanics1000C(0.25);
  VC_TEST_ASSERT(std::abs(oxidePreset.viscosity / 1.1e10 - 1.) < 1e-12)
  VC_TEST_ASSERT(std::abs(oxidePreset.stressTimeStep - 0.25) < 1e-12)
  const auto maskPreset = ls::OxidationPresets::siliconNitrideMask1000C();
  VC_TEST_ASSERT(maskPreset.youngModulus > 0.)

  auto autoBoundedOxidation = ls::OxidationDiffusion<double, D>::New(
      reactionInterface, ambientInterface, parameters);
  autoBoundedOxidation->apply();
  VC_TEST_ASSERT(autoBoundedOxidation->getNumberOfSolutionNodes() > 0)
  VC_TEST_ASSERT(autoBoundedOxidation->getResidual() < 1e-6)

  auto oxidation = ls::OxidationDiffusion<double, D>::New(
      reactionInterface, ambientInterface, parameters);
  viennahrle::Index<D> minIndex{-8, -1};
  viennahrle::Index<D> maxIndex{8, 7};
  oxidation->setSolveBounds(minIndex, maxIndex);
  oxidation->apply();

  VC_TEST_ASSERT(oxidation->getNumberOfSolutionNodes() > 0)
  VC_TEST_ASSERT(oxidation->getResidual() < 1e-6)

  ls::Vec3D<double> nearReaction{0., 1., 0.};
  ls::Vec3D<double> nearAmbient{0., oxideThickness - 1., 0.};
  ls::Vec3D<double> reactionBoundary{0., 0., 0.};

  const double reactionConcentration =
      oxidation->getConcentration(nearReaction);
  const double ambientConcentration = oxidation->getConcentration(nearAmbient);
  const double reactionBoundaryConcentration =
      oxidation->getReactionBoundaryConcentration(reactionBoundary);

  VC_TEST_ASSERT(reactionConcentration > 0.)
  VC_TEST_ASSERT(reactionBoundaryConcentration > 0.)
  VC_TEST_ASSERT(reactionBoundaryConcentration < reactionConcentration)
  VC_TEST_ASSERT(ambientConcentration > reactionConcentration)
  VC_TEST_ASSERT(ambientConcentration < parameters.equilibriumConcentration)

  const double velocity =
      oxidation->getScalarVelocity(nearReaction, 0, {0., 1., 0.}, 0);
  VC_TEST_ASSERT(velocity > 0.)
  const double boundaryVelocity =
      oxidation->getScalarVelocity(reactionBoundary, 0, {0., 1., 0.}, 0);
  const double expectedBoundaryVelocity =
      parameters.reactionRate * reactionBoundaryConcentration /
      (parameters.oxidantMoleculeDensity * parameters.expansionCoefficient);
  VC_TEST_ASSERT(std::abs(boundaryVelocity - expectedBoundaryVelocity) < 1.e-10)

  ls::OxidationDeformationParameters deformationParameters;
  deformationParameters.viscosity = 1e3;
  deformationParameters.mechanicsIterations = 10;

  auto deformation = ls::OxidationDeformation<double, D>::New(
      reactionInterface, ambientInterface, oxidation, parameters,
      deformationParameters);
  deformation->setSolveBounds(minIndex, maxIndex);
  deformation->apply();

  VC_TEST_ASSERT(deformation->getNumberOfSolutionNodes() > 0)
  VC_TEST_ASSERT(std::isfinite(deformation->getResidual()))
  VC_TEST_ASSERT(deformation->getResidual() < 2.)

  // The (gamma-1)/gamma expansion ratio must be checked at the same y location
  // as the deformation boundary velocity: the reaction interface node at y=0.
  // Querying at y=1 vs y=0 uses different concentrations and breaks the ratio.
  const double siliconSpeed = std::abs(
      oxidation->getScalarVelocity(reactionBoundary, 0, {0., 1., 0.}, 0));
  const double ambientSpeed = std::abs(
      deformation->getVectorVelocity(reactionBoundary, 0, {0., 1., 0.}, 0)[1]);
  const double oxidePressure = deformation->getPressure(nearReaction);
  const auto stressTensor = deformation->getStressTensor(nearReaction);
  const double vonMisesStress = deformation->getVonMisesStress(nearReaction);
  VC_TEST_ASSERT(std::isfinite(oxidePressure))
  VC_TEST_ASSERT(std::abs(oxidePressure) > 0.)
  VC_TEST_ASSERT(std::isfinite(stressTensor[0]))
  VC_TEST_ASSERT(std::isfinite(stressTensor[4]))
  VC_TEST_ASSERT(std::isfinite(vonMisesStress))
  VC_TEST_ASSERT(vonMisesStress >= 0.)

  const double ambientFraction = ambientSpeed / (ambientSpeed + siliconSpeed);
  const double siliconFraction = siliconSpeed / (ambientSpeed + siliconSpeed);
  const double expectedAmbientFraction =
      (parameters.expansionCoefficient - 1.) / parameters.expansionCoefficient;
  const double expectedSiliconFraction = 1. / parameters.expansionCoefficient;

  VC_TEST_ASSERT(std::abs(ambientFraction - expectedAmbientFraction) < 0.03)
  VC_TEST_ASSERT(std::abs(siliconFraction - expectedSiliconFraction) < 0.03)

  auto maskInterface =
      ls::Domain<double, D>::New(bounds, boundaryCons, gridDelta);
  double maskMin[D] = {2., -1.};
  double maskMax[D] = {extent, oxideThickness + 1.};
  ls::MakeGeometry<double, D>(maskInterface,
                              ls::Box<double, D>::New(maskMin, maskMax))
      .apply();

  auto maskedOxidation = ls::OxidationDiffusion<double, D>::New(
      reactionInterface, ambientInterface, parameters);
  maskedOxidation->setMaskInterface(maskInterface, -1);
  maskedOxidation->setSolveBounds(minIndex, maxIndex);
  maskedOxidation->apply();

  VC_TEST_ASSERT(maskedOxidation->getNumberOfSolutionNodes() <
                 oxidation->getNumberOfSolutionNodes())
  const ls::Vec3D<double> nearMaskedAmbient{-1., oxideThickness - 1., 0.};
  VC_TEST_ASSERT(maskedOxidation->getConcentration(nearMaskedAmbient) > 0.)

  // The mask joins the mechanics as a linear-elastic nitride body.
  ls::OxidationDeformationParameters maskedDeformationParameters =
      deformationParameters;
  maskedDeformationParameters.nitrideYoungModulus = 1e5;
  auto maskedDeformation = ls::OxidationDeformation<double, D>::New(
      reactionInterface, ambientInterface, maskedOxidation, parameters,
      maskedDeformationParameters);
  maskedDeformation->setMaskInterface(maskInterface, -1);
  maskedDeformation->setSolveBounds(minIndex, maxIndex);
  maskedDeformation->apply();
  VC_TEST_ASSERT(maskedDeformation->getNumberOfSolutionNodes() > 0)
  VC_TEST_ASSERT(std::isfinite(maskedDeformation->getResidual()))
  const auto nitrideVelocity = maskedDeformation->getMaterialVelocity(
      {extent - 2., oxideThickness * 0.5, 0.}, true);
  VC_TEST_ASSERT(std::isfinite(nitrideVelocity[0]) &&
                 std::isfinite(nitrideVelocity[1]))

  ls::OxidationParameters stressParameters = parameters;
  stressParameters.reactionActivationVolume = 1e-29;
  auto stressOxidation = ls::OxidationDiffusion<double, D>::New(
      reactionInterface, ambientInterface, stressParameters);
  stressOxidation->setSolveBounds(minIndex, maxIndex);
  stressOxidation->apply();
  const double unstressedRate =
      stressOxidation->getEffectiveReactionRate(nearReaction);
  // The reaction responds to the stress normal to the interface, not to
  // the pressure: a hydrostatic pressure alone leaves it unchanged, normal
  // compression suppresses it, and normal tension does not enhance it.
  stressOxidation->setPressure(nearReaction, 1e9);
  VC_TEST_ASSERT(stressOxidation->getEffectiveReactionRate(nearReaction) ==
                 unstressedRate)
  std::array<double, 9> compression{};
  compression[0] = compression[4] = compression[8] = -1e9;
  stressOxidation->setStress(nearReaction, compression);
  const double compressedRate =
      stressOxidation->getEffectiveReactionRate(nearReaction);
  VC_TEST_ASSERT(compressedRate < unstressedRate)
  std::array<double, 9> tension{};
  tension[0] = tension[4] = tension[8] = 1e9;
  stressOxidation->setStress(nearReaction, tension);
  VC_TEST_ASSERT(stressOxidation->getEffectiveReactionRate(nearReaction) ==
                 unstressedRate)

  auto looseParameters = parameters;
  looseParameters.tolerance = 1e-7;
  auto looseOxidation = makeOxidationSolve<D>(
      reactionInterface, ambientInterface, looseParameters, minIndex, maxIndex);
  auto tightParameters = parameters;
  tightParameters.tolerance = 1e-11;
  auto tightOxidation = makeOxidationSolve<D>(
      reactionInterface, ambientInterface, tightParameters, minIndex, maxIndex);
  const double looseVelocity =
      looseOxidation->getScalarVelocity(nearReaction, 0, {0., 1., 0.}, 0);
  const double tightVelocity =
      tightOxidation->getScalarVelocity(nearReaction, 0, {0., 1., 0.}, 0);
  VC_TEST_ASSERT(std::abs(looseVelocity - tightVelocity) /
                     std::max(std::abs(tightVelocity), 1e-12) <
                 1e-3)

  auto regularizedParameters = parameters;
  regularizedParameters.minBoundaryDistance = 1e-3;
  auto regularizedOxidation =
      makeOxidationSolve<D>(reactionInterface, ambientInterface,
                            regularizedParameters, minIndex, maxIndex);
  const double regularizedVelocity =
      regularizedOxidation->getScalarVelocity(nearReaction, 0, {0., 1., 0.}, 0);
  VC_TEST_ASSERT(std::abs(regularizedVelocity - velocity) /
                     std::max(std::abs(velocity), 1e-12) <
                 1e-3)

  ls::OxidationCouplingParameters couplingParameters;
  couplingParameters.maxIterations = 2;
  couplingParameters.tolerance = 1e12;
  auto coupled = ls::OxidationModel<double, D>::New(oxidation, deformation,
                                                    couplingParameters);
  coupled->setSolveBounds(minIndex, maxIndex);
  coupled->apply();
  VC_TEST_ASSERT(coupled->getIterations() < couplingParameters.maxIterations)

  LSTEST_ASSERT_VALID_LS(reactionInterface, double, D)
  LSTEST_ASSERT_VALID_LS(ambientInterface, double, D)

  return 0;
}
