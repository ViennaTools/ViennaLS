// Thin-regime law of the diffusion solver (Massoud, Plummer and Irene,
// J. Electrochem. Soc. 132, 2685 (1985), Eq. [9]) against exact solutions.
//
// The reaction rate at the Si front becomes k (1 + E') at the local oxide
// thickness X (the distance from the front crossing to the oxide's outer
// boundary, ambient or mask), chosen so that planar growth follows Eq. [9]:
// the oxidant flux into the Si is k Q C*, Q = 1/(1 + eps) + E,
// eps = k (X/D + 1/h), E = R1 exp(-X/L1) + R2 exp(-X/L2).
// 1. Thickness: a flat film of thickness X0 gives X = X0 at every front
//    point, between grid lines too, in the open and under a mask whose bottom
//    cuts the film thinner; a film tilted to the grid gives its thickness
//    along the normal.  (The distance to the nearest outer crossing alone is
//    up to (dx/2)^2 / 2X too long off the grid lines: 0.4 % at 12.3 nm, 1.2 %
//    at 7.1 nm; the distance to its tangent plane is exact.)
// 2. Front speed of a planar film: the oxidant profile is linear and the
//    solver exact for it, so the speed is the closed 1-D form, Eq. [9]
//    divided by the expansion:  v = k C* Q / (N alpha), with the law, and
//    v = k C* / (N alpha (1 + eps)) without it.
// 3. CFL speeds of a planar film with the law on: the speed that limits the
//    step is, for the Si front, its speed at the actual thickness, and for
//    the free surface the fastest velocity the advection applies there,
//    (alpha - 1) times the front speed.  The velocity fallback more than 4
//    cells from the front (on the surface of the film) carries no
//    thin-regime factor, so it stays at or below k C* / (N alpha).
// 4. Step limit of a planar film: the law's share of the growth rate,
//    k E C* / N, changes by the fraction f per step at
//    dt = f / ((|dE/dX| / Q) dX/dt) = f N / (k C* |dE/dX|), dX/dt = k C* Q / N;
//    no limit with the law off or f = 0.
#include <lsBooleanOperation.hpp>
#include <lsDomain.hpp>
#include <lsMakeGeometry.hpp>
#include <lsOxidationDeformation.hpp>
#include <lsOxidationDiffusion.hpp>
#include <lsOxidationPresets.hpp>
#include <lsTestAsserts.hpp>

#include <cmath>
#include <cstdio>

#include <omp.h>

namespace ls = viennals;

using T = double;
constexpr int D = 2;
using LevelSet = ls::SmartPointer<ls::Domain<T, D>>;

constexpr T gridDelta = 0.0025;
double bounds[2 * D] = {-0.2, 0.2, -0.05, 0.08};
ls::Domain<T, D>::BoundaryType boundaries[D] = {
    ls::Domain<T, D>::BoundaryType::REFLECTIVE_BOUNDARY,
    ls::Domain<T, D>::BoundaryType::INFINITE_BOUNDARY};

LevelSet makePlane(T height, T angle = 0.) {
  // plane through (0, height / cos(angle)) with normal (sin, cos): the
  // distance between two such planes is the difference of their heights
  auto levelSet = LevelSet::New(bounds, boundaries, gridDelta);
  ls::MakeGeometry<T, D>(
      levelSet, ls::Plane<T, D>::New(
                    ls::VectorType<T, D>{T(0), height / std::cos(angle)},
                    ls::VectorType<T, D>{std::sin(angle), std::cos(angle)}))
      .apply();
  return levelSet;
}

ls::OxidationParameters lawParameters(bool on) {
  auto params = ls::OxidationPresets::wet1000CDealGrove100();
  params.velocitySign = -1.;
  params.reactionActivationVolume = 0.;
  params.diffusionActivationVolume = 0.; // stress-free, like Eq. [9]
  params.tolerance = 1e-13;
  params.maxIterations = 100000;
  if (on) {
    params.thinRegimeRatio1 = 3.5;
    params.thinRegimeLength1 = 0.00124;
    params.thinRegimeRatio2 = 2.3;
    params.thinRegimeLength2 = 0.0069;
  }
  return params;
}

void testThickness() {
  const T x0 = 0.0123, xMask = 0.0071;
  // flat film, a mask over x > 0 whose bottom cuts the film to xMask
  {
    auto si = makePlane(0.);
    auto ambient = makePlane(x0);
    auto mask = LevelSet::New(bounds, boundaries, gridDelta);
    double lo[D] = {0., xMask}, hi[D] = {1., 1.};
    ls::MakeGeometry<T, D>(mask, ls::Box<T, D>::New(lo, hi)).apply();
    ls::BooleanOperation<T, D>(ambient, mask,
                               ls::BooleanOperationEnum::RELATIVE_COMPLEMENT)
        .apply();
    auto diffusion =
        ls::OxidationDiffusion<T, D>::New(si, ambient, lawParameters(true));
    diffusion->setMaskInterface(mask, -1);
    diffusion->apply();
    T worstOpen = 0., worstMask = 0.;
    for (T x = -0.15; x <= -0.03; x += 0.0101)
      worstOpen = std::max(
          worstOpen,
          std::abs(diffusion->localOxideThickness({x, 0., 0.}) / x0 - 1.));
    for (T x = 0.03; x <= 0.15; x += 0.0101)
      worstMask = std::max(
          worstMask,
          std::abs(diffusion->localOxideThickness({x, 0., 0.}) / xMask - 1.));
    std::printf("flat film %.1f nm, %.1f nm under the mask: largest thickness "
                "error %.2e / %.2e\n",
                x0 * 1e3, xMask * 1e3, worstOpen, worstMask);
    VC_TEST_ASSERT(worstOpen < 1e-12 && worstMask < 1e-12)
  }
  // film tilted to the grid: thickness along the normal
  {
    const T angle = 0.4;
    auto si = makePlane(0., angle);
    auto ambient = makePlane(x0, angle);
    auto diffusion =
        ls::OxidationDiffusion<T, D>::New(si, ambient, lawParameters(true));
    diffusion->apply();
    T worst = 0.;
    for (T s = -0.12; s <= 0.12; s += 0.0097) {
      // a point of the Si plane
      const T x = s * std::cos(angle), y = -s * std::sin(angle);
      worst = std::max(
          worst,
          std::abs(diffusion->localOxideThickness({x, y, 0.}) / x0 - 1.));
    }
    std::printf("film tilted by %.2f rad: largest thickness error %.2e\n",
                angle, worst);
    VC_TEST_ASSERT(worst < 1e-12)
  }
}

void testFrontSpeed() {
  for (const T x0 : {0.0051, 0.0123, 0.0307}) {
    T speed[2];
    for (int on = 0; on < 2; ++on) {
      const auto params = lawParameters(on);
      auto diffusion = ls::OxidationDiffusion<T, D>::New(makePlane(0.),
                                                         makePlane(x0), params);
      diffusion->apply();
      VC_TEST_ASSERT(diffusion->lastSolveConverged())
      speed[on] = std::abs(
          diffusion->getScalarVelocity({0.0137, 0., 0.}, 0, {0., 1., 0.}, 0));
      const T k = params.reactionRate;
      const T eps = k * (1. / params.transferCoefficient +
                         x0 / params.diffusionCoefficient);
      T q = 1. / (1. + eps); // Deal-Grove
      if (on)                // plus Massoud's terms, Eq. [9]
        q +=
            params.thinRegimeRatio1 * std::exp(-x0 / params.thinRegimeLength1) +
            params.thinRegimeRatio2 * std::exp(-x0 / params.thinRegimeLength2);
      const T exact =
          k * params.equilibriumConcentration * q /
          (params.oxidantMoleculeDensity * params.expansionCoefficient);
      std::printf("planar film %.1f nm, law %s: front speed %.6f um/hr, exact "
                  "%.6f (%+.1e)\n",
                  x0 * 1e3, on ? "on " : "off", speed[on], exact,
                  speed[on] / exact - 1.);
      VC_TEST_ASSERT(std::abs(speed[on] / exact - 1.) < 1e-6)
    }
  }
}

void testCflSpeed() {
  const T x0 = 0.0307;
  const auto params = lawParameters(true);
  auto si = makePlane(0.);
  auto ambient = makePlane(x0);
  auto diffusion = ls::OxidationDiffusion<T, D>::New(si, ambient, params);
  diffusion->apply();
  VC_TEST_ASSERT(diffusion->lastSolveConverged())
  const T front = std::abs(
      diffusion->getScalarVelocity({0.0137, 0., 0.}, 0, {0., 1., 0.}, 0));
  const T frontLimit = diffusion->getDissipationAlpha(0, -1, {0., 0., 0.});
  const T zeroThickness =
      params.reactionRate * params.equilibriumConcentration /
      (params.oxidantMoleculeDensity * params.expansionCoefficient);
  const T fallback = std::abs(
      diffusion->getScalarVelocity({0.0137, x0, 0.}, 0, {0., 1., 0.}, 0));

  ls::OxidationDeformationParameters mechanics;
  mechanics.viscosity = 6.5e11;
  mechanics.shearModulus = 3e10;
  mechanics.stressTimeStep = 0.01;
  auto deformation = ls::OxidationDeformation<T, D>::New(si, ambient, diffusion,
                                                         params, mechanics);
  deformation->apply();
  const T surface = (params.expansionCoefficient - 1.) * front;
  const T surfaceLimit = deformation->getDissipationAlpha(1, -1, {0., 0., 0.});
  std::printf("planar film %.1f nm, law on: CFL speed front %.6f (front speed "
              "%.6f), surface %.6f ((alpha - 1) x front %.6f); fallback on the "
              "surface %.6f, k C*/(N alpha) %.6f um/hr\n",
              x0 * 1e3, frontLimit, front, surfaceLimit, surface, fallback,
              zeroThickness);
  VC_TEST_ASSERT(std::abs(frontLimit / front - 1.) < 1e-6)
  VC_TEST_ASSERT(std::abs(surfaceLimit / surface - 1.) < 2e-2)
  VC_TEST_ASSERT(fallback <= zeroThickness * (1. + 1e-12))
}

void testStepLimit() {
  for (const T x0 : {0.0051, 0.0123, 0.0307}) {
    const auto params = lawParameters(true);
    auto diffusion =
        ls::OxidationDiffusion<T, D>::New(makePlane(0.), makePlane(x0), params);
    diffusion->apply();
    VC_TEST_ASSERT(diffusion->lastSolveConverged())
    const T slope = params.thinRegimeRatio1 / params.thinRegimeLength1 *
                        std::exp(-x0 / params.thinRegimeLength1) +
                    params.thinRegimeRatio2 / params.thinRegimeLength2 *
                        std::exp(-x0 / params.thinRegimeLength2);
    const T exact =
        params.thinRegimeStepFraction * params.oxidantMoleculeDensity /
        (params.reactionRate * params.equilibriumConcentration * slope);
    const T limit = diffusion->getThinRegimeTimeLimit();
    std::printf("planar film %.1f nm, step fraction %.3f: step limit %.6e hr, "
                "exact %.6e (%+.1e)\n",
                x0 * 1e3, params.thinRegimeStepFraction, limit, exact,
                limit / exact - 1.);
    VC_TEST_ASSERT(std::abs(limit / exact - 1.) < 1e-6)
  }
  const T x0 = 0.0123;
  auto off = lawParameters(false);
  auto noLimit = lawParameters(true);
  noLimit.thinRegimeStepFraction = 0.;
  for (const auto &params : {off, noLimit}) {
    auto diffusion =
        ls::OxidationDiffusion<T, D>::New(makePlane(0.), makePlane(x0), params);
    diffusion->apply();
    VC_TEST_ASSERT(std::isinf(diffusion->getThinRegimeTimeLimit()))
  }
}

int main() {
  omp_set_num_threads(2);
  viennacore::Logger::setLogLevel(viennacore::LogLevel::WARNING);
  testThickness();
  testFrontSpeed();
  testCflSpeed();
  testStepLimit();
  return 0;
}
