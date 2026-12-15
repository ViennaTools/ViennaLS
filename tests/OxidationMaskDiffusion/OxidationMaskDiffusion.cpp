// Oxidant under an impermeable mask against the exact solution.
//
// A pad oxide of thickness h between the Si (reaction flux k C) and an
// impermeable mask (zero flux) carries, a few h beyond the mask edge,
//   C = A cos(beta (h - s)) exp(-beta x),  beta h tan(beta h) = k h / D,
// with s the height above the Si: the lowest mode; the next ones decay
// within h / pi.  1 / beta is the length over which the oxidant, and with it
// the bird's beak, reaches under the nitride (thin pad: sqrt(D h / k)).
// Checked against the exact 1 / beta:
// - the decay along x of the node concentrations inside the pad,
// - the decay of the Si-interface concentration that drives the growth,
// on the grid-aligned 15 nm pad of the LOCOS runs and on a pad shifted off
// the grid lines, with the ambient unclipped (first step) and clipped by the
// mask (ambient \ mask, as Oxidation does before every advection), and at
// three grid spacings.
#include <lsBooleanOperation.hpp>
#include <lsDomain.hpp>
#include <lsMakeGeometry.hpp>
#include <lsOxidationDiffusion.hpp>
#include <lsOxidationPresets.hpp>
#include <lsTestAsserts.hpp>

#include <cmath>
#include <cstdio>
#include <vector>

#include <omp.h>

namespace ls = viennals;

using T = double;
constexpr int D = 2;
using LevelSet = ls::SmartPointer<ls::Domain<T, D>>;

constexpr T xOpen = 0.2, xMask = 1.0, maskThick = 0.14, contactEps = 1e-6;

LevelSet makePlane(double *bounds, ls::Domain<T, D>::BoundaryType *bc,
                   T gridDelta, T y) {
  auto levelSet = LevelSet::New(bounds, bc, gridDelta);
  ls::MakeGeometry<T, D>(
      levelSet, ls::Plane<T, D>::New(ls::VectorType<T, D>{0., y},
                                     ls::VectorType<T, D>{0., 1.}))
      .apply();
  return levelSet;
}

LevelSet makeBox(double *bounds, ls::Domain<T, D>::BoundaryType *bc,
                 T gridDelta, ls::VectorType<T, D> lo,
                 ls::VectorType<T, D> hi) {
  auto levelSet = LevelSet::New(bounds, bc, gridDelta);
  ls::MakeGeometry<T, D> geometry(levelSet, ls::Box<T, D>::New(lo, hi));
  std::array<bool, D> ignore{};
  ignore[1] = true;
  geometry.setIgnoreBoundaryConditions(ignore);
  geometry.apply();
  return levelSet;
}

// lowest positive root of x tan(x) = q
T lowestRoot(T q) {
  T x = std::sqrt(q) / std::sqrt(1. + q / 3.);
  for (int it = 0; it < 100; ++it) {
    const T c = std::cos(x);
    const T f = x * std::tan(x) - q;
    const T dx = f / (std::tan(x) + x / (c * c));
    x -= dx;
    if (std::abs(dx) < 1e-15 * x)
      break;
  }
  return x;
}

// least-squares slope of y(x)
T slope(const std::vector<T> &x, const std::vector<T> &y) {
  T mx = 0., my = 0.;
  for (std::size_t i = 0; i < x.size(); ++i) {
    mx += x[i];
    my += y[i];
  }
  mx /= x.size();
  my /= x.size();
  T sxy = 0., sxx = 0.;
  for (std::size_t i = 0; i < x.size(); ++i) {
    sxy += (x[i] - mx) * (y[i] - my);
    sxx += (x[i] - mx) * (x[i] - mx);
  }
  return sxy / sxx;
}

struct Decay {
  T rowsMin, rowsMax; // decay lengths of the node rows inside the pad
  T front;            // decay length of the Si-interface concentration
};

Decay run(T gridDelta, T pad, T offset, bool clip, T lambda,
          const ls::OxidationParameters &params) {
  double bounds[2 * D] = {-xOpen, xMask, -0.05, pad + maskThick + 0.05};
  ls::Domain<T, D>::BoundaryType bc[D] = {
      ls::Domain<T, D>::BoundaryType::REFLECTIVE_BOUNDARY,
      ls::Domain<T, D>::BoundaryType::INFINITE_BOUNDARY};
  auto si = makePlane(bounds, bc, gridDelta, offset);
  auto ambient = makePlane(bounds, bc, gridDelta, offset + pad);
  auto mask = makeBox(bounds, bc, gridDelta,
                      {0., offset + pad - contactEps},
                      {xMask + 1., offset + pad + maskThick});
  if (clip)
    ls::BooleanOperation<T, D>(ambient, mask,
                               ls::BooleanOperationEnum::RELATIVE_COMPLEMENT)
        .apply();

  auto diffusion = ls::OxidationDiffusion<T, D>::New(si, ambient, params);
  diffusion->setMaskInterface(mask, -1);
  diffusion->apply();
  VC_TEST_ASSERT(diffusion->lastSolveConverged())

  // fit window: beyond the edge modes (5 h) over three decay lengths
  const T x0 = 5. * pad, x1 = x0 + 3. * lambda;
  const auto i0 = static_cast<viennahrle::IndexType>(std::ceil(x0 / gridDelta));
  const auto i1 =
      static_cast<viennahrle::IndexType>(std::floor(x1 / gridDelta));
  // node rows at least half a cell inside the pad
  const auto j0 = static_cast<viennahrle::IndexType>(
      std::ceil((offset + 0.5 * gridDelta) / gridDelta));
  const auto j1 = static_cast<viennahrle::IndexType>(
      std::floor((offset + pad - 0.5 * gridDelta) / gridDelta));
  const auto jFront = static_cast<viennahrle::IndexType>(
      std::ceil((offset - 1e-9) / gridDelta));

  Decay result{1e30, -1e30, 0.};
  std::vector<T> xs, lnC;
  for (auto j = j0; j <= j1; ++j) {
    xs.clear();
    lnC.clear();
    for (auto i = i0; i <= i1; ++i) {
      const T c = diffusion->getConcentration(viennahrle::Index<D>{i, j});
      VC_TEST_ASSERT(c > 0.)
      xs.push_back(i * gridDelta);
      lnC.push_back(std::log(c));
    }
    const T length = -1. / slope(xs, lnC);
    result.rowsMin = std::min(result.rowsMin, length);
    result.rowsMax = std::max(result.rowsMax, length);
  }
  xs.clear();
  lnC.clear();
  for (auto i = i0; i <= i1; ++i) {
    const T c = diffusion->getReactionBoundaryConcentration(
        viennahrle::Index<D>{i, jFront});
    VC_TEST_ASSERT(c > 0.)
    xs.push_back(i * gridDelta);
    lnC.push_back(std::log(c));
  }
  result.front = -1. / slope(xs, lnC);
  return result;
}

int main() {
  omp_set_num_threads(4);
  viennacore::Logger::setLogLevel(viennacore::LogLevel::WARNING);

  auto params = ls::OxidationPresets::wet1000CDealGrove100();
  params.diffusionCoefficient = 0.157; // µm²/hr, fixed test values near
  params.reactionRate = 0.74;          // µm/hr, the wet 1000 °C rates
  params.velocitySign = -1.;
  params.reactionActivationVolume = 0.;
  params.diffusionActivationVolume = 0.;
  params.maskTransferCoefficient = 0.;
  params.maskConcentration = 0.;
  params.tolerance = 1e-13;
  params.maxIterations = 200000;

  const T pad = 0.015;
  const T q = params.reactionRate * pad / params.diffusionCoefficient;
  const T lambda = pad / lowestRoot(q);
  std::printf("pad %.1f nm, D %.3f um2/hr, k %.3f um/hr: exact decay length "
              "%.3f nm (thin-film sqrt(D h / k) %.3f nm)\n",
              pad * 1e3, params.diffusionCoefficient, params.reactionRate,
              lambda * 1e3,
              std::sqrt(params.diffusionCoefficient * pad /
                        params.reactionRate) *
                  1e3);

  // The boundary nodes' stencils are first order (a zero-flux arm always
  // spans one grid spacing, a reaction arm half its crossing distance), so
  // the decay length converges linearly: the error must halve with the grid
  // and the Richardson extrapolation 2 L(h/2) - L(h) must be exact.
  const T grids[3] = {0.005, 0.0025, 0.00125};
  for (const T offsetCells : {0., 0.37}) {
    for (const bool clip : {false, true}) {
      T front[3];
      for (int g = 0; g < 3; ++g) {
        const T gridDelta = grids[g];
        const auto r =
            run(gridDelta, pad, offsetCells * gridDelta, clip, lambda, params);
        std::printf("grid %.3f nm, pad %s, ambient %s: nodes %.3f..%.3f nm "
                    "(%+.2f..%+.2f %%), Si interface %.3f nm (%+.2f %%)\n",
                    gridDelta * 1e3,
                    offsetCells == 0. ? "on grid lines" : "shifted",
                    clip ? "clipped" : "unclipped", r.rowsMin * 1e3,
                    r.rowsMax * 1e3, 100. * (r.rowsMin / lambda - 1.),
                    100. * (r.rowsMax / lambda - 1.), r.front * 1e3,
                    100. * (r.front / lambda - 1.));
        // one mode: every row and the interface decay alike
        VC_TEST_ASSERT(std::abs(r.rowsMin / r.front - 1.) < 1e-4 &&
                       std::abs(r.rowsMax / r.front - 1.) < 1e-4)
        front[g] = r.front;
      }
      const T e0 = std::abs(front[0] / lambda - 1.),
              e1 = std::abs(front[1] / lambda - 1.),
              e2 = std::abs(front[2] / lambda - 1.);
      const T extrapolated = 2. * front[2] - front[1];
      std::printf("  error ratios %.2f %.2f, extrapolated %.3f nm (%+.3f %%)\n",
                  e0 / e1, e1 / e2, extrapolated * 1e3,
                  100. * (extrapolated / lambda - 1.));
      VC_TEST_ASSERT(e1 < 0.05)        // the 2.5 nm grid of the LOCOS runs
      VC_TEST_ASSERT(e0 / e1 > 1.8 && e1 / e2 > 1.8)
      VC_TEST_ASSERT(std::abs(extrapolated / lambda - 1.) < 2e-3)
    }
  }
  return 0;
}
