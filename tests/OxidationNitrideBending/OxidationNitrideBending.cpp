// Bending of the elastic nitride in the monolithic oxide + nitride mechanics
// against the exact solution.
//
// A nitride strip of thickness t rests on a narrow oxide post on the Si, with
// gas under its two arms.  Its step-start stress varies linearly through the
// thickness, sigma_xx = s1 zeta / (t / 2) (zeta from the mid-plane), so it
// carries a moment M = s1 t^2 / 6 and no axial force.  Released in one
// elastic step, each free arm bends to the uniform curvature of plane-strain
// beam theory (exact for pure bending away from the ends),
//   w'' = M / (E' I) = 2 s1 / (E' t),   E' = E / (1 - nu^2),   I = t^3 / 12,
// independent of how the post holds the strip.  The bending stiffness E' I
// decides how far a lifted nitride edge reaches into the line (LOCOS).
// Checked: w'' fitted on both arms, for a 40 nm strip at three grid spacings
// (on grid lines and shifted off them) and for the 140 nm nitride of the
// LOCOS runs at their 2.5 nm grid.  The check is sensitive to the residual
// shear modulus of the free-surface corners, which holds a rigid rotation of
// the surface back: at 1e-3 of the corner modulus the arms bend 15-25 % too
// little at every grid spacing (a vertical force at the free end), at 1e-6
// (the value used) less than 0.04 %.
#include <lsDomain.hpp>
#include <lsInterior.hpp>
#include <lsMakeGeometry.hpp>
#include <lsOxidationDeformation.hpp>
#include <lsOxidationDiffusion.hpp>
#include <lsOxidationPresets.hpp>
#include <lsTestAsserts.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include <omp.h>

namespace ls = viennals;

using T = double;
constexpr int D = 2;
using LevelSet = ls::SmartPointer<ls::Domain<T, D>>;

constexpr T s1 = 1e9, gap = 0.02, contactEps = 1e-6, dt = 1.;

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

// least-squares fit c0 + c1 x + c2 x^2, returns c2
T quadraticCoefficient(const std::vector<T> &x, const std::vector<T> &y) {
  // normal equations on centred x
  T mean = 0.;
  for (const T v : x)
    mean += v;
  mean /= x.size();
  T s[5] = {0., 0., 0., 0., 0.}, r[3] = {0., 0., 0.};
  for (std::size_t i = 0; i < x.size(); ++i) {
    const T u = x[i] - mean;
    T p = 1.;
    for (int k = 0; k < 5; ++k) {
      s[k] += p;
      if (k < 3)
        r[k] += p * y[i];
      p *= u;
    }
  }
  // solve [[s0 s1 s2],[s1 s2 s3],[s2 s3 s4]] c = r by Cramer's rule
  const auto det3 = [](T a, T b, T c, T d, T e, T f, T g, T h, T i) {
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
  };
  const T det = det3(s[0], s[1], s[2], s[1], s[2], s[3], s[2], s[3], s[4]);
  return det3(s[0], s[1], r[0], s[1], s[2], r[1], s[2], s[3], r[2]) / det;
}

struct Bending {
  T left, right; // w'' of the two arms (1/um)
};

// Strip [-halfLength, halfLength] x [bottom, bottom + t] on a post of
// half-width postHalf; returns the fitted w'' of both arms.
Bending run(T gridDelta, T t, T halfLength, T postHalf, T shiftCells,
            const ls::OxidationMaskParameters &nitride) {
  const T shift = shiftCells * gridDelta;
  const T bottom = gap + shift, top = bottom + t, mid = 0.5 * (bottom + top);
  double bounds[2 * D] = {-halfLength - 0.1, halfLength + 0.1, -0.03,
                          top + 0.03};
  ls::Domain<T, D>::BoundaryType bc[D] = {
      ls::Domain<T, D>::BoundaryType::REFLECTIVE_BOUNDARY,
      ls::Domain<T, D>::BoundaryType::INFINITE_BOUNDARY};

  auto si = makePlane(bounds, bc, gridDelta, 0.);
  // oxide only in the post; gas under the arms
  auto ambient =
      makeBox(bounds, bc, gridDelta, {-postHalf, -1.}, {postHalf, bottom});
  auto mask = makeBox(bounds, bc, gridDelta, {-halfLength, bottom - contactEps},
                      {halfLength, top});

  // step-start nitride stress, linear through the thickness
  ls::Interior<T, D>(mask).apply();
  {
    using VectorData = typename ls::PointData<T>::VectorDataType;
    VectorData rows[3];
    viennahrle::ConstSparseIterator<typename ls::Domain<T, D>::DomainType> it(
        mask->getDomain());
    for (; !it.isFinished(); ++it)
      if (it.isDefined()) {
        const T y = it.getStartIndices()[1] * gridDelta;
        const T sxx = s1 * (y - mid) / (0.5 * t);
        rows[0].push_back({sxx, 0., 0.});
        rows[1].push_back({0., 0., 0.});
        rows[2].push_back({0., 0., -sxx});
      }
    for (unsigned r = 0; r < 3; ++r)
      mask->getPointData().insertReplaceVectorData(
          std::move(rows[r]), "NitStressR" + std::to_string(r));
  }

  ls::OxidationParameters oxidation; // no reaction: nothing grows
  oxidation.reactionRate = 0.;
  oxidation.velocitySign = -1.;
  oxidation.temperature = 1273.15;
  ls::OxidationDeformationParameters mechanics;
  mechanics.viscosity = 1e12;
  mechanics.shearModulus = 3e10;
  mechanics.stressTimeStep = dt;
  mechanics.nitrideYoungModulus = nitride.youngModulus;
  mechanics.nitridePoissonRatio = nitride.poissonRatio;
  mechanics.nitrideViscosity = 0.; // elastic
  mechanics.nitrideShearActivationVolume = 0.;
  auto diffusion = ls::OxidationDiffusion<T, D>::New(si, ambient, oxidation);
  diffusion->setMaskInterface(mask, -1);
  diffusion->apply();
  auto deformation = ls::OxidationDeformation<T, D>::New(si, ambient, diffusion,
                                                         oxidation, mechanics);
  deformation->setMaskInterface(mask, -1);
  deformation->apply();
  VC_TEST_ASSERT(deformation->lastSolveConverged())

  // vertical displacement of the nitride rows inside the strip, per arm,
  // two thicknesses away from the post and from the free end
  const T x0 = postHalf + 2. * t, x1 = halfLength - 2. * t;
  std::vector<std::vector<T>> xs[2], ws[2];
  const auto rowOf = [&](const viennahrle::Index<D> &index) {
    return static_cast<long>(index[1]);
  };
  const long rowLo = static_cast<long>(std::ceil((bottom + 0.5 * gridDelta) /
                                                 gridDelta)),
             rowHi = static_cast<long>(std::floor((top - 0.5 * gridDelta) /
                                                  gridDelta));
  for (int a = 0; a < 2; ++a) {
    xs[a].assign(rowHi - rowLo + 1, {});
    ws[a].assign(rowHi - rowLo + 1, {});
  }
  deformation->forEachSolutionNode(
      [&](const viennahrle::Index<D> &index, T, const std::array<T, 9> &) {
        const long row = rowOf(index);
        if (row < rowLo || row > rowHi)
          return;
        const T x = index[0] * gridDelta;
        const int arm = x < 0. ? 0 : 1;
        if (std::abs(x) < x0 || std::abs(x) > x1)
          return;
        const auto v = deformation->getVelocity(index);
        xs[arm][row - rowLo].push_back(std::abs(x));
        ws[arm][row - rowLo].push_back(v[1] * dt);
      });
  Bending result{0., 0.};
  for (int a = 0; a < 2; ++a) {
    T sum = 0.;
    int count = 0;
    for (std::size_t r = 0; r < xs[a].size(); ++r) {
      VC_TEST_ASSERT(xs[a][r].size() > 10)
      sum += 2. * quadraticCoefficient(xs[a][r], ws[a][r]);
      ++count;
    }
    (a == 0 ? result.left : result.right) = sum / count;
  }
  return result;
}

int main() {
  omp_set_num_threads(4);
  viennacore::Logger::setLogLevel(viennacore::LogLevel::WARNING);

  const auto nitride = ls::OxidationPresets::siliconNitrideMask1000C();
  const T E = nitride.youngModulus, nu = nitride.poissonRatio;
  const T planeStrain = E / (1. - nu * nu);
  std::printf("nitride E %.0f GPa, nu %.2f: E' = %.1f GPa\n", E / 1e9, nu,
              planeStrain / 1e9);

  const auto report = [&](const char *label, T t, const Bending &b) {
    const T exact = 2. * s1 / (planeStrain * t * 1e-6) * 1e-6; // 1/um
    std::printf("%s: w'' %.5f / %.5f 1/um, exact %.5f (%+.2f / %+.2f %%)\n",
                label, b.left, b.right, exact, 100. * (b.left / exact - 1.),
                100. * (b.right / exact - 1.));
    return 0.5 * (b.left + b.right) / exact - 1.;
  };

  const T t = 0.04;
  for (const T shiftCells : {0., 0.37}) {
    for (const T gridDelta : {0.005, 0.0025, 0.00125}) {
      char label[128];
      std::snprintf(label, sizeof(label), "40 nm strip, grid %.3f nm, %s",
                    gridDelta * 1e3,
                    shiftCells == 0. ? "on grid lines" : "shifted");
      const auto b = run(gridDelta, t, 0.4, 0.02, shiftCells, nitride);
      VC_TEST_ASSERT(std::abs(report(label, t, b)) < 1e-3)
      VC_TEST_ASSERT(std::abs(b.left / b.right - 1.) < 1e-6)
    }
  }
  const auto locos = run(0.0025, 0.14, 1.0, 0.04, 0., nitride);
  VC_TEST_ASSERT(
      std::abs(report("140 nm nitride, grid 2.5 nm (LOCOS runs)", 0.14,
                      locos)) < 1e-3)
  return 0;
}
