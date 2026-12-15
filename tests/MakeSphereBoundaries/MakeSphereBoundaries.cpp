// Spheres that cross reflective domain boundaries.  A domain stores no grid
// points beyond a reflective boundary, so MakeGeometry keeps only the part of
// the sphere inside the domain (a quarter circle or an octant for a centre at
// a corner, as in symmetric simulation cells).  Checks: the surface lies on
// the sphere, and every grid point away from it has the sign of its side.
#include <hrleSparseIterator.hpp>
#include <lsDomain.hpp>
#include <lsMakeGeometry.hpp>
#include <lsTestAsserts.hpp>
#include <lsToSurfaceMesh.hpp>

#include <cmath>
#include <cstdio>

namespace ls = viennals;

template <int D> void testSphere(const ls::VectorType<double, D> &centre) {
  const double radius = 0.5, gridDelta = 0.02;
  double bounds[2 * D];
  typename ls::Domain<double, D>::BoundaryType boundaries[D];
  for (int i = 0; i < D; ++i) {
    bounds[2 * i] = 0.;
    bounds[2 * i + 1] = 1.;
    boundaries[i] =
        ls::Domain<double, D>::BoundaryType::REFLECTIVE_BOUNDARY;
  }
  auto levelSet = ls::SmartPointer<ls::Domain<double, D>>::New(
      bounds, boundaries, gridDelta);
  ls::MakeGeometry<double, D>(levelSet,
                              ls::Sphere<double, D>::New(centre, radius))
      .apply();

  auto mesh = ls::SmartPointer<ls::Mesh<>>::New();
  ls::ToSurfaceMesh<double, D>(levelSet, mesh).apply();
  double radiusError = 0.;
  for (const auto &node : mesh->nodes) {
    double r2 = 0.;
    for (int i = 0; i < D; ++i)
      r2 += (node[i] - centre[i]) * (node[i] - centre[i]);
    radiusError = std::max(radiusError, std::abs(std::sqrt(r2) - radius));
  }

  viennahrle::ConstSparseIterator<typename ls::Domain<double, D>::DomainType>
      it(levelSet->getDomain());
  const int n = static_cast<int>(std::round(1. / gridDelta));
  int checked = 0, wrong = 0;
  viennahrle::Index<D> index;
  for (index[D - 1] = 0; index[D - 1] <= n; index[D - 1] += 2)
    for (index[0] = 0; index[0] <= n; index[0] += 2)
      for (int k = 0; k <= (D == 3 ? n : 0); k += 2) {
        if constexpr (D == 3)
          index[1] = k;
        double r2 = 0.;
        for (int i = 0; i < D; ++i)
          r2 += (index[i] * gridDelta - centre[i]) *
                (index[i] * gridDelta - centre[i]);
        const double distance = std::sqrt(r2) - radius;
        if (std::abs(distance) < 2. * gridDelta)
          continue;
        it.goToIndices(index);
        ++checked;
        wrong += (it.getValue() < 0.) != (distance < 0.);
      }

  std::printf("centre (%.2f", centre[0]);
  for (int i = 1; i < D; ++i)
    std::printf(", %.2f", centre[i]);
  std::printf("): %zu surface nodes, largest radius error %.2e um, %d of %d "
              "grid points on the wrong side\n",
              mesh->nodes.size(), radiusError, wrong, checked);
  VC_TEST_ASSERT(!mesh->nodes.empty())
  // a sphere inside the domain has the same error (surface interpolation)
  VC_TEST_ASSERT(radiusError < 0.02 * gridDelta)
  VC_TEST_ASSERT(wrong == 0)
}

int main() {
  omp_set_num_threads(4);
  testSphere<2>({0., 0.});   // quarter circle, centre at a corner
  testSphere<2>({0., 0.5});  // half circle, centre on an edge
  testSphere<2>({1.2, 0.5}); // centre outside the domain
  testSphere<2>({0.5, 0.5}); // inside, the case that always worked
  testSphere<3>({0., 0., 0.});
  testSphere<3>({0.5, 0., 0.5});
  return 0;
}
