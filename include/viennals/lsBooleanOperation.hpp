#pragma once

#include <lsPreCompileMacros.hpp>

#include <hrleSparseStarIterator.hpp>

#include <lsDomain.hpp>
#include <lsFromSurfaceMesh.hpp>
#include <lsPrune.hpp>
#include <lsReinitialize.hpp>
#include <lsToDualContouringMesh.hpp>

#include <vcLogger.hpp>
#include <vcSmartPointer.hpp>
#include <vcVectorType.hpp>

#include <igl/point_mesh_squared_distance.h>
#include <igl/signed_distance.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <unordered_map>
#include <unordered_set>

namespace viennals {

using namespace viennacore;

/// Enumeration for the different types
/// of boolean operations which are
/// supported.
/// When INVERT, only first level set is inverted.
/// When CUSTOM, the user has to supply a valid
/// function pointer of the form const T (*comp)(const T &, const T &).
/// For CUSTOM only the first level set pointer is checked for validity.
enum struct BooleanOperationEnum : unsigned {
  INTERSECT = 0,
  UNION = 1,
  RELATIVE_COMPLEMENT = 2,
  INVERT = 3,
  CUSTOM = 4
};

///  This class is used to perform boolean operations on two
///  level sets and write the resulting level set into the
///  first passed level set.
///  When the boolean operation is set to CUSTOM, a
///  comparator must be set using setBooleanOperationComparator.
///  This comparator returns one value generated from the level set value
///  supplied by each level set. E.g.: for a union, the comparator will
///  always return the smaller of the two values.
///  The function signature for the comparator is defined in the public
///  ComparatorType.
///  When the first level set is Euclidean and an operand stores Hermite data
///  (storesHermiteData), the result is reinitialized
///  (Reinitialize) from the dual contouring mesh of the Hermite data of the
///  operands on the edges the result's surface crosses: on each such edge in
///  each cell the crossing and normal of the operand whose surface bounds the
///  result there, as the operand's own dual contouring mesh takes them in
///  that cell (ToDualContouringMesh::edgeCrossings). Where both operands
///  cross an edge, that is the crossing the result's side changes at: the
///  first one from the end where a maximum is negative or a minimum
///  positive, the last one from the other end, where the value of either
///  end of the edge comes from the second operand beyond the first's
///  (cutTolerance); otherwise the crossing of the first operand, so that an
///  intersection with a superset or a union with a subset leaves the first
///  level set as it is, also where the other's Hermite data come from its
///  values and miss the common surface next to corners. The edges the
///  operation creates stay sharp, also where faces of the operands coincide,
///  as the
///  walls a relative complement removes from a level set they bound
///  together with the other. The minimum and maximum give the sides of the
///  nodes; nodes keep the closest point and normal of the level set their
///  value came from until the reinitialization, and with a CUSTOM comparator
///  the dual contouring mesh of these planes gives the result. INVERT turns
///  the stored normals.
template <class T, int D> class BooleanOperation {
public:
  using ComparatorType =
      std::function<std::pair<T, bool>(const T &, const T &)>;

private:
  typedef typename Domain<T, D>::DomainType hrleDomainType;
  SmartPointer<Domain<T, D>> levelSetA = nullptr;
  SmartPointer<Domain<T, D>> levelSetB = nullptr;
  BooleanOperationEnum operation = BooleanOperationEnum::INTERSECT;
  ComparatorType operationComp = nullptr;
  bool updatePointData = true;
  bool pruneResult = true;

  // how far the value the result takes from the second operand may lie
  // beyond the first's for the first's surface to stay, grid spacings
  static constexpr T cutTolerance = 1e-4;

  // the rounding of T (as in ToDualContouringMesh), which sets the
  // tolerances of the exact surface where it is coarser than theirs for
  // double, as for float
  static constexpr T roundOff = T(1024) * std::numeric_limits<T>::epsilon();
  static T tolerance(T fixed) { return std::max(fixed, roundOff); }

  struct IndexHash {
    std::size_t operator()(const viennahrle::Index<D> &index) const {
      std::size_t h = 0;
      for (int k = 0; k < D; ++k)
        h = h * 1000003u ^ std::hash<long long>()(index[k]);
      return h;
    }
  };

  // ---- the exact surface of a Euclidean result -------------------------
  // The dual contouring mesh of an operand with Hermite data is exact where
  // its edges and corners lie a cell apart. The result's surface is the part
  // of each operand's mesh on the result's side of the other operand, split
  // exactly where the two meshes cross (triangles in 3D, segments in 2D), so
  // that the edges and corners the operation creates are exact as well, and
  // faces an operand hides drop out. Every node of the result then takes its
  // distance, closest point and normal from this surface, with the side from
  // the combined values.
  struct Surface {
    std::vector<Vec3D<T>> nodes;
    std::vector<std::array<unsigned, D>> elements;
    // outward unit normal of each element (that of the element it was cut
    // from)
    std::vector<Vec3D<T>> normals;
    // the operand each element comes from (0: A, 1: B), on the result's
    // surface
    std::vector<int> operands;
  };

  // the Hermite data a node of the result keeps from an operand
  struct Kept {
    Vec3D<T> point, normal;
    T value;
  };
  using KeptMap = std::unordered_map<viennahrle::Index<D>, Kept, IndexHash>;

  static Surface contourOf(const SmartPointer<Domain<T, D>> &levelSet,
                           bool turned) {
    auto mesh = SmartPointer<Mesh<T>>::New();
    ToDualContouringMesh<T, D>(levelSet, mesh).apply();
    Surface surface;
    surface.nodes = mesh->getNodes();
    surface.elements = mesh->template getElements<D>();
    // the complement: the same surface with the other side outward
    if (turned)
      for (auto &element : surface.elements)
        std::swap(element[0], element[1]);
    surface.normals.reserve(surface.elements.size());
    for (const auto &element : surface.elements)
      surface.normals.push_back(normalOf(surface, element));
    return surface;
  }

  // outward unit normal of an element of ViennaLS's orientation (3D: right
  // handed, 2D: the outside on the left of the segment)
  static Vec3D<T> normalOf(const Surface &surface,
                           const std::array<unsigned, D> &element) {
    Vec3D<T> normal{};
    if constexpr (D == 3) {
      normal =
          CrossProduct(surface.nodes[element[1]] - surface.nodes[element[0]],
                       surface.nodes[element[2]] - surface.nodes[element[0]]);
    } else {
      const Vec3D<T> d = surface.nodes[element[1]] - surface.nodes[element[0]];
      normal = Vec3D<T>{-d[1], d[0], T(0)};
    }
    const T length = Norm(normal);
    if (length > T(0))
      normal = normal * (T(1) / length);
    return normal;
  }

  // signed distances of points to a surface (libigl, pseudo-normals) and the
  // normal of its closest feature
  static void signedDistances(const Surface &surface,
                              const std::vector<Vec3D<T>> &points,
                              std::vector<T> &distances,
                              std::vector<Vec3D<T>> &normals) {
    distances.assign(points.size(), std::numeric_limits<T>::max());
    normals.assign(points.size(), Vec3D<T>{});
    if (points.empty() || surface.elements.empty())
      return;
    Eigen::MatrixXd V(surface.nodes.size(), D), P(points.size(), D);
    Eigen::MatrixXi F(surface.elements.size(), D);
    for (std::size_t n = 0; n < surface.nodes.size(); ++n)
      for (int i = 0; i < D; ++i)
        V(n, i) = surface.nodes[n][i];
    // libigl turns 2D segments clockwise for their normal
    for (std::size_t e = 0; e < surface.elements.size(); ++e)
      for (int q = 0; q < D; ++q)
        F(e, q) = surface.elements[e][(D == 2) ? 1 - q : q];
    for (std::size_t p = 0; p < points.size(); ++p)
      for (int i = 0; i < D; ++i)
        P(p, i) = points[p][i];
    Eigen::VectorXd S;
    Eigen::VectorXi I;
    Eigen::MatrixXd C, N;
    igl::signed_distance(P, V, F, igl::SIGNED_DISTANCE_TYPE_PSEUDONORMAL, S, I,
                         C, N);
    for (std::size_t p = 0; p < points.size(); ++p) {
      distances[p] = T(S(p));
      for (int i = 0; i < D; ++i)
        normals[p][i] = T(N(p, i));
      const T length = Norm(normals[p]);
      if (length > T(0))
        normals[p] = normals[p] * (T(1) / length);
    }
  }

  // the segment where two triangles cross (not coplanar), false if none
  static bool crossing(const std::array<Vec3D<T>, 3> &a,
                       const std::array<Vec3D<T>, 3> &b, T eps, Vec3D<T> &p,
                       Vec3D<T> &q) {
    auto unitNormal = [](const std::array<Vec3D<T>, 3> &t) {
      Vec3D<T> n = CrossProduct(t[1] - t[0], t[2] - t[0]);
      const T length = Norm(n);
      return length > T(0) ? n * (T(1) / length) : n;
    };
    const Vec3D<T> na = unitNormal(a), nb = unitNormal(b);
    T sb[3], sa[3];
    for (int i = 0; i < 3; ++i) {
      sb[i] = DotProduct(b[i] - a[0], na);
      sa[i] = DotProduct(a[i] - b[0], nb);
    }
    auto oneSide = [eps](const T s[3]) {
      return (s[0] > eps && s[1] > eps && s[2] > eps) ||
             (s[0] < -eps && s[1] < -eps && s[2] < -eps);
    };
    auto onPlane = [eps](const T s[3]) {
      return std::abs(s[0]) <= eps && std::abs(s[1]) <= eps &&
             std::abs(s[2]) <= eps;
    };
    if (oneSide(sb) || oneSide(sa) || onPlane(sb) || onPlane(sa))
      return false;
    Vec3D<T> line = CrossProduct(na, nb);
    const T length = Norm(line);
    if (length <= tolerance(T(1e-12)))
      return false;
    line = line * (T(1) / length);
    // the stretch of a triangle on the other's plane, as parameters along
    // the line
    auto stretch = [&](const std::array<Vec3D<T>, 3> &t, const T s[3], T &lo,
                       T &hi, Vec3D<T> &origin) {
      std::vector<Vec3D<T>> points;
      for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        if (std::abs(s[i]) <= eps)
          points.push_back(t[i]);
        if ((s[i] > eps && s[j] < -eps) || (s[i] < -eps && s[j] > eps))
          points.push_back(t[i] + (t[j] - t[i]) * (s[i] / (s[i] - s[j])));
      }
      if (points.size() < 2)
        return false;
      origin = points[0];
      lo = hi = T(0);
      for (const auto &point : points) {
        const T u = DotProduct(point - origin, line);
        lo = std::min(lo, u);
        hi = std::max(hi, u);
      }
      return true;
    };
    T loA, hiA, loB, hiB;
    Vec3D<T> originA, originB;
    if (!stretch(a, sa, loA, hiA, originA) ||
        !stretch(b, sb, loB, hiB, originB))
      return false;
    // both stretches on the common line, from the first one's origin
    const T shift = DotProduct(originB - originA, line);
    const T lo = std::max(loA, loB + shift), hi = std::min(hiA, hiB + shift);
    if (hi - lo <= eps)
      return false;
    p = originA + line * lo;
    q = originA + line * hi;
    return true;
  }

  // a convex polygon of a plane with the unit normal n split by the line
  // through p along u in that plane, both halves
  static void split(const std::vector<Vec3D<T>> &polygon, const Vec3D<T> &n,
                    const Vec3D<T> &p, const Vec3D<T> &u, T eps,
                    std::vector<std::vector<Vec3D<T>>> &pieces) {
    Vec3D<T> m = CrossProduct(n, u);
    const T length = Norm(m);
    if (length <= T(0)) {
      pieces.push_back(polygon);
      return;
    }
    m = m * (T(1) / length);
    std::vector<Vec3D<T>> halves[2];
    const std::size_t count = polygon.size();
    bool crossed = false;
    for (std::size_t i = 0; i < count; ++i) {
      const Vec3D<T> &a = polygon[i], &b = polygon[(i + 1) % count];
      const T da = DotProduct(a - p, m), db = DotProduct(b - p, m);
      if (da >= -eps)
        halves[0].push_back(a);
      if (da <= eps)
        halves[1].push_back(a);
      if ((da > eps && db < -eps) || (da < -eps && db > eps)) {
        const Vec3D<T> c = a + (b - a) * (da / (da - db));
        halves[0].push_back(c);
        halves[1].push_back(c);
        crossed = true;
      }
    }
    if (!crossed) {
      pieces.push_back(polygon);
      return;
    }
    for (auto &half : halves)
      if (half.size() >= 3)
        pieces.push_back(std::move(half));
  }

  static T area(const std::vector<Vec3D<T>> &polygon) {
    Vec3D<T> sum{};
    for (std::size_t i = 1; i + 1 < polygon.size(); ++i)
      sum = sum +
            CrossProduct(polygon[i] - polygon[0], polygon[i + 1] - polygon[0]);
    return T(0.5) * Norm(sum);
  }

  // the pieces of surface s cut by the surface o where they cross, each with
  // the element it comes from
  static void cutPieces(const Surface &s, const Surface &o, T gridDelta,
                        std::vector<std::vector<Vec3D<T>>> &pieces,
                        std::vector<std::size_t> &origin) {
    const T eps = tolerance(T(1e-10)) * gridDelta;
    // the elements of o by the cells their boxes touch
    std::unordered_map<viennahrle::Index<D>, std::vector<std::size_t>,
                       IndexHash>
        cells;
    auto box = [&](const Surface &surface, std::size_t e,
                   viennahrle::Index<D> &lo, viennahrle::Index<D> &hi) {
      for (int i = 0; i < D; ++i) {
        T a = surface.nodes[surface.elements[e][0]][i], b = a;
        for (int q = 1; q < D; ++q) {
          a = std::min(a, surface.nodes[surface.elements[e][q]][i]);
          b = std::max(b, surface.nodes[surface.elements[e][q]][i]);
        }
        lo[i] =
            static_cast<viennahrle::IndexType>(std::floor(a / gridDelta)) - 1;
        hi[i] =
            static_cast<viennahrle::IndexType>(std::floor(b / gridDelta)) + 1;
      }
    };
    for (std::size_t e = 0; e < o.elements.size(); ++e) {
      viennahrle::Index<D> lo, hi, c;
      box(o, e, lo, hi);
      c = lo;
      while (true) {
        cells[c].push_back(e);
        int i = 0;
        for (; i < D; ++i) {
          if (++c[i] <= hi[i])
            break;
          c[i] = lo[i];
        }
        if (i == D)
          break;
      }
    }
    for (std::size_t e = 0; e < s.elements.size(); ++e) {
      viennahrle::Index<D> lo, hi, c;
      box(s, e, lo, hi);
      std::vector<std::size_t> near;
      c = lo;
      while (true) {
        const auto found = cells.find(c);
        if (found != cells.end())
          near.insert(near.end(), found->second.begin(), found->second.end());
        int i = 0;
        for (; i < D; ++i) {
          if (++c[i] <= hi[i])
            break;
          c[i] = lo[i];
        }
        if (i == D)
          break;
      }
      std::sort(near.begin(), near.end());
      near.erase(std::unique(near.begin(), near.end()), near.end());
      if constexpr (D == 3) {
        const std::array<Vec3D<T>, 3> a = {s.nodes[s.elements[e][0]],
                                           s.nodes[s.elements[e][1]],
                                           s.nodes[s.elements[e][2]]};
        std::vector<std::vector<Vec3D<T>>> current = {{a[0], a[1], a[2]}};
        for (const auto f : near) {
          const std::array<Vec3D<T>, 3> b = {o.nodes[o.elements[f][0]],
                                             o.nodes[o.elements[f][1]],
                                             o.nodes[o.elements[f][2]]};
          Vec3D<T> p, q;
          if (!crossing(a, b, eps, p, q))
            continue;
          std::vector<std::vector<Vec3D<T>>> next;
          for (const auto &polygon : current)
            split(polygon, s.normals[e], p, q - p, eps, next);
          current = std::move(next);
        }
        for (auto &polygon : current)
          if (area(polygon) > eps * tolerance(T(1e-4)) * gridDelta) {
            pieces.push_back(std::move(polygon));
            origin.push_back(e);
          }
      } else {
        const Vec3D<T> a0 = s.nodes[s.elements[e][0]],
                       a1 = s.nodes[s.elements[e][1]];
        const Vec3D<T> d = a1 - a0;
        std::vector<T> cuts = {T(0), T(1)};
        for (const auto f : near) {
          const Vec3D<T> b0 = o.nodes[o.elements[f][0]],
                         b1 = o.nodes[o.elements[f][1]];
          const Vec3D<T> g = b1 - b0;
          const T det = d[0] * g[1] - d[1] * g[0];
          if (std::abs(det) <=
              T(1e-2) * tolerance(T(1e-12)) * Norm(d) * Norm(g))
            continue;
          const Vec3D<T> w = b0 - a0;
          const T t = (w[0] * g[1] - w[1] * g[0]) / det;
          const T u = (w[0] * d[1] - w[1] * d[0]) / det;
          const T inside = tolerance(T(1e-12));
          if (t > inside && t < T(1) - inside && u >= -inside &&
              u <= T(1) + inside)
            cuts.push_back(t);
        }
        std::sort(cuts.begin(), cuts.end());
        for (std::size_t k = 0; k + 1 < cuts.size(); ++k)
          if ((cuts[k + 1] - cuts[k]) * Norm(d) >
              tolerance(T(1e-12)) * gridDelta) {
            pieces.push_back({a0 + d * cuts[k], a0 + d * cuts[k + 1]});
            origin.push_back(e);
          }
      }
    }
  }

  // the surface of A op B', B' being B or its complement (surfaceB, turned
  // by contourOf): the pieces of each operand's surface on the result's side
  // of the other one; where the two coincide with the same orientation, A's
  // piece stands for both
  static Surface exactSurface(const Surface &surfaceA, const Surface &surfaceB,
                              int extreme, T gridDelta) {
    Surface result;
    if (surfaceA.elements.empty() && surfaceB.elements.empty())
      return result;
    const T tolerance = BooleanOperation::tolerance(T(1e-9)) * gridDelta;
    for (int side = 0; side < 2; ++side) {
      const Surface &s = side == 0 ? surfaceA : surfaceB;
      const Surface &o = side == 0 ? surfaceB : surfaceA;
      std::vector<std::vector<Vec3D<T>>> pieces;
      std::vector<std::size_t> origin;
      cutPieces(s, o, gridDelta, pieces, origin);
      std::vector<Vec3D<T>> centres(pieces.size());
      for (std::size_t k = 0; k < pieces.size(); ++k) {
        Vec3D<T> c{};
        for (const auto &point : pieces[k])
          c = c + point;
        centres[k] = c * (T(1) / T(pieces[k].size()));
      }
      std::vector<T> distances;
      std::vector<Vec3D<T>> otherNormals;
      if (o.elements.empty())
        distances.assign(pieces.size(), extreme > 0
                                            ? -std::numeric_limits<T>::max()
                                            : std::numeric_limits<T>::max());
      else
        signedDistances(o, centres, distances, otherNormals);
      for (std::size_t k = 0; k < pieces.size(); ++k) {
        const T d = distances[k];
        bool keep;
        if (std::abs(d) <= tolerance)
          keep = side == 0 && !otherNormals.empty() &&
                 DotProduct(s.normals[origin[k]], otherNormals[k]) > T(0);
        else
          keep = extreme > 0 ? d < 0 : d > 0;
        if (!keep)
          continue;
        const auto &polygon = pieces[k];
        const unsigned first = unsigned(result.nodes.size());
        result.nodes.insert(result.nodes.end(), polygon.begin(), polygon.end());
        if constexpr (D == 3) {
          for (unsigned i = 1; i + 1 < polygon.size(); ++i) {
            result.elements.push_back({first, first + i, first + i + 1});
            result.normals.push_back(s.normals[origin[k]]);
            result.operands.push_back(side);
          }
        } else {
          result.elements.push_back({first, first + 1});
          result.normals.push_back(s.normals[origin[k]]);
          result.operands.push_back(side);
        }
      }
    }
    return result;
  }

  // closest point of p on an element
  static Vec3D<T> closestOn(const Surface &surface,
                            const std::array<unsigned, D> &element,
                            const Vec3D<T> &p) {
    if constexpr (D == 2) {
      const Vec3D<T> a = surface.nodes[element[0]],
                     b = surface.nodes[element[1]];
      const Vec3D<T> d = b - a;
      const T length2 = DotProduct(d, d);
      T t = length2 > T(0) ? DotProduct(p - a, d) / length2 : T(0);
      t = std::clamp(t, T(0), T(1));
      return a + d * t;
    } else {
      // Ericson, Real-Time Collision Detection, 5.1.5
      const Vec3D<T> a = surface.nodes[element[0]],
                     b = surface.nodes[element[1]],
                     c = surface.nodes[element[2]];
      const Vec3D<T> ab = b - a, ac = c - a, ap = p - a;
      const T d1 = DotProduct(ab, ap), d2 = DotProduct(ac, ap);
      if (d1 <= 0 && d2 <= 0)
        return a;
      const Vec3D<T> bp = p - b;
      const T d3 = DotProduct(ab, bp), d4 = DotProduct(ac, bp);
      if (d3 >= 0 && d4 <= d3)
        return b;
      const T vc = d1 * d4 - d3 * d2;
      if (vc <= 0 && d1 >= 0 && d3 <= 0)
        return a + ab * (d1 / (d1 - d3));
      const Vec3D<T> cp = p - c;
      const T d5 = DotProduct(ab, cp), d6 = DotProduct(ac, cp);
      if (d6 >= 0 && d5 <= d6)
        return c;
      const T vb = d5 * d2 - d1 * d6;
      if (vb <= 0 && d2 >= 0 && d6 <= 0)
        return a + ac * (d2 / (d2 - d6));
      const T va = d3 * d6 - d5 * d4;
      if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
      const T denominator = T(1) / (va + vb + vc);
      return a + ab * (vb * denominator) + ac * (vc * denominator);
    }
  }

  // the closest points and normals an operand's nodes store, by the cell of
  // the point, the normals turned for a complement
  struct Samples {
    std::vector<Vec3D<T>> points, normals;
    std::unordered_map<viennahrle::Index<D>, std::vector<unsigned>, IndexHash>
        cells;
  };

  static Samples samplesOf(const SmartPointer<Domain<T, D>> &levelSet,
                           bool turned, T gridDelta) {
    Samples samples;
    const auto &data = levelSet->getPointData();
    const auto *closest =
        data.getVectorData(FromSurfaceMesh<T, D>::closestPointsLabel, true);
    const auto *normals =
        data.getVectorData(FromSurfaceMesh<T, D>::surfaceNormalsLabel, true);
    if (closest == nullptr || normals == nullptr)
      return samples;
    const std::size_t count = std::min(closest->size(), normals->size());
    samples.points.reserve(count);
    samples.normals.reserve(count);
    for (std::size_t id = 0; id < count; ++id) {
      Vec3D<T> normal = (*normals)[id];
      if (turned)
        for (auto &component : normal)
          component = -component;
      viennahrle::Index<D> cell;
      for (int i = 0; i < D; ++i)
        cell[i] = static_cast<viennahrle::IndexType>(
            std::floor((*closest)[id][i] / gridDelta));
      samples.cells[cell].push_back(unsigned(samples.points.size()));
      samples.points.push_back((*closest)[id]);
      samples.normals.push_back(normal);
    }
    return samples;
  }

  using ElementCells = std::unordered_map<viennahrle::Index<D>,
                                          std::vector<std::size_t>, IndexHash>;

  // the normal an operand's node near p stores, where it agrees with normal
  // to 1e-9, in place of that of a facet of its dual contouring mesh, whose
  // corners carry the rounding of their planes
  static void storedNormal(const Samples &samples, const Vec3D<T> &p,
                           T gridDelta, Vec3D<T> &normal) {
    viennahrle::Index<D> cell, offset;
    for (int i = 0; i < D; ++i) {
      cell[i] =
          static_cast<viennahrle::IndexType>(std::floor(p[i] / gridDelta));
      offset[i] = -1;
    }
    while (true) {
      viennahrle::Index<D> q = cell;
      for (int i = 0; i < D; ++i)
        q[i] += offset[i];
      const auto found = samples.cells.find(q);
      if (found != samples.cells.end())
        for (const auto k : found->second)
          if (Norm(samples.normals[k] - normal) <= tolerance(T(1e-9))) {
            normal = samples.normals[k];
            return;
          }
      int i = 0;
      for (; i < D; ++i) {
        if (++offset[i] <= 1)
          break;
        offset[i] = -1;
      }
      if (i == D)
        return;
    }
  }

  // the level set again from the exact surface of the result: every point of
  // the combined values within half the band of the surface, its distance
  // with the side of the combined value, its closest point, and the normal of
  // the element there pointing most to its side (as FromSurfaceMesh), as its
  // operand stores it (storedNormal); other point data carried by grid index
  void rebuildFrom(const Surface &surface, const Samples (&samples)[2],
                   int extreme) {
    const auto &grid = levelSetA->getGrid();
    const T gridDelta = grid.getGridDelta();
    const int width = std::max(levelSetA->getLevelSetWidth(), 2);
    const T halfWidth = T(0.5) * width;
    std::vector<viennahrle::Index<D>> indices;
    std::vector<T> sides;
    std::vector<unsigned> oldIds;
    for (viennahrle::ConstSparseIterator<hrleDomainType> it(
             levelSetA->getDomain());
         !it.isFinished(); it.next())
      if (it.isDefined()) {
        indices.push_back(it.getStartIndices());
        sides.push_back(it.getValue());
        oldIds.push_back(unsigned(it.getPointId()));
      }
    if (indices.empty())
      return;
    Eigen::MatrixXd V(surface.nodes.size(), D), P(indices.size(), D);
    Eigen::MatrixXi F(surface.elements.size(), D);
    for (std::size_t n = 0; n < surface.nodes.size(); ++n)
      for (int i = 0; i < D; ++i)
        V(n, i) = surface.nodes[n][i];
    for (std::size_t e = 0; e < surface.elements.size(); ++e)
      for (int q = 0; q < D; ++q)
        F(e, q) = surface.elements[e][q];
    for (std::size_t k = 0; k < indices.size(); ++k)
      for (int i = 0; i < D; ++i)
        P(k, i) = T(indices[k][i]) * gridDelta;
    Eigen::VectorXd squared;
    Eigen::VectorXi I;
    Eigen::MatrixXd C;
    igl::point_mesh_squared_distance(P, V, F, squared, I, C);
    // the elements by cell, for the elements sharing a closest point
    ElementCells cells;
    for (std::size_t e = 0; e < surface.elements.size(); ++e) {
      viennahrle::Index<D> lo, hi, c;
      for (int i = 0; i < D; ++i) {
        T a = surface.nodes[surface.elements[e][0]][i], b = a;
        for (int q = 1; q < D; ++q) {
          a = std::min(a, surface.nodes[surface.elements[e][q]][i]);
          b = std::max(b, surface.nodes[surface.elements[e][q]][i]);
        }
        lo[i] = static_cast<viennahrle::IndexType>(std::floor(a / gridDelta));
        hi[i] = static_cast<viennahrle::IndexType>(std::floor(b / gridDelta));
      }
      c = lo;
      while (true) {
        cells[c].push_back(e);
        int i = 0;
        for (; i < D; ++i) {
          if (++c[i] <= hi[i])
            break;
          c[i] = lo[i];
        }
        if (i == D)
          break;
      }
    }
    std::vector<std::pair<viennahrle::Index<D>, T>> points;
    typename PointData<T>::VectorDataType closestPoints, normals;
    std::vector<unsigned> sources;
    const T tolerance = BooleanOperation::tolerance(T(1e-9)) * gridDelta;
    for (std::size_t k = 0; k < indices.size(); ++k) {
      const T distance = std::sqrt(std::max(0.0, squared(k)));
      if (distance > halfWidth * gridDelta * (1 + T(1e-9)))
        continue;
      Vec3D<T> x{}, c{};
      for (int i = 0; i < D; ++i) {
        x[i] = T(P(k, i));
        c[i] = T(C(k, i));
      }
      // the side of the combined value; where that is 0 off the surface, on
      // a face both operands bound and the operation removes as they lie on
      // the same side of it (union) or on either side (intersection,
      // relative complement), inside the union and outside the others
      const T side = sides[k] < T(0)   ? T(-1)
                     : sides[k] > T(0) ? T(1)
                     : extreme < 0     ? T(-1)
                                       : T(1);
      std::size_t best = std::size_t(I(k));
      if (distance > tolerance) {
        const Vec3D<T> dir = (x - c) * (T(1) / distance);
        T score = side * DotProduct(surface.normals[best], dir);
        viennahrle::Index<D> cell;
        for (int i = 0; i < D; ++i)
          cell[i] =
              static_cast<viennahrle::IndexType>(std::floor(c[i] / gridDelta));
        viennahrle::Index<D> offset;
        for (int i = 0; i < D; ++i)
          offset[i] = -1;
        while (true) {
          viennahrle::Index<D> q = cell;
          for (int i = 0; i < D; ++i)
            q[i] += offset[i];
          const auto found = cells.find(q);
          if (found != cells.end())
            for (const auto e : found->second) {
              const Vec3D<T> on = closestOn(surface, surface.elements[e], x);
              if (std::abs(Norm(x - on) - distance) > tolerance)
                continue;
              const T s = side * DotProduct(surface.normals[e], dir);
              if (s > score) {
                score = s;
                best = e;
              }
            }
          int i = 0;
          for (; i < D; ++i) {
            if (++offset[i] <= 1)
              break;
            offset[i] = -1;
          }
          if (i == D)
            break;
        }
      }
      T value = distance <= tolerance ? T(0) : side * distance / gridDelta;
      Vec3D<T> normal = surface.normals[best];
      if (surface.operands.size() == surface.elements.size())
        storedNormal(samples[surface.operands[best]], c, gridDelta, normal);
      points.emplace_back(indices[k], value);
      closestPoints.push_back(c);
      normals.push_back(normal);
      sources.push_back(oldIds[k]);
    }
    // other point data of the combined values, by grid index
    auto &old = levelSetA->getPointData();
    std::vector<std::pair<std::string, typename PointData<T>::ScalarDataType>>
        scalars;
    std::vector<std::pair<std::string, typename PointData<T>::VectorDataType>>
        vectors;
    auto carried = [](const std::string &label) {
      return label != FromSurfaceMesh<T, D>::closestPointsLabel &&
             label != FromSurfaceMesh<T, D>::surfaceNormalsLabel &&
             label.rfind("Hermite", 0) != 0;
    };
    for (unsigned l = 0; l < old.getScalarDataSize(); ++l)
      if (carried(old.getScalarDataLabel(l))) {
        typename PointData<T>::ScalarDataType data;
        for (const auto id : sources)
          data.push_back(old.getScalarData(l)->at(id));
        scalars.emplace_back(old.getScalarDataLabel(l), std::move(data));
      }
    for (unsigned l = 0; l < old.getVectorDataSize(); ++l)
      if (carried(old.getVectorDataLabel(l))) {
        typename PointData<T>::VectorDataType data;
        for (const auto id : sources)
          data.push_back(old.getVectorData(l)->at(id));
        vectors.emplace_back(old.getVectorDataLabel(l), std::move(data));
      }
    auto rebuilt = SmartPointer<Domain<T, D>>::New(grid);
    rebuilt->setNormalization(NormalizationEnum::EUCLIDEAN);
    rebuilt->setLevelSetWidth(width);
    // the points are in the order of the grid, which is their point id order
    rebuilt->insertPoints(points, false);
    rebuilt->getDomain().segment();
    rebuilt->finalize(width);
    auto &data = rebuilt->getPointData();
    data.clear();
    data.insertNextVectorData(std::move(closestPoints),
                              FromSurfaceMesh<T, D>::closestPointsLabel);
    data.insertNextVectorData(std::move(normals),
                              FromSurfaceMesh<T, D>::surfaceNormalsLabel);
    for (auto &[label, values] : scalars)
      data.insertNextScalarData(std::move(values), label);
    for (auto &[label, values] : vectors)
      data.insertNextVectorData(std::move(values), label);
    levelSetA->deepCopy(rebuilt);
  }

  // extreme: 1 where the result is the maximum of the operands, -1 where the
  // minimum, 0 for a custom comparator
  void booleanOpInternal(ComparatorType comp, bool negateB = false,
                         int extreme = 0) {
    const bool euclidean =
        levelSetA->getNormalization() == NormalizationEnum::EUCLIDEAN;
    // with Hermite data in an operand; a Euclidean result without them is the
    // minimum or maximum of the values with the pruning of a Manhattan level
    // set (stray zeros where the operands share a face), and keeps its
    // Euclidean normalization (Advect widens its band again)
    const bool hermite = euclidean && (storesHermiteData(levelSetA) ||
                                       storesHermiteData(levelSetB));
    auto &grid = levelSetA->getGrid();
    auto newlsDomain = SmartPointer<Domain<T, D>>::New(grid);
    typename Domain<T, D>::DomainType &newDomain = newlsDomain->getDomain();
    typename Domain<T, D>::DomainType &domain = levelSetA->getDomain();

    newDomain.initialize(domain.getNewSegmentation(), domain.getAllocation());

    const bool updateData = updatePointData;
    // save how data should be transferred to new level set
    // list of indices into the old pointData vector
    std::vector<std::vector<unsigned>> newDataSourceIds;
    std::vector<std::vector<bool>> newDataLS;
    // whether the other operand has a value there too
    std::vector<std::vector<bool>> otherDefined;
    if (updateData) {
      newDataSourceIds.resize(newDomain.getNumberOfSegments());
      newDataLS.resize(newDataSourceIds.size());
      otherDefined.resize(newDataSourceIds.size());
    }
    // the nodes whose value comes from B beyond A's (cutTolerance), for the
    // Hermite data of a Euclidean result
    const bool findCuts = hermite && extreme != 0;
    std::vector<std::vector<viennahrle::Index<D>>> cutNodes(
        findCuts ? newDomain.getNumberOfSegments() : 0);

#pragma omp parallel for
    for (unsigned p = 0; p < newDomain.getNumberOfSegments(); ++p) {

      auto &domainSegment = newDomain.getDomainSegment(p);

      viennahrle::Index<D> currentVector =
          (p == 0) ? grid.getMinGridPoint()
                   : newDomain.getSegmentation()[p - 1];

      viennahrle::Index<D> const endVector =
          (p != static_cast<int>(newDomain.getNumberOfSegments() - 1))
              ? newDomain.getSegmentation()[p]
              : grid.incrementIndices(grid.getMaxGridPoint());

      viennahrle::ConstSparseIterator<hrleDomainType> itA(
          levelSetA->getDomain(), currentVector);
      viennahrle::ConstSparseIterator<hrleDomainType> itB(
          levelSetB->getDomain(), currentVector);

      while (currentVector < endVector) {
        const auto &comparison = comp(itA.getValue(), itB.getValue());
        const auto &currentValue = comparison.first;

        if (currentValue != Domain<T, D>::NEG_VALUE &&
            currentValue != Domain<T, D>::POS_VALUE) {
          domainSegment.insertNextDefinedPoint(currentVector, currentValue);
          if (findCuts && !comparison.second &&
              !(std::abs(currentValue - itA.getValue()) <= cutTolerance))
            cutNodes[p].push_back(currentVector);
          if (updateData) {
            // if taken from A, set to true
            const bool originLS = comparison.second;
            newDataLS[p].push_back(originLS);
            otherDefined[p].push_back(originLS ? itB.isDefined()
                                               : itA.isDefined());
            const auto originPointId =
                (originLS) ? itA.getPointId() : itB.getPointId();
            newDataSourceIds[p].push_back(originPointId);
          }
        } else {
          domainSegment.insertNextUndefinedPoint(
              currentVector, (currentValue < 0) ? Domain<T, D>::NEG_VALUE
                                                : Domain<T, D>::POS_VALUE);
        }

        switch (Compare(itA.getEndIndices(), itB.getEndIndices())) {
        case -1:
          itA.next();
          break;
        case 0:
          itA.next();
        default:
          itB.next();
        }
        currentVector =
            Max(itA.getStartIndices().get(), itB.getStartIndices().get());
      }
    }

    // merge data
    for (unsigned i = 1; i < newDataLS.size(); ++i) {
      newDataLS[0].insert(newDataLS[0].end(), newDataLS[i].begin(),
                          newDataLS[i].end());

      newDataSourceIds[0].insert(newDataSourceIds[0].end(),
                                 newDataSourceIds[i].begin(),
                                 newDataSourceIds[i].end());

      otherDefined[0].insert(otherDefined[0].end(), otherDefined[i].begin(),
                             otherDefined[i].end());
    }

    // transfer data from the old LSs to new LS
    // Only do so if the same data exists in both LSs
    // If this is not the case, the data is invalid
    // and therefore not needed anyway.
    if (updateData) {
      const auto &AData = levelSetA->getPointData();
      const auto &BData = levelSetB->getPointData();
      auto &newData = newlsDomain->getPointData();

      // scalars — preserve A's fields even when B doesn't have them.
      // Previously, fields present only on A (e.g. OxVelocity on the oxide
      // in a RELATIVE_COMPLEMENT with the mask) were silently dropped because
      // the mask has no matching field.  For A-sourced result points we always
      // use A's value; for B-sourced points without a matching B field we use
      // 0.
      for (unsigned i = 0; i < AData.getScalarDataSize(); ++i) {
        auto scalarDataLabel = AData.getScalarDataLabel(i);
        auto APointer = AData.getScalarData(i);
        auto BPointer =
            BData.getScalarData(scalarDataLabel, true); // may be nullptr
        typename Domain<T, D>::PointDataType::ScalarDataType scalars;
        scalars.resize(newlsDomain->getNumberOfPoints(), T(0));
        for (unsigned j = 0; j < newlsDomain->getNumberOfPoints(); ++j) {
          if (newDataLS[0][j])
            scalars[j] = APointer->at(newDataSourceIds[0][j]);
          else if (BPointer != nullptr)
            scalars[j] = BPointer->at(newDataSourceIds[0][j]);
          // else: B-sourced point with no matching B field → stays 0
        }
        newData.insertNextScalarData(scalars, scalarDataLabel);
      }

      // vectors — same asymmetric treatment as scalars above.
      using VectorDataType =
          typename Domain<T, D>::PointDataType::VectorDataType;
      auto transferVectors = [&](const std::string &vectorDataLabel,
                                 const VectorDataType *APointer,
                                 const VectorDataType *BPointer) {
        using Vec = typename VectorDataType::value_type;
        VectorDataType vectors;
        vectors.resize(newlsDomain->getNumberOfPoints(), Vec{});
        // the normals of the second level set turn where its values do
        const bool turn =
            negateB &&
            vectorDataLabel == FromSurfaceMesh<T, D>::surfaceNormalsLabel;
        for (unsigned j = 0; j < newlsDomain->getNumberOfPoints(); ++j) {
          if (newDataLS[0][j]) {
            if (APointer != nullptr)
              vectors[j] = APointer->at(newDataSourceIds[0][j]);
          } else if (BPointer != nullptr) {
            vectors[j] = BPointer->at(newDataSourceIds[0][j]);
            if (turn)
              for (auto &component : vectors[j])
                component = -component;
          }
          // else: B-sourced point with no matching B field → stays
          // zero-initialised
        }
        newData.insertNextVectorData(vectors, vectorDataLabel);
      };
      for (unsigned i = 0; i < AData.getVectorDataSize(); ++i) {
        auto vectorDataLabel = AData.getVectorDataLabel(i);
        transferVectors(vectorDataLabel, AData.getVectorData(i),
                        BData.getVectorData(vectorDataLabel, true));
      }
      // a Euclidean result needs the closest points and normals of B also
      // where A has none, as when A is still empty
      if (hermite)
        for (const auto &label : {FromSurfaceMesh<T, D>::closestPointsLabel,
                                  FromSurfaceMesh<T, D>::surfaceNormalsLabel})
          if (AData.getVectorData(label, true) == nullptr &&
              BData.getVectorData(label, true) != nullptr)
            transferVectors(label, nullptr, BData.getVectorData(label, true));
    }

    newDomain.finalize();
    newDomain.segment();
    newlsDomain->setLevelSetWidth(levelSetA->getLevelSetWidth());
    newlsDomain->setNormalization(levelSetA->getNormalization());

    // a Euclidean result with Hermite data gets its whole band again from its
    // planes
    if (pruneResult && !hermite) {
      auto pruner = Prune<T, D>(newlsDomain);
      pruner.setRemoveStrayZeros(true);
      pruner.apply();

      // now we need to prune, to remove stray defined points
      Prune<T, D>(newlsDomain).apply();
    }

    // the surfaces of the operands, the second one turned for its complement:
    // the dual contouring meshes of their Hermite data, before A changes.
    // Both operands store Hermite data or have no points: the crossings of
    // an operand with values alone, as the lower level sets Advect adjusts to
    // its band, lie off its surface next to corners, and the result is
    // reinitialized from the crossings of the operands. Closest points across
    // a periodic boundary lie in another frame: periodic domains are rebuilt
    // the same way
    bool periodic = false;
    for (int k = 0; k < D; ++k)
      periodic = periodic || grid.isBoundaryPeriodic(k);
    auto exactOperand = [](const SmartPointer<Domain<T, D>> &levelSet) {
      return storesHermiteData(levelSet) || levelSet->getNumberOfPoints() == 0;
    };
    const bool exactPath = hermite && extreme != 0 && !periodic &&
                           exactOperand(levelSetA) && exactOperand(levelSetB);
    Surface surfaceA, surfaceB;
    if (exactPath) {
      surfaceA = contourOf(levelSetA, false);
      surfaceB = contourOf(levelSetB, negateB);
    }

    // a node whose value comes from an operand whose closest point lies on the
    // result's side of the other operand (inside it for a maximum, outside it
    // for a minimum, by the signed distance to the other's surface) has that
    // point as the result's closest point and keeps the operand's Hermite
    // data, which are exact also where the operand is curved and its dual
    // contouring mesh is not
    // the planes the operands' nodes store, for the normals of the rebuilt
    // nodes
    Samples samples[2];
    if (exactPath) {
      samples[0] = samplesOf(levelSetA, false, T(grid.getGridDelta()));
      samples[1] = samplesOf(levelSetB, negateB, T(grid.getGridDelta()));
    }
    KeptMap kept;
    if (exactPath && updateData) {
      const auto &AData = levelSetA->getPointData();
      const auto &BData = levelSetB->getPointData();
      // the stored closest points and normals of the operands, which an
      // operand without points may lack
      const typename PointData<T>::VectorDataType *closest[2] = {
          AData.getVectorData(FromSurfaceMesh<T, D>::closestPointsLabel, true),
          BData.getVectorData(FromSurfaceMesh<T, D>::closestPointsLabel, true)};
      const typename PointData<T>::VectorDataType *normals[2] = {
          AData.getVectorData(FromSurfaceMesh<T, D>::surfaceNormalsLabel, true),
          BData.getVectorData(FromSurfaceMesh<T, D>::surfaceNormalsLabel,
                              true)};
      // the nodes by the operand their value comes from (0: A, 1: B), where
      // the other's value there is known or would lie beyond its band, as
      // the value comes from the nearer surface only then (an operand of a
      // narrower band leaves it out at the others)
      const T halfWidths[2] = {
          T(0.5) * T(std::max(levelSetA->getLevelSetWidth(), 2)),
          T(0.5) * T(std::max(levelSetB->getLevelSetWidth(), 2))};
      std::vector<std::pair<viennahrle::Index<D>, Kept>> candidates[2];
      std::vector<Vec3D<T>> points[2];
      for (viennahrle::ConstSparseIterator<hrleDomainType> it(newDomain);
           !it.isFinished(); it.next()) {
        if (!it.isDefined())
          continue;
        const auto j = it.getPointId();
        const int side = newDataLS[0][j] ? 0 : 1;
        if (closest[side] == nullptr || normals[side] == nullptr ||
            (!otherDefined[0][j] &&
             std::abs(it.getValue()) > halfWidths[1 - side]))
          continue;
        const auto id = newDataSourceIds[0][j];
        Kept data{closest[side]->at(id), normals[side]->at(id), it.getValue()};
        if (side == 1 && negateB)
          for (auto &component : data.normal)
            component = -component;
        candidates[side].emplace_back(it.getStartIndices(), data);
        points[side].push_back(data.point);
      }
      // a closest point on the other's surface lies on the result's where the
      // two surfaces face the same way there, as on a face both bound, and
      // not where they face each other, as on a face the relative complement
      // removes together with the other
      const T tolerance =
          BooleanOperation::tolerance(T(1e-6)) * T(grid.getGridDelta());
      for (int side = 0; side < 2; ++side) {
        // an operand without a surface is inside or outside everywhere, and
        // the nodes of the result all take their values from the other
        const Surface &other = side == 0 ? surfaceB : surfaceA;
        std::vector<T> distances;
        std::vector<Vec3D<T>> otherNormals;
        if (!other.elements.empty())
          signedDistances(other, points[side], distances, otherNormals);
        for (std::size_t k = 0; k < candidates[side].size(); ++k) {
          bool keep = other.elements.empty();
          if (!keep && std::abs(distances[k]) <= tolerance)
            keep = DotProduct(candidates[side][k].second.normal,
                              otherNormals[k]) > T(0);
          else if (!keep)
            keep = extreme > 0 ? distances[k] < T(0) : distances[k] > T(0);
          if (keep)
            kept.emplace(candidates[side][k].first, candidates[side][k].second);
        }
      }
    }

    // the Hermite data of the edges the operands cross, before A changes
    typename ToDualContouringMesh<T, D>::EdgeData edgeData;
    if (hermite && extreme != 0) {
      using Contouring = ToDualContouringMesh<T, D>;
      const auto crossingsA =
          std::make_shared<typename Contouring::EdgeCrossings>(
              Contouring(levelSetA, nullptr).edgeCrossings());
      const auto crossingsB =
          std::make_shared<typename Contouring::EdgeCrossings>(
              Contouring(levelSetB, nullptr).edgeCrossings());
      const auto cuts = std::make_shared<
          std::unordered_set<viennahrle::Index<D>, IndexHash>>();
      for (const auto &nodes : cutNodes)
        cuts->insert(nodes.begin(), nodes.end());
      edgeData = [crossingsA, crossingsB, cuts, negateB, extreme](
                     const viennahrle::Index<D> &cell, int a, int b, T valueA,
                     T, typename Contouring::EdgeCrossing &crossing) {
        int d = 0;
        while (d + 1 < D && (1 << d) != b - a)
          ++d;
        const typename Contouring::EdgeKey key(cell, a * D + d);
        const auto foundA = crossingsA->find(key);
        const auto foundB = crossingsB->find(key);
        const bool hasA = foundA != crossingsA->end(),
                   hasB = foundB != crossingsB->end();
        if (!hasA && !hasB)
          return false;
        bool fromA = hasA;
        // B bounds the result on this edge only where it cuts into A at an
        // end of the edge
        bool cut = false;
        for (const int corner : {a, b}) {
          viennahrle::Index<D> node = cell;
          for (int k = 0; k < D; ++k)
            node[k] += (corner >> k) & 1;
          cut = cut || cuts->count(node) != 0;
        }
        if (hasA && hasB && cut) {
          // along the edge from corner a, which lies at the cell's lowest
          // index along d: a maximum negative at a turns positive at the
          // first crossing, a minimum positive at a negative at the first
          // one, and otherwise the result changes side at the last one
          const T tA = foundA->second.point[d] - T(cell[d]),
                  tB = foundB->second.point[d] - T(cell[d]);
          const bool first = (valueA < T(0)) == (extreme > 0);
          fromA = first ? tA <= tB : tA >= tB;
        }
        crossing = fromA ? foundA->second : foundB->second;
        if (!fromA && negateB)
          for (auto &component : crossing.normal)
            component = -component;
        return true;
      };
    }

    // the exact surface of the result from the operands' surfaces
    Surface exact;
    if (exactPath)
      exact = exactSurface(surfaceA, surfaceB, extreme, T(grid.getGridDelta()));

    levelSetA->deepCopy(newlsDomain);

    if (hermite) {
      // the band state and plane priorities of AdvectHermite no longer
      // describe the result
      auto &data = levelSetA->getPointData();
      for (int k = int(data.getScalarDataSize()) - 1; k >= 0; --k)
        if (data.getScalarDataLabel(k).rfind("Hermite", 0) == 0)
          data.eraseScalarData(k);
      for (int k = int(data.getVectorDataSize()) - 1; k >= 0; --k)
        if (data.getVectorDataLabel(k).rfind("Hermite", 0) == 0)
          data.eraseVectorData(k);
      if (exactPath && !exact.elements.empty()) {
        rebuildFrom(exact, samples, extreme);
      } else {
        Reinitialize<T, D> reinitialize(levelSetA);
        reinitialize.setEdgeData(edgeData);
        reinitialize.apply();
      }
      auto &result = levelSetA->getPointData();
      auto *closest =
          result.getVectorData(FromSurfaceMesh<T, D>::closestPointsLabel, true);
      auto *normals = result.getVectorData(
          FromSurfaceMesh<T, D>::surfaceNormalsLabel, true);
      if (!kept.empty() && closest != nullptr && normals != nullptr)
        for (viennahrle::SparseIterator<hrleDomainType> it(
                 levelSetA->getDomain());
             !it.isFinished(); it.next()) {
          if (!it.isDefined())
            continue;
          const auto found = kept.find(it.getStartIndices());
          if (found == kept.end())
            continue;
          // the operand's value and closest point, which keep the rounding
          // of the operand, the same in every row of a level set constant
          // along an axis; where the rebuilt point agrees with it to
          // round-off, the normal of the two that points more to the side of
          // the node, as at an edge of the result's surface through that
          // point or at a vertex of the facets that cut a curved part
          const auto id = it.getPointId();
          const T gridDelta = grid.getGridDelta();
          T off = std::abs(it.getDefinedValue() - found->second.value);
          for (int k = 0; k < D; ++k)
            off = std::max(
                off, std::abs((*closest)[id][k] - found->second.point[k]) /
                         gridDelta);
          bool operandNormal = true;
          if (off <= tolerance(T(1e-9))) {
            Vec3D<T> towards{};
            for (int k = 0; k < D; ++k)
              towards[k] = (it.getStartIndices()[k] * gridDelta -
                            found->second.point[k]) *
                           (it.getDefinedValue() < T(0) ? T(-1) : T(1));
            operandNormal =
                DotProduct(found->second.normal, towards) >
                DotProduct((*normals)[id], towards) + T(1e-12) * gridDelta;
          }
          it.getDefinedValue() = found->second.value;
          (*closest)[id] = found->second.point;
          if (operandNormal)
            (*normals)[id] = found->second.normal;
        }
    }
  }

  void invert() {
    auto &hrleDomain = levelSetA->getDomain();
#pragma omp parallel for
    for (unsigned p = 0; p < hrleDomain.getNumberOfSegments(); ++p) {
      auto &domainSegment = hrleDomain.getDomainSegment(p);

      // change all defined values
      for (unsigned i = 0; i < domainSegment.definedValues.size(); ++i) {
        domainSegment.definedValues[i] = -domainSegment.definedValues[i];
      }

      // add undefined values if missing
      if (domainSegment.undefinedValues.size() < 1) {
        domainSegment.undefinedValues.push_back(T(Domain<T, D>::NEG_VALUE));
      }
      if (domainSegment.undefinedValues.size() < 2) {
        if (domainSegment.undefinedValues[0] == Domain<T, D>::NEG_VALUE) {
          domainSegment.undefinedValues.push_back(T(Domain<T, D>::POS_VALUE));
        } else {
          domainSegment.undefinedValues.push_back(T(Domain<T, D>::NEG_VALUE));
        }
      }

      // change all runTypes
      // there are only two undefined runs: negative undefined (UNDEF_PT)
      // and positive undefined (UNDEF_PT+1)
      for (unsigned dim = 0; dim < D; ++dim) {
        for (unsigned c = 0; c < domainSegment.runTypes[dim].size(); ++c) {
          if (domainSegment.runTypes[dim][c] ==
              viennahrle::RunTypeValues::UNDEF_PT) {
            domainSegment.runTypes[dim][c] =
                viennahrle::RunTypeValues::UNDEF_PT + 1;
          } else if (domainSegment.runTypes[dim][c] ==
                     viennahrle::RunTypeValues::UNDEF_PT + 1) {
            domainSegment.runTypes[dim][c] =
                viennahrle::RunTypeValues::UNDEF_PT;
          }
        }
      }
    }
    levelSetA->finalize();

    // closest points stay, the stored normals turn with the values
    if (auto *normals = levelSetA->getPointData().getVectorData(
            FromSurfaceMesh<T, D>::surfaceNormalsLabel, true))
      for (auto &normal : *normals)
        for (auto &component : normal)
          component = -component;
  }

  static std::pair<T, bool> minComp(const T &a, const T &b) {
    bool AIsSmaller = a < b;
    if (AIsSmaller)
      return std::make_pair(a, true);
    else
      return std::make_pair(b, false);
  }

  static std::pair<T, bool> maxComp(const T &a, const T &b) {
    bool AIsLarger = a > b;
    if (AIsLarger)
      return std::make_pair(a, true);
    else
      return std::make_pair(b, false);
  }

  static std::pair<T, bool> relativeComplementComp(const T &a, const T &b) {
    return maxComp(a, -b);
  }

public:
  BooleanOperation() = default;

  BooleanOperation(
      SmartPointer<Domain<T, D>> passedlsDomain,
      BooleanOperationEnum passedOperation = BooleanOperationEnum::INVERT)
      : levelSetA(passedlsDomain), operation(passedOperation) {}

  BooleanOperation(
      SmartPointer<Domain<T, D>> passedlsDomainA,
      SmartPointer<Domain<T, D>> passedlsDomainB,
      BooleanOperationEnum passedOperation = BooleanOperationEnum::INTERSECT)
      : levelSetA(passedlsDomainA), levelSetB(passedlsDomainB),
        operation(passedOperation){};

  /// Set which level set to perform the boolean operation on.
  void setLevelSet(SmartPointer<Domain<T, D>> passedlsDomain) {
    levelSetA = passedlsDomain;
  }

  /// Set the level set which will be used to modify the
  /// first level set.
  void setSecondLevelSet(SmartPointer<Domain<T, D>> passedlsDomain) {
    levelSetB = passedlsDomain;
  }

  /// Set which of the operations of BooleanOperationEnum to perform.
  void setBooleanOperation(BooleanOperationEnum passedOperation) {
    operation = passedOperation;
  }

  /// Set the comparator to be used when the BooleanOperation
  /// is set to CUSTOM.
  void setBooleanOperationComparator(ComparatorType passedOperationComp) {
    operationComp = passedOperationComp;
  }

  /// Set whether to update the point data stored in the LS
  /// during this algorithm. Defaults to true.
  void setUpdatePointData(bool update) { updatePointData = update; }

  /// Set whether the resulting level set should be pruned. Defaults to true
  void setPruneResult(bool pR) { pruneResult = pR; }

  /// Perform operation.
  void apply() {
    if (levelSetA == nullptr) {
      VIENNACORE_LOG_ERROR("No level set was passed to BooleanOperation.");
      return;
    }

    if (static_cast<unsigned>(operation) < 3) {
      if (levelSetB == nullptr) {
        VIENNACORE_LOG_ERROR(
            "Only one level set was passed to BooleanOperation, "
            "although two were required.");
        return;
      }
    }

    switch (operation) {
    case BooleanOperationEnum::INTERSECT:
      booleanOpInternal(&BooleanOperation::maxComp, false, 1);
      break;
    case BooleanOperationEnum::UNION:
      booleanOpInternal(&BooleanOperation::minComp, false, -1);
      break;
    case BooleanOperationEnum::RELATIVE_COMPLEMENT:
      booleanOpInternal(&BooleanOperation::relativeComplementComp, true, 1);
      break;
    case BooleanOperationEnum::INVERT:
      invert();
      break;
    case BooleanOperationEnum::CUSTOM:
      if (operationComp == nullptr) {
        VIENNACORE_LOG_ERROR(
            "No comparator supplied to custom BooleanOperation.");
        return;
      }
      booleanOpInternal(operationComp);
    }
  }
};

// add all template specialisations for this class
PRECOMPILE_PRECISION_DIMENSION(BooleanOperation)

} // namespace viennals
