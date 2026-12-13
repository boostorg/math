//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Padua points: (n+1)(n+2)/2 points of the square [-1, 1]^2, the first known
// near-optimal set for interpolating with polynomials of total degree n, and the
// weights of the cubature formulas that they carry: the one for the Chebyshev measure
// dx1 dx2 / (pi^2 sqrt((1 - x1^2)(1 - x2^2))) and the one for the Lebesgue measure dx1 dx2.
//
// M. Caliari, S. De Marchi, A. Sommariva and M. Vianello, "Near-optimal interpolation
// and quadrature in two variables: the Padua points", poster, 5th European Congress of
// Mathematics, Amsterdam, 2008.
//
// There are four families of such points, obtained from one another by successive rotations of 90 degrees
// of the square; padua_family selects one. The weights for the Lebesgue measure are those of the integral
// of the interpolant (the nontensorial Clenshaw-Curtis cubature), written with the Chebyshev moments of
// the orthonormal basis; they are not all positive, and the rule is exact for the polynomials of total
// degree n. Every function takes the rectangle [x1_min, x1_max] x [x2_min, x2_max] as an option, the square
// [-1, 1]^2 by default: the points are the images of those of the square by the affine map of the rectangle, the
// weights of the Chebyshev measure are unchanged and those of the Lebesgue measure are multiplied by the ratio of
// the areas.

#ifndef BOOST_MATH_INTERPOLATORS_PADUA_HPP
#define BOOST_MATH_INTERPOLATORS_PADUA_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>

#ifdef BOOST_MATH_NO_CXX17_IF_CONSTEXPR
#error "The header <boost/math/interpolators/padua.hpp> requires C++17 or later."
#endif

#ifndef BOOST_MATH_BUILD_MODULE
#include <cstddef>
#include <vector>
#endif
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/sin_pi.hpp>
#include <boost/math/tools/fft.hpp>
#include <boost/math/tools/detail/complex_from_real.hpp>
#include <boost/math/constants/constants.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace interpolators {

BOOST_MATH_EXPORT enum class padua_point_type { vertex, edge, interior };

// The four families: the points of rotation_0 are those of the generating curve
// (-cos((n+1)t), -cos(nt)); the others are that set rotated by 90, 180 and 270 degrees
// counterclockwise, (x1, x2) -> (-x2, x1) once, twice, three times.
BOOST_MATH_EXPORT enum class padua_family { rotation_0, rotation_90, rotation_180, rotation_270 };

// The rectangle [x1_min, x1_max] x [x2_min, x2_max]; the default is the square [-1, 1]^2.
BOOST_MATH_EXPORT template <class Real>
struct padua_rectangle
{
   Real x1_min = Real(-1);
   Real x1_max = Real(1);
   Real x2_min = Real(-1);
   Real x2_max = Real(1);
};

BOOST_MATH_EXPORT template <class Real>
struct padua_point
{
   Real x1;
   Real x2;
   Real weight;
   padua_point_type type;
};

namespace detail {

// cos(pi * j / m) for 0 <= j <= m, written as sin(pi * (m - 2j) / (2m)). The numerator and the denominator
// are exact integers, so the argument carries one rounding and the value a few ulp, near the zero of the
// cosine as well; the value is exactly zero at j = m / 2 and odd under j -> m - j.
template <class Real, class Policy>
Real padua_cos(unsigned j, unsigned m, const Policy& pol)
{
   const Real numerator = Real(m) - Real(2) * Real(j);
   return static_cast<Real>(BOOST_MATH_NAMESPACE::sin_pi(numerator / (Real(2) * Real(m)), pol));
}

// T_0(x), ..., T_n(x) by the three-term recurrence, stable on [-1, 1].
template <class Real>
void padua_chebyshev(const Real& x, unsigned n, std::vector<Real>& t)
{
   t[0] = Real(1);
   if (n >= 1)
   {
      t[1] = x;
   }
   for (unsigned k = 2; k <= n; ++k)
   {
      t[k] = Real(2) * x * t[k - 1] - t[k - 2];
   }
}

// The rotation of a family applied to a point of the first family, and its inverse. Only exact
// negations and exchanges of the coordinates are involved.
template <class Real>
void padua_rotate(padua_family family, Real& x1, Real& x2)
{
   const Real a = x1;
   const Real b = x2;
   switch (family)
   {
   case padua_family::rotation_0:
      break;
   case padua_family::rotation_90:
      x1 = -b;
      x2 = a;
      break;
   case padua_family::rotation_180:
      x1 = -a;
      x2 = -b;
      break;
   default:
      x1 = b;
      x2 = -a;
      break;
   }
}

template <class Real>
void padua_unrotate(padua_family family, Real& x1, Real& x2)
{
   const Real a = x1;
   const Real b = x2;
   switch (family)
   {
   case padua_family::rotation_0:
      break;
   case padua_family::rotation_90:
      x1 = b;
      x2 = -a;
      break;
   case padua_family::rotation_180:
      x1 = -a;
      x2 = -b;
      break;
   default:
      x1 = -b;
      x2 = a;
      break;
   }
}

// The point of [x_min, x_max] that corresponds to t in [-1, 1]; the end points are exact, and for the interval
// [-1, 1] the point is t itself.
template <class Real>
Real padua_to_interval(const Real& t, const Real& x_min, const Real& x_max)
{
   if (t == Real(1))
   {
      return x_max;
   }
   if (t == Real(-1))
   {
      return x_min;
   }
   return (x_min + x_max) / 2 + (x_max - x_min) / 2 * t;
}

template <class Real>
Real padua_from_interval(const Real& x, const Real& x_min, const Real& x_max)
{
   if (x == x_max)
   {
      return Real(1);
   }
   if (x == x_min)
   {
      return Real(-1);
   }
   return (Real(2) * x - (x_min + x_max)) / (x_max - x_min);
}

// Raises a domain error if the rectangle is empty, reversed or has an end that is not finite. The result is true
// for a valid rectangle; otherwise it is false and bad is the value that the error handler returned, which is
// the value that the functions return in place of the points, the weights or the coefficients when the policy
// does not throw.
template <class Real, class Policy>
bool padua_check_rectangle(const padua_rectangle<Real>& r, const char* function, const Policy& pol, Real& bad)
{
   if (!(r.x1_min < r.x1_max) || !(BOOST_MATH_NAMESPACE::isfinite)(r.x1_min) || !(BOOST_MATH_NAMESPACE::isfinite)(r.x1_max))
   {
      bad = BOOST_MATH_NAMESPACE::policies::raise_domain_error<Real>(
         function, "The rectangle needs finite x1_min < x1_max, but got x1_min = %1%.", r.x1_min, pol);
      return false;
   }
   if (!(r.x2_min < r.x2_max) || !(BOOST_MATH_NAMESPACE::isfinite)(r.x2_min) || !(BOOST_MATH_NAMESPACE::isfinite)(r.x2_max))
   {
      bad = BOOST_MATH_NAMESPACE::policies::raise_domain_error<Real>(
         function, "The rectangle needs finite x2_min < x2_max, but got x2_min = %1%.", r.x2_min, pol);
      return false;
   }
   return true;
}

// The integral over [-1, 1] of phi_k, where phi_0 = 1 and phi_k = sqrt(2) T_k: 2 for k = 0, zero for odd k,
// 2 sqrt(2) / (1 - k^2) for even k.
template <class Real>
Real padua_moment(unsigned k)
{
   if (k == 0)
   {
      return Real(2);
   }
   if (k % 2 == 1)
   {
      return Real(0);
   }
   return Real(2) * BOOST_MATH_NAMESPACE::constants::root_two<Real>() / (Real(1) - Real(k) * Real(k));
}

// y[m] = sum over j = 0..last of g[j] cos(pi j m / last), for m = 0..last, by one real FFT of length 2 last:
// the sequence g[0], ..., g[last], g[last - 1], ..., g[1] has the real transform
// g[0] + (-1)^m g[last] + 2 sum over 0 < j < last of g[j] cos(pi j m / last), so the two end values are doubled.
// For a type other than float, double and long double, the header of the matching Boost.Multiprecision complex type
// (<boost/multiprecision/cpp_complex.hpp>, <boost/multiprecision/complex128.hpp>, ...) must be included.
template <class Real>
class padua_cosine_sums
{
public:
   using complex_type = BOOST_MATH_NAMESPACE::tools::detail::complex_from_real_t<Real>;

   explicit padua_cosine_sums(std::size_t last) : m_last(last), m_fft(2 * last), m_u(2 * last), m_U(last + 1) {}

   // g and y hold last + 1 values and don't overlap.
   void execute(const Real* g, Real* y)
   {
      m_u[0] = 2 * g[0];
      m_u[m_last] = 2 * g[m_last];
      for (std::size_t j = 1; j < m_last; ++j)
      {
         m_u[j] = g[j];
         m_u[2 * m_last - j] = g[j];
      }
      m_fft.transform(m_u, m_U);
      for (std::size_t m = 0; m <= m_last; ++m)
      {
         y[m] = m_U[m].real() / 2;
      }
   }

private:
   std::size_t m_last;
   BOOST_MATH_NAMESPACE::tools::real_fft<complex_type> m_fft;
   std::vector<Real> m_u;
   std::vector<complex_type> m_U;
};

// The points of the first family, ordered by the first coordinate index j (x1 = cos(j pi / n)) and then by
// the second (x2 = cos(k pi / (n + 1))), keeping j + k odd, with the Chebyshev weights.
template <class Real, class Policy>
std::vector<padua_point<Real>> padua_first_family(unsigned n, const char* function, const Policy& pol)
{
   using std::size_t;
   if (n == 0)
   {
      BOOST_MATH_NAMESPACE::policies::raise_domain_error<Real>(
         function, "The degree n must be at least 1, but got n = %1%.", Real(n), pol);
      return {};
   }
   std::vector<padua_point<Real>> points;
   points.reserve((static_cast<size_t>(n) + 1) * (static_cast<size_t>(n) + 2) / 2);
   const Real scale = Real(1) / (Real(n) * Real(n + 1));
   for (unsigned j = 0; j <= n; ++j)
   {
      const Real x1 = detail::padua_cos<Real>(j, n, pol);
      for (unsigned k = 0; k <= n + 1; ++k)
      {
         if ((j + k) % 2 == 0)
         {
            continue;
         }
         const bool b1 = (j == 0 || j == n);
         const bool b2 = (k == 0 || k == n + 1);
         padua_point<Real> p;
         p.x1 = x1;
         p.x2 = detail::padua_cos<Real>(k, n + 1, pol);
         if (b1 && b2)
         {
            p.type = padua_point_type::vertex;
            p.weight = scale / 2;
         }
         else if (b1 || b2)
         {
            p.type = padua_point_type::edge;
            p.weight = scale;
         }
         else
         {
            p.type = padua_point_type::interior;
            p.weight = 2 * scale;
         }
         points.push_back(p);
      }
   }
   return points;
}

} // namespace detail

// The points of degree n >= 1 of the chosen family, in the rectangle, with their weights for the Chebyshev measure.
// The points of the first family are ordered by the first coordinate index j (x1 = cos(j pi / n)) and
// then by the second (x2 = cos(k pi / (n + 1))), keeping j + k odd; the other families keep the same
// order, each point being the rotation of the point in the same place of the first family.
// The weight of a vertex of the square is 1 / (2 n (n + 1)), of a point on an edge 1 / (n (n + 1)),
// of an interior point 2 / (n (n + 1)); they add up to 1.
BOOST_MATH_EXPORT template <class Real, class Policy = BOOST_MATH_NAMESPACE::policies::policy<>>
std::vector<padua_point<Real>> padua_points(unsigned n, padua_family family = padua_family::rotation_0,
                                            const padua_rectangle<Real>& domain = padua_rectangle<Real>(),
                                            const Policy& pol = Policy())
{
   constexpr const char* function = "boost::math::interpolators::padua_points<%1%>(unsigned)";
   Real bad = 0;
   const bool ok = detail::padua_check_rectangle(domain, function, pol, bad);
   auto points = detail::padua_first_family<Real>(n, function, pol);
   if (!ok)
   {
      for (auto& p : points)
      {
         p.x1 = p.x2 = p.weight = bad;
      }
      return points;
   }
   for (auto& p : points)
   {
      detail::padua_rotate(family, p.x1, p.x2);
      p.x1 = detail::padua_to_interval(p.x1, domain.x1_min, domain.x1_max);
      p.x2 = detail::padua_to_interval(p.x2, domain.x2_min, domain.x2_max);
   }
   return points;
}

// The weights of the cubature formula for the Lebesgue measure dx1 dx2 on the rectangle (the square [-1, 1]^2 by default),
// in the order of padua_points<Real>(n, family): the integral of f is approximated by the sum of
// weight * f(point). The formula is exact for the polynomials of total degree at most n, the weights add up
// to the area of the rectangle (4 for the square), and the weight of a point does not depend on the family. For the point xi it is
// w(xi) * sum over j1 + j2 <= n of m(j1) m(j2) phi_j1(xi_1) phi_j2(xi_2), where w is the Chebyshev weight,
// phi_0 = 1, phi_k = sqrt(2) T_k, m(k) is the integral of phi_k over [-1, 1] (2 for k = 0, zero for odd k,
// 2 sqrt(2) / (1 - k^2) for even k), and the term (n, 0) is halved. The cost is O(n^3).
BOOST_MATH_EXPORT template <class Real, class Policy = BOOST_MATH_NAMESPACE::policies::policy<>>
std::vector<Real> padua_lebesgue_weights(unsigned n, padua_family family = padua_family::rotation_0,
                                         const padua_rectangle<Real>& domain = padua_rectangle<Real>(),
                                         const Policy& pol = Policy())
{
   (void)family;
   constexpr const char* function = "boost::math::interpolators::padua_lebesgue_weights<%1%>(unsigned)";
   Real bad = 0;
   const bool ok = detail::padua_check_rectangle(domain, function, pol, bad);
   auto points = detail::padua_first_family<Real>(n, function, pol);
   std::vector<Real> weights;
   if (!ok)
   {
      weights.assign(points.size(), bad);
      return weights;
   }
   weights.reserve(points.size());
   if (points.empty())
   {
      return weights;
   }
   const Real root_two = BOOST_MATH_NAMESPACE::constants::root_two<Real>();
   std::vector<Real> moment(n + 1);
   for (unsigned k = 0; k <= n; ++k)
   {
      moment[k] = detail::padua_moment<Real>(k);
   }
   const Real area_ratio = (domain.x1_max - domain.x1_min) * (domain.x2_max - domain.x2_min) / 4;
   std::vector<Real> t1(n + 1), t2(n + 1), partial(n + 1);
   for (const auto& p : points)
   {
      detail::padua_chebyshev(p.x1, n, t1);
      detail::padua_chebyshev(p.x2, n, t2);
      Real running = 0;
      for (unsigned k = 0; k <= n; ++k)
      {
         running += moment[k] * (k == 0 ? Real(1) : root_two) * t2[k];
         partial[k] = running;
      }
      Real sum = 0;
      for (unsigned j1 = 0; j1 <= n; ++j1)
      {
         if (moment[j1] == Real(0))
         {
            continue;
         }
         const Real tail = (j1 == n) ? partial[0] / 2 : partial[n - j1];
         sum += moment[j1] * (j1 == 0 ? Real(1) : root_two) * t1[j1] * tail;
      }
      weights.push_back(area_ratio * p.weight * sum);
   }
   return weights;
}

// The polynomial of total degree at most n that takes the given values at the Padua points of degree n.
// The values are given in the order of padua_points<Real>(n, family, domain). The interpolant is written in the
// basis of the Chebyshev polynomials orthonormal for the Chebyshev measure, with the coefficients computed by
// the cubature of the points; the coefficient of the degree-n polynomial in x1 alone is halved, as the
// formulas of the poster require. For a family other than the first, the points are the rotation of the points
// of the first family and the interpolant is that of the function composed with the rotation, evaluated at
// the point rotated back; for a rectangle, the points are mapped from the square and so is the argument.
//
// The coefficients are a two-dimensional cosine transform of the weights times the values on the two grids of
// Chebyshev-Lobatto points that the points belong to, computed with the real FFT of boost/math/tools/fft.hpp
// along each grid direction, so the construction takes O(n^2 log n) operations, the evaluation O(n^2) and
// integrate() O(n^2).
BOOST_MATH_EXPORT template <class Real, class Policy = BOOST_MATH_NAMESPACE::policies::policy<>>
class padua_interpolant
{
public:
   template <class RandomAccessContainer>
   padua_interpolant(unsigned n, const RandomAccessContainer& values,
                     padua_family family = padua_family::rotation_0,
                     const padua_rectangle<Real>& domain = padua_rectangle<Real>(),
                     const Policy& pol = Policy())
   : m_n(n), m_family(family), m_domain(domain), m_policy(pol)
   {
      constexpr const char* function = "boost::math::interpolators::padua_interpolant<%1%>(unsigned, const RandomAccessContainer&)";
      Real bad = 0;
      const bool ok = detail::padua_check_rectangle(domain, function, pol, bad);
      auto points = detail::padua_first_family<Real>(n, function, pol);
      const std::size_t width = static_cast<std::size_t>(n) + 1;
      if (!ok)
      {
         m_c.assign(width * width, bad);
         return;
      }
      if (points.empty() || points.size() != values.size())
      {
         // With a policy that does not throw, the interpolant is a table of the value that the error returns,
         // so that evaluating it returns that value and never reads outside the table.
         bad = BOOST_MATH_NAMESPACE::policies::raise_domain_error<Real>(
            function, "The degree n = %1% needs (n + 1)(n + 2)/2 values.", Real(n), pol);
         m_c.assign(width * width, bad);
         return;
      }
      const Real root_two = BOOST_MATH_NAMESPACE::constants::root_two<Real>();
      const std::size_t rows = width, cols = width + 1;
      // f[j * cols + k] = weight * value at the point (j, k), and zero where j + k is even.
      std::vector<Real> f(rows * cols, Real(0));
      std::size_t index_of_point = 0;
      for (unsigned j = 0; j <= n; ++j)
      {
         for (unsigned k = 0; k <= n + 1; ++k)
         {
            if ((j + k) % 2 == 0)
            {
               continue;
            }
            f[j * cols + k] = points[index_of_point].weight * static_cast<Real>(values[index_of_point]);
            ++index_of_point;
         }
      }
      // The coefficient (j1, j2) is s(j1) s(j2) sum_j sum_k f(j, k) cos(pi j1 j / n) cos(pi j2 k / (n + 1)),
      // with s(0) = 1 and s(q) = sqrt(2): a cosine sum along j for every k, then along k for every j1.
      detail::padua_cosine_sums<Real> along_x(n), along_y(n + 1);
      std::vector<Real> line(cols), sums(cols), h(rows * cols);
      for (unsigned k = 0; k <= n + 1; ++k)
      {
         for (unsigned j = 0; j <= n; ++j)
         {
            line[j] = f[j * cols + k];
         }
         along_x.execute(line.data(), sums.data());
         for (unsigned j1 = 0; j1 <= n; ++j1)
         {
            h[j1 * cols + k] = sums[j1];
         }
      }
      m_c.assign(width * width, Real(0));
      for (unsigned j1 = 0; j1 <= n; ++j1)
      {
         along_y.execute(h.data() + j1 * cols, sums.data());
         for (unsigned j2 = 0; j1 + j2 <= n; ++j2)
         {
            m_c[index(j1, j2)] = (j1 == 0 ? Real(1) : root_two) * (j2 == 0 ? Real(1) : root_two) * sums[j2];
         }
      }
      m_c[index(n, 0)] /= 2;
   }

   Real operator()(Real x1, Real x2) const
   {
      constexpr const char* function = "boost::math::interpolators::padua_interpolant<%1%>::operator()(%1%, %1%)";
      if (!(x1 >= m_domain.x1_min) || !(x1 <= m_domain.x1_max))
      {
         return BOOST_MATH_NAMESPACE::policies::raise_domain_error<Real>(
            function, "The point must be in the rectangle, but got x1 = %1%.", x1,
            m_policy);
      }
      if (!(x2 >= m_domain.x2_min) || !(x2 <= m_domain.x2_max))
      {
         return BOOST_MATH_NAMESPACE::policies::raise_domain_error<Real>(
            function, "The point must be in the rectangle, but got x2 = %1%.", x2,
            m_policy);
      }
      const Real root_two = BOOST_MATH_NAMESPACE::constants::root_two<Real>();
      Real y1 = detail::padua_from_interval(x1, m_domain.x1_min, m_domain.x1_max);
      Real y2 = detail::padua_from_interval(x2, m_domain.x2_min, m_domain.x2_max);
      detail::padua_unrotate(m_family, y1, y2);
      // phi[j2] = phi_j2(y2), on the stack for a small degree.
      Real small[small_degree + 1];
      std::vector<Real> large;
      Real* phi = small;
      if (m_n > small_degree)
      {
         large.resize(m_n + 1);
         phi = large.data();
      }
      phi[0] = Real(1);
      phi[1] = root_two * y2;
      if (m_n >= 2)
      {
         phi[2] = root_two * (2 * y2 * y2 - 1);
      }
      for (unsigned k = 3; k <= m_n; ++k)
      {
         phi[k] = 2 * y2 * phi[k - 1] - phi[k - 2];
      }
      // Clenshaw's recurrence in y1 over the rows.
      Real b1 = 0, b2 = 0;
      for (unsigned j1 = m_n; j1 >= 1; --j1)
      {
         const Real b0 = root_two * row_at(j1, phi) + 2 * y1 * b1 - b2;
         b2 = b1;
         b1 = b0;
      }
      return row_at(0, phi) + y1 * b1 - b2;
   }

   // The integral of the interpolant over the whole rectangle, which is the cubature of the values with the
   // weights of padua_lebesgue_weights, computed from the coefficients and the moments of the basis in
   // O(n^2) operations. The integral over the rectangle is the integral over the square times the ratio of the
   // areas, and the rotations of the square leave it unchanged.
   Real integrate() const
   {
      std::vector<Real> moment(m_n + 1);
      for (unsigned k = 0; k <= m_n; ++k)
      {
         moment[k] = detail::padua_moment<Real>(k);
      }
      Real sum = 0;
      for (unsigned j1 = 0; j1 <= m_n; j1 += 2)
      {
         Real row = 0;
         for (unsigned j2 = 0; j1 + j2 <= m_n; j2 += 2)
         {
            row += m_c[index(j1, j2)] * moment[j2];
         }
         sum += row * moment[j1];
      }
      return sum * (m_domain.x1_max - m_domain.x1_min) * (m_domain.x2_max - m_domain.x2_min) / 4;
   }

   unsigned degree() const { return m_n; }

   const padua_rectangle<Real>& domain() const { return m_domain; }

private:
   enum : unsigned { small_degree = 32 };

   // sum over j2 of c(j1, j2) phi[j2]. Four partial sums, so that the additions do not wait for one another.
   Real row_at(unsigned j1, const Real* phi) const
   {
      const Real* c = m_c.data() + index(j1, 0);
      const unsigned count = m_n - j1 + 1;
      Real s0 = 0, s1 = 0, s2 = 0, s3 = 0;
      unsigned j2 = 0;
      for (; j2 + 4 <= count; j2 += 4)
      {
         s0 += c[j2] * phi[j2];
         s1 += c[j2 + 1] * phi[j2 + 1];
         s2 += c[j2 + 2] * phi[j2 + 2];
         s3 += c[j2 + 3] * phi[j2 + 3];
      }
      for (; j2 < count; ++j2)
      {
         s0 += c[j2] * phi[j2];
      }
      return (s0 + s1) + (s2 + s3);
   }

   std::size_t index(unsigned j1, unsigned j2) const
   {
      return static_cast<std::size_t>(j1) * (m_n + 1) + j2;
   }

   unsigned m_n;
   padua_family m_family;
   padua_rectangle<Real> m_domain;
   Policy m_policy;
   std::vector<Real> m_c;
};

} BOOST_MATH_NAMESPACE_END

#endif
