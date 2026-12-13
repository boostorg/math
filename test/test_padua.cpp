//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#ifndef BOOST_MATH_STANDALONE
#include <boost/math/concepts/real_concept.hpp>
#endif
#include <boost/math/constants/constants.hpp>
#include <boost/math/interpolators/padua.hpp>
#include <boost/math/special_functions/chebyshev.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

#ifdef BOOST_HAS_FLOAT128
#include <boost/multiprecision/float128.hpp>
#include <boost/multiprecision/complex128.hpp>
#endif

using boost::math::interpolators::padua_family;
using boost::math::interpolators::padua_interpolant;
using boost::math::interpolators::padua_lebesgue_weights;
using boost::math::interpolators::padua_point;
using boost::math::interpolators::padua_point_type;
using boost::math::interpolators::padua_points;
using boost::math::interpolators::padua_rectangle;
using Precise = boost::multiprecision::cpp_bin_float_100;

const padua_family all_families[] = {padua_family::rotation_0, padua_family::rotation_90,
                                     padua_family::rotation_180, padua_family::rotation_270};

// The set has (n + 1)(n + 2) / 2 distinct points in the square; exactly two of them are vertices of the
// square, and the type says which of the three kinds of weight a point carries.
template <class Real>
void test_structure(unsigned n, padua_family family = padua_family::rotation_0)
{
   using std::abs;
   auto pts = padua_points<Real>(n, family);
   CHECK_EQUAL(pts.size(), static_cast<std::size_t>((n + 1) * (n + 2) / 2));
   std::size_t vertices = 0;
   Real sum = 0;
   for (std::size_t a = 0; a < pts.size(); ++a)
   {
      const auto& p = pts[a];
      CHECK_LE(Real(-1), p.x1);
      CHECK_LE(p.x1, Real(1));
      CHECK_LE(Real(-1), p.x2);
      CHECK_LE(p.x2, Real(1));
      sum += p.weight;
      const bool b1 = (p.x1 == Real(1) || p.x1 == Real(-1));
      const bool b2 = (p.x2 == Real(1) || p.x2 == Real(-1));
      if (p.type == padua_point_type::vertex)
      {
         ++vertices;
         CHECK_TRUE(b1 && b2);
      }
      else if (p.type == padua_point_type::edge)
      {
         CHECK_TRUE(b1 != b2);
      }
      else
      {
         CHECK_TRUE(!b1 && !b2);
      }
      for (std::size_t c = a + 1; c < pts.size(); ++c)
      {
         CHECK_TRUE(p.x1 != pts[c].x1 || p.x2 != pts[c].x2);
      }
   }
   CHECK_EQUAL(vertices, std::size_t(2));
   const Real eps = boost::math::tools::epsilon<Real>();
   CHECK_LE(abs(sum - Real(1)), Real(4) * Real(pts.size()) * eps);
}

// The cubature is exact for the Chebyshev measure up to total degree 2n, except for T_2n of the coordinate that
// carries the degree n + 1 grid in the first family (x1 in the first and third family, x2 in the others), whose
// sum is 1 where the integral is 0.
template <class Real>
void test_cubature(unsigned n, padua_family family = padua_family::rotation_0)
{
   using std::abs;
   auto pts = padua_points<Real>(n, family);
   const bool second = (family == padua_family::rotation_90 || family == padua_family::rotation_270);
   const Real eps = boost::math::tools::epsilon<Real>();
   for (unsigned i = 0; i <= 2 * n; ++i)
   {
      for (unsigned j = 0; i + j <= 2 * n; ++j)
      {
         Real sum = 0;
         for (const auto& p : pts)
         {
            sum += p.weight * boost::math::chebyshev_t(i, p.x1) * boost::math::chebyshev_t(j, p.x2);
         }
         const bool exception = second ? (i == 0 && j == 2 * n) : (i == 2 * n && j == 0);
         const Real expected = (i == 0 && j == 0) || exception ? Real(1) : Real(0);
         CHECK_LE(abs(sum - expected), Real(8) * Real(n) * eps);
      }
   }
}

// Every coordinate and weight against the same quantity in 100 digits.
template <class Real>
void test_against_high_precision(unsigned n, unsigned ulps, padua_family family = padua_family::rotation_0)
{
   auto pts = padua_points<Real>(n, family);
   auto ref = padua_points<Precise>(n, family);
   CHECK_EQUAL(pts.size(), ref.size());
   for (std::size_t a = 0; a < pts.size(); ++a)
   {
      CHECK_ULP_CLOSE(Real(ref[a].x1), pts[a].x1, ulps);
      CHECK_ULP_CLOSE(Real(ref[a].x2), pts[a].x2, ulps);
      CHECK_ULP_CLOSE(Real(ref[a].weight), pts[a].weight, ulps);
      CHECK_TRUE(ref[a].type == pts[a].type);
   }
}

// A polynomial of total degree n, written in the Chebyshev basis with fixed coefficients of size at most 1,
// is reproduced everywhere in the square, and the interpolant takes the given value at every node.
template <class Real>
Real test_polynomial(unsigned n, const Real& x1, const Real& x2)
{
   Real sum = 0;
   for (unsigned i = 0; i <= n; ++i)
   {
      for (unsigned j = 0; i + j <= n; ++j)
      {
         const Real c = Real(std::cos(0.7 * i + 1.3 * j + 0.5));
         sum += c * boost::math::chebyshev_t(i, x1) * boost::math::chebyshev_t(j, x2);
      }
   }
   return sum;
}

template <class Real>
void test_interpolant(unsigned n, padua_family family = padua_family::rotation_0)
{
   using std::abs;
   auto pts = padua_points<Real>(n, family);
   std::vector<Real> values;
   for (const auto& p : pts)
   {
      values.push_back(test_polynomial<Real>(n, p.x1, p.x2));
   }
   padua_interpolant<Real> f(n, values, family);
   CHECK_EQUAL(f.degree(), n);
   const Real tol = Real(64) * Real(n + 1) * Real(n + 1) * boost::math::tools::epsilon<Real>();
   for (std::size_t a = 0; a < pts.size(); ++a)
   {
      CHECK_LE(abs(f(pts[a].x1, pts[a].x2) - values[a]), tol);
   }
   for (int a = -5; a <= 5; ++a)
   {
      for (int b = -5; b <= 5; ++b)
      {
         const Real x1 = Real(a) / Real(5);
         const Real x2 = Real(b) / Real(5);
         CHECK_LE(abs(f(x1, x2) - test_polynomial<Real>(n, x1, x2)), tol);
      }
   }
}

// The four sets are different from one another, and every one is the rotation of the first by a multiple of
// 90 degrees, point by point.
template <class Real>
void test_families(unsigned n)
{
   auto first = padua_points<Real>(n);
   for (int f = 1; f < 4; ++f)
   {
      auto other = padua_points<Real>(n, all_families[f]);
      CHECK_EQUAL(other.size(), first.size());
      std::size_t common = 0;
      for (std::size_t a = 0; a < first.size(); ++a)
      {
         for (std::size_t c = 0; c < other.size(); ++c)
         {
            if (first[a].x1 == other[c].x1 && first[a].x2 == other[c].x2)
            {
               ++common;
            }
         }
         const Real x1 = first[a].x1;
         const Real x2 = first[a].x2;
         const Real e1 = f == 1 ? -x2 : (f == 2 ? -x1 : x2);
         const Real e2 = f == 1 ? x1 : (f == 2 ? -x2 : -x1);
         CHECK_EQUAL(other[a].x1, e1);
         CHECK_EQUAL(other[a].x2, e2);
         CHECK_EQUAL(other[a].weight, first[a].weight);
      }
      CHECK_TRUE(common < first.size());
   }
}

template <class Real>
Real power(const Real& x, unsigned k)
{
   Real r = 1;
   for (unsigned i = 0; i < k; ++i)
   {
      r *= x;
   }
   return r;
}

// The cubature for the Lebesgue measure: exact for every monomial of total degree at most n, on the four sets,
// with weights that add up to the area 4.
template <class Real>
void test_lebesgue(unsigned n)
{
   using std::abs;
   const Real eps = boost::math::tools::epsilon<Real>();
   const Real tol = Real(64) * Real((n + 1) * (n + 1)) * eps;
   auto weights = padua_lebesgue_weights<Real>(n);
   Real total = 0;
   for (const auto& w : weights)
   {
      total += w;
   }
   CHECK_LE(abs(total - Real(4)), tol);
   for (padua_family family : all_families)
   {
      auto pts = padua_points<Real>(n, family);
      auto lam = padua_lebesgue_weights<Real>(n, family);
      CHECK_EQUAL(lam.size(), pts.size());
      for (unsigned a = 0; a <= n; ++a)
      {
         for (unsigned b = 0; a + b <= n; ++b)
         {
            Real sum = 0;
            for (std::size_t q = 0; q < pts.size(); ++q)
            {
               sum += lam[q] * power(pts[q].x1, a) * power(pts[q].x2, b);
            }
            const Real expected = (a % 2 == 0 && b % 2 == 0) ? Real(4) / (Real(a + 1) * Real(b + 1)) : Real(0);
            CHECK_LE(abs(sum - expected), tol);
         }
      }
   }
}

// The weights against the same weights in 100 digits, relative to the size 1 / (n (n + 1)) of the weights of the
// Chebyshev measure.
template <class Real>
void test_lebesgue_against_high_precision(unsigned n)
{
   using std::abs;
   const Real eps = boost::math::tools::epsilon<Real>();
   auto lam = padua_lebesgue_weights<Real>(n);
   auto ref = padua_lebesgue_weights<Precise>(n);
   CHECK_EQUAL(lam.size(), ref.size());
   const Real tol = Real(64) * Real(n + 1) * eps / (Real(n) * Real(n + 1));
   for (std::size_t a = 0; a < lam.size(); ++a)
   {
      CHECK_LE(abs(lam[a] - Real(ref[a])), tol);
   }
}

// The integral of exp(x1 + x2) over the square is (2 sinh 1)^2; the error of the cubature falls very fast
// with n for this entire function.
template <class Real>
void test_lebesgue_exponential(unsigned n, const Real& tol)
{
   using std::abs;
   using std::exp;
   using std::sinh;
   const Real exact = Real(4) * sinh(Real(1)) * sinh(Real(1));
   for (padua_family family : all_families)
   {
      auto pts = padua_points<Real>(n, family);
      auto lam = padua_lebesgue_weights<Real>(n, family);
      Real sum = 0;
      for (std::size_t a = 0; a < pts.size(); ++a)
      {
         sum += lam[a] * exp(pts[a].x1 + pts[a].x2);
      }
      CHECK_LE(abs(sum - exact), tol);
   }
}

// The interpolant of exp(x1 + x2), an entire function, is accurate everywhere in the square, on the four sets.
template <class Real>
void test_interpolant_exponential(unsigned n, const Real& tol)
{
   using std::abs;
   using std::exp;
   for (padua_family family : all_families)
   {
      auto pts = padua_points<Real>(n, family);
      std::vector<Real> values;
      for (const auto& p : pts)
      {
         values.push_back(exp(p.x1 + p.x2));
      }
      padua_interpolant<Real> f(n, values, family);
      for (int a = -5; a <= 5; ++a)
      {
         for (int b = -5; b <= 5; ++b)
         {
            const Real x1 = Real(a) / Real(5);
            const Real x2 = Real(b) / Real(5);
            CHECK_LE(abs(f(x1, x2) - exp(x1 + x2)), tol);
         }
      }
      for (std::size_t a = 0; a < pts.size(); ++a)
      {
         CHECK_LE(abs(f(pts[a].x1, pts[a].x2) - values[a]), tol);
      }
   }
}

// A rectangle: the points are the affine image of those of the square, with the corners exact, and the weights
// for the Lebesgue measure integrate the monomials of total degree at most n over the rectangle.
template <class Real>
Real test_exact_monomial(unsigned a, unsigned b)
{
   // The integral of x^a over [0, 2] times that of y^b over [-1, 3].
   const Real ix = power(Real(2), a + 1) / Real(a + 1);
   const Real iy = (power(Real(3), b + 1) - power(Real(-1), b + 1)) / Real(b + 1);
   return ix * iy;
}

template <class Real>
void test_rectangle(unsigned n)
{
   using std::abs;
   const Real eps = boost::math::tools::epsilon<Real>();
   padua_rectangle<Real> r{Real(0), Real(2), Real(-1), Real(3)};
   for (padua_family family : all_families)
   {
      auto first = padua_points<Real>(n, family);
      auto pts = padua_points<Real>(n, family, r);
      auto lam = padua_lebesgue_weights<Real>(n, family, r);
      CHECK_EQUAL(pts.size(), first.size());
      CHECK_EQUAL(lam.size(), first.size());
      Real total = 0;
      for (std::size_t q = 0; q < pts.size(); ++q)
      {
         CHECK_LE(r.x1_min, pts[q].x1);
         CHECK_LE(pts[q].x1, r.x1_max);
         CHECK_LE(r.x2_min, pts[q].x2);
         CHECK_LE(pts[q].x2, r.x2_max);
         CHECK_LE(abs(pts[q].x1 - (Real(1) + first[q].x1)), Real(4) * eps);
         CHECK_LE(abs(pts[q].x2 - (Real(1) + Real(2) * first[q].x2)), Real(8) * eps);
         CHECK_EQUAL(pts[q].weight, first[q].weight);
         if (pts[q].type == padua_point_type::vertex)
         {
            CHECK_TRUE((pts[q].x1 == r.x1_min || pts[q].x1 == r.x1_max) && (pts[q].x2 == r.x2_min || pts[q].x2 == r.x2_max));
         }
         total += lam[q];
      }
      CHECK_LE(abs(total - Real(8)), Real(64) * Real((n + 1) * (n + 1)) * eps);
      for (unsigned a = 0; a <= n; ++a)
      {
         for (unsigned b = 0; a + b <= n; ++b)
         {
            Real sum = 0;
            for (std::size_t q = 0; q < pts.size(); ++q)
            {
               sum += lam[q] * power(pts[q].x1, a) * power(pts[q].x2, b);
            }
            const Real size = power(Real(2), a) * power(Real(3), b);
            CHECK_LE(abs(sum - test_exact_monomial<Real>(a, b)), Real(64) * Real((n + 1) * (n + 1)) * eps * size);
         }
      }
   }
}

// On the rectangle [0, 2] x [-1, 3], the interpolant of a polynomial of degree n is that polynomial, and integrate()
// is the integral of exp(x1 + x2), (e^2 - 1)(e^3 - e^-1), as well as the cubature with the weights.
template <class Real>
void test_rectangle_interpolant(unsigned n, const Real& integral_tol)
{
   using std::abs;
   using std::exp;
   const Real eps = boost::math::tools::epsilon<Real>();
   padua_rectangle<Real> r{Real(0), Real(2), Real(-1), Real(3)};
   const Real exact = (exp(Real(2)) - Real(1)) * (exp(Real(3)) - exp(Real(-1)));
   for (padua_family family : all_families)
   {
      auto pts = padua_points<Real>(n, family, r);
      std::vector<Real> poly, expo;
      for (const auto& p : pts)
      {
         poly.push_back(test_polynomial<Real>(n, p.x1 - Real(1), (p.x2 - Real(1)) / Real(2)));
         expo.push_back(exp(p.x1 + p.x2));
      }
      padua_interpolant<Real> f(n, poly, family, r);
      const Real tol = Real(64) * Real((n + 1) * (n + 1)) * eps;
      for (int a = 0; a <= 8; ++a)
      {
         for (int b = 0; b <= 8; ++b)
         {
            const Real x1 = Real(a) / Real(4);
            const Real x2 = Real(-1) + Real(b) / Real(2);
            CHECK_LE(abs(f(x1, x2) - test_polynomial<Real>(n, x1 - Real(1), (x2 - Real(1)) / Real(2))), tol);
         }
      }
      padua_interpolant<Real> g(n, expo, family, r);
      CHECK_LE(abs(g.integrate() - exact), integral_tol * exact);
      auto lam = padua_lebesgue_weights<Real>(n, family, r);
      Real sum = 0;
      for (std::size_t q = 0; q < pts.size(); ++q)
      {
         sum += lam[q] * expo[q];
      }
      CHECK_LE(abs(g.integrate() - sum), Real(64) * Real((n + 1) * (n + 1)) * eps * exact);
   }
}

// On the square, integrate() is the integral of exp(x1 + x2), (2 sinh 1)^2, on the four sets.
template <class Real>
void test_square_integrate(unsigned n, const Real& tol)
{
   using std::abs;
   using std::exp;
   using std::sinh;
   const Real exact = Real(4) * sinh(Real(1)) * sinh(Real(1));
   for (padua_family family : all_families)
   {
      auto pts = padua_points<Real>(n, family);
      std::vector<Real> values;
      for (const auto& p : pts)
      {
         values.push_back(exp(p.x1 + p.x2));
      }
      padua_interpolant<Real> f(n, values, family);
      CHECK_LE(abs(f.integrate() - exact), tol);
   }
}

// The policy of the interpolant is the one of the type: with a policy that does not throw, a point outside the
// rectangle and a wrong number of values give a NaN instead of an exception, and the object stays usable.
void test_interpolant_policy()
{
   using ignore = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>>;
   padua_rectangle<double> r{0.0, 2.0, -1.0, 3.0};
   std::vector<double> ones(10, 1.0);
   padua_interpolant<double, ignore> f(3, ones, padua_family::rotation_0, r, ignore());
   CHECK_TRUE(std::isnan(f(5.0, 0.0)));
   CHECK_TRUE(std::isnan(f(1.0, 9.0)));
   CHECK_LE(std::abs(f(0.5, 2.0) - 1.0), 1e-14);
   std::vector<double> few(5, 1.0);
   padua_interpolant<double, ignore> g(3, few, padua_family::rotation_0, r, ignore());
   CHECK_TRUE(std::isnan(g(0.5, 0.5)));
   CHECK_THROW(padua_interpolant<double>(3, few), std::domain_error);
   padua_interpolant<double> h(3, ones);
   CHECK_THROW(h(2.0, 0.0), std::domain_error);
}

void test_rectangle_errors()
{
   padua_rectangle<double> reversed{1.0, 0.0, -1.0, 1.0};
   padua_rectangle<double> flat{0.0, 1.0, 2.0, 2.0};
   const double inf = std::numeric_limits<double>::infinity();
   CHECK_THROW(padua_points<double>(3, padua_family::rotation_0, padua_rectangle<double>{0.0, inf, 0.0, 1.0}), std::domain_error);
   CHECK_THROW(padua_interpolant<double>(3, std::vector<double>(10, 1.0), padua_family::rotation_0,
                                         padua_rectangle<double>{0.0, 1.0, -inf, 1.0}), std::domain_error);
   {
      using ignore = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>>;
      const padua_rectangle<double> wide{0.0, inf, 0.0, 1.0};
      auto pts = padua_points<double, ignore>(3, padua_family::rotation_0, wide, ignore());
      CHECK_EQUAL(pts.size(), std::size_t(10));
      for (const auto& p : pts)
      {
         CHECK_EQUAL(std::isnan(p.x1) && std::isnan(p.x2) && std::isnan(p.weight), true);
      }
      auto w = padua_lebesgue_weights<double, ignore>(3, padua_family::rotation_0, wide, ignore());
      CHECK_EQUAL(w.size(), std::size_t(10));
      CHECK_EQUAL(std::isnan(w[0]), true);
      padua_interpolant<double, ignore> h(3, std::vector<double>(10, 1.0), padua_family::rotation_0, wide, ignore());
      CHECK_EQUAL(std::isnan(h(1.0, 0.5)), true);
   }
   CHECK_THROW(padua_points<double>(3, padua_family::rotation_0, reversed), std::domain_error);
   CHECK_THROW(padua_lebesgue_weights<double>(3, padua_family::rotation_0, flat), std::domain_error);
   std::vector<double> ones(10, 1.0);
   CHECK_THROW(padua_interpolant<double>(3, ones, padua_family::rotation_0, reversed), std::domain_error);
   padua_rectangle<double> r{0.0, 2.0, -1.0, 3.0};
   padua_interpolant<double> f(3, ones, padua_family::rotation_90, r);
   CHECK_THROW(f(-0.5, 0.0), std::domain_error);
   CHECK_THROW(f(1.0, 3.5), std::domain_error);
   CHECK_LE(std::abs(f(0.5, 2.0) - 1.0), 1e-14);
   CHECK_LE(std::abs(f.integrate() - 8.0), 1e-13);
   CHECK_EQUAL(f.domain().x2_max, 3.0);
}

void test_interpolant_errors()
{
   std::vector<double> values(5, 1.0);
   CHECK_THROW(padua_interpolant<double>(3, values), std::domain_error);
   std::vector<double> ones(10, 1.0);
   padua_interpolant<double> f(3, ones);
   CHECK_THROW(f(1.5, 0.0), std::domain_error);
   CHECK_THROW(f(0.0, -1.5), std::domain_error);
   CHECK_LE(std::abs(f(0.25, -0.5) - 1.0), 1e-14);
}

template <class Real>
void test_type(unsigned ulps)
{
   for (unsigned n = 1; n <= 20; ++n)
   {
      for (padua_family family : all_families)
      {
         test_structure<Real>(n, family);
         test_against_high_precision<Real>(n, ulps, family);
      }
   }
   for (unsigned n : {1u, 2u, 3u, 4u, 8u, 13u, 16u})
   {
      for (padua_family family : all_families)
      {
         test_cubature<Real>(n, family);
         test_interpolant<Real>(n, family);
      }
      test_families<Real>(n);
      test_lebesgue<Real>(n);
      test_lebesgue_against_high_precision<Real>(n);
   }
   test_lebesgue<Real>(20);
   test_lebesgue_against_high_precision<Real>(20);
}

// n = 1: three points. The first has x1 = cos(0) = 1 and x2 = cos(pi/2) = 0, on an edge of the square, with weight 1/2;
// the other two are the vertices (-1, 1) and (-1, -1), with weight 1/4 each.
void test_smallest_set()
{
   auto pts = padua_points<double>(1);
   CHECK_EQUAL(pts.size(), std::size_t(3));
   CHECK_EQUAL(pts[0].x1, 1.0);
   CHECK_EQUAL(pts[0].x2, 0.0);
   CHECK_EQUAL(pts[0].weight, 0.5);
   CHECK_TRUE(pts[0].type == padua_point_type::edge);
   CHECK_EQUAL(pts[1].x1, -1.0);
   CHECK_EQUAL(pts[1].x2, 1.0);
   CHECK_EQUAL(pts[1].weight, 0.25);
   CHECK_TRUE(pts[1].type == padua_point_type::vertex);
   CHECK_EQUAL(pts[2].x1, -1.0);
   CHECK_EQUAL(pts[2].x2, -1.0);
   CHECK_EQUAL(pts[2].weight, 0.25);
}

// n = 1: the three Lebesgue weights solve lambda_1 + lambda_2 + lambda_3 = 4 (constants), and
// lambda_1 - lambda_2 - lambda_3 = 0 (x1), lambda_2 - lambda_3 = 0 (x2 vanishes on the first point, is 1 and -1 on the others)
// so lambda = (2, 1, 1).
void test_smallest_lebesgue()
{
   auto lam = padua_lebesgue_weights<double>(1);
   CHECK_EQUAL(lam.size(), std::size_t(3));
   CHECK_LE(std::abs(lam[0] - 2.0), 1e-15);
   CHECK_LE(std::abs(lam[1] - 1.0), 1e-15);
   CHECK_LE(std::abs(lam[2] - 1.0), 1e-15);
}

void test_domain_error()
{
   CHECK_THROW(padua_points<double>(0), std::domain_error);
   using ignore = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>>;
   CHECK_EQUAL(padua_points<double>(0, padua_family::rotation_0, padua_rectangle<double>(), ignore()).size(), std::size_t(0));
}

// The Lebesgue constant of the points, the maximum over the square of the sum of the absolute values of the
// fundamental polynomials, estimated on the grid cos(a pi / (3 n)) x cos(b pi / (3 n)). Each fundamental
// polynomial is the interpolant of the values (0, ..., 1, ..., 0). Measured for n = 1, ..., 24 on two families:
// the maximum is always at a vertex of the square, it is 2 for n = 1 and 3 for n = 2, it grows like log^2(n), and
// it stays below (2 log(n + 1) / pi + 1.1)^2. The expression (4 / pi^2) log^2(n) is the leading term of the growth
// that the poster conjectures; it is exceeded for these n, so it is not used as a bound.
void test_lebesgue_constant(unsigned n_max)
{
   using std::abs;
   using std::cos;
   using std::log;
   const double pi = boost::math::constants::pi<double>();
   double previous = 0;
   for (unsigned n = 1; n <= n_max; ++n)
   {
      for (auto family : all_families)
      {
         const std::size_t count = static_cast<std::size_t>(n + 1) * (n + 2) / 2;
         std::vector<padua_interpolant<double>> basis;
         for (std::size_t i = 0; i < count; ++i)
         {
            std::vector<double> e(count, 0.0);
            e[i] = 1.0;
            basis.emplace_back(n, e, family);
         }
         const unsigned m = 3 * n;
         double largest = 0, at_vertices = 0;
         for (unsigned a = 0; a <= m; ++a)
         {
            for (unsigned b = 0; b <= m; ++b)
            {
               const double x1 = cos(pi * a / m), x2 = cos(pi * b / m);
               double sum = 0;
               for (const auto& f : basis)
               {
                  sum += abs(f(x1, x2));
               }
               largest = (std::max)(largest, sum);
               if ((a == 0 || a == m) && (b == 0 || b == m))
               {
                  at_vertices = (std::max)(at_vertices, sum);
               }
            }
         }
         CHECK_LE(largest, at_vertices + 1e-12);
         const double bound = (2 * log(n + 1.0) / pi + 1.1) * (2 * log(n + 1.0) / pi + 1.1);
         CHECK_LE(largest, bound);
         CHECK_LE(2.0 - 1e-12, largest);
         if (n == 1)
         {
            CHECK_LE(abs(largest - 2.0), 1e-12);
         }
         if (n == 2)
         {
            CHECK_LE(abs(largest - 3.0), 1e-12);
         }
         if (family == padua_family::rotation_0)
         {
            CHECK_LE(previous, largest + 1e-12);
            previous = largest;
         }
      }
   }
}

int main()
{
   test_smallest_set();
   test_smallest_lebesgue();
   test_domain_error();
   test_interpolant_errors();
   test_type<float>(4);
   test_type<double>(4);
   test_type<boost::multiprecision::cpp_bin_float_50>(4);
#ifdef BOOST_HAS_FLOAT128
   test_type<boost::multiprecision::float128>(4);
#endif
   test_rectangle_errors();
   test_interpolant_policy();
   test_rectangle<double>(8);
   test_rectangle<double>(13);
   test_rectangle<Precise>(8);
   test_rectangle_interpolant<double>(20, 1e-12);
   test_rectangle_interpolant<Precise>(20, Precise("1e-18"));
   test_square_integrate<double>(20, 1e-12);
   test_square_integrate<Precise>(20, Precise("1e-20"));
   test_interpolant_exponential<double>(20, 1e-12);
   test_interpolant_exponential<double>(40, 1e-12);
   test_interpolant_exponential<Precise>(20, Precise("1e-17"));
   test_lebesgue_exponential<double>(20, 1e-12);
   test_lebesgue_exponential<Precise>(20, Precise("1e-20"));
#ifndef BOOST_MATH_STANDALONE
   test_structure<boost::math::concepts::real_concept>(7);
   test_cubature<boost::math::concepts::real_concept>(4);
   test_lebesgue<boost::math::concepts::real_concept>(4);
#endif
   test_lebesgue_constant(12);
   return boost::math::test::report_errors();
}
