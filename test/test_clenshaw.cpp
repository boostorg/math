//  Copyright Salvatore Pennacchio 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// The references are the sums computed with the forward recurrence in a type with more digits and a much larger range.

#include "math_unit_test.hpp"
#include <boost/math/tools/clenshaw.hpp>
#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

using boost::math::tools::clenshaw_recurrence;
using boost::math::tools::clenshaw_recurrence_log;
using boost::math::tools::clenshaw_recurrence_minimal;
using boost::multiprecision::cpp_bin_float_50;
using boost::multiprecision::cpp_bin_float_100;

template <class T> struct chebyshev_t
{
   T x;
   std::pair<T, T> operator()(int) const { return std::pair<T, T>(T(2) * x, T(-1)); }
};
template <class T> struct legendre_t
{
   T x;
   std::pair<T, T> operator()(int k) const { return std::pair<T, T>(T(2 * k + 1) * x / T(k + 1), T(-k) / T(k + 1)); }
};
template <class T> struct laguerre_t
{
   T x;
   std::tuple<T, T> operator()(int k) const { return std::tuple<T, T>((T(2 * k + 1) - x) / T(k + 1), T(-k) / T(k + 1)); }
};
template <class T> struct hermite_t
{
   T x;
   std::pair<T, T> operator()(int k) const { return std::pair<T, T>(T(2) * x, T(-2 * k)); }
};
// The Hermite functions psi_k(x) = H_k(x) exp(-x^2 / 2) / sqrt(2^k k! sqrt(pi)), which stay bounded
template <class T> struct hermite_function_t
{
   T x;
   std::pair<T, T> operator()(int k) const
   {
      using std::sqrt;
      return std::pair<T, T>(x * sqrt(T(2) / T(k + 1)), -sqrt(T(k) / T(k + 1)));
   }
};

template <class R, class T, class Recurrence>
R forward_sum(const std::vector<T>& c, Recurrence recurrence, R p0, R p1)
{
   using std::get;
   R sum = static_cast<R>(c[0]) * p0;
   for (std::size_t k = 1; k < c.size(); ++k)
   {
      sum += static_cast<R>(c[k]) * p1;
      const auto r = recurrence(static_cast<int>(k));
      const R next = get<0>(r) * p1 + get<1>(r) * p0;
      p0 = p1;
      p1 = next;
   }
   return sum;
}

template <class T>
std::vector<T> inverse_coefficients(int n)
{
   std::vector<T> c;
   for (int k = 0; k <= n; ++k)
      c.push_back(T(1) / T(k + 1));
   return c;
}

template <class T, class R>
void test_families(int ulps)
{
   const std::vector<T> c = inverse_coefficients<T>(60);
   const T x = T(3) / 10, y = T(9) / 4, z = T(7) / 2;
   const T legendre = static_cast<T>(forward_sum<R>(c, legendre_t<R>{R(x)}, R(1), R(x)));
   CHECK_ULP_CLOSE(legendre, clenshaw_recurrence(c, legendre_t<T>{x}, T(1), x), ulps);
   const T laguerre = static_cast<T>(forward_sum<R>(c, laguerre_t<R>{R(y)}, R(1), R(1) - R(y)));
   CHECK_ULP_CLOSE(laguerre, clenshaw_recurrence(c, laguerre_t<T>{y}, T(1), T(1) - y), ulps);
   // H_60(3.5) is of order 1e50, above the range of float
   const std::vector<T> short_c = inverse_coefficients<T>(30);
   const T hermite = static_cast<T>(forward_sum<R>(short_c, hermite_t<R>{R(z)}, R(1), R(2) * R(z)));
   CHECK_ULP_CLOSE(hermite, clenshaw_recurrence(short_c, hermite_t<T>{z}, T(1), T(2) * z), ulps);
}

template <class T, class R>
void test_extreme_coefficients(int ulps)
{
   using std::ldexp;
   // a tiny last coefficient followed, downwards, by a much larger one
   std::vector<T> c(91, T(0));
   c[90] = ldexp(T(1), std::numeric_limits<T>::min_exponent + 2);
   c[40] = ldexp(T(1), std::numeric_limits<T>::max_exponent / 8);
   const T expected = static_cast<T>(forward_sum<R>(c, chebyshev_t<R>{R(3)}, R(1), R(3)));
   CHECK_ULP_CLOSE(expected, clenshaw_recurrence(c, chebyshev_t<T>{T(3)}, T(1), T(3)), ulps);
}

// p_0 = exp(-x^2 / 2) / pi^(1/4), with or without underflow in T
template <class T, class R>
void test_hermite_functions(int x, int n)
{
   using std::exp; using std::log; using std::sqrt;
   const std::vector<T> c = inverse_coefficients<T>(n);
   const R rx = x;
   const R p0 = exp(-rx * rx / 2) / sqrt(sqrt(boost::math::constants::pi<R>()));
   const T expected = static_cast<T>(forward_sum<R>(c, hermite_function_t<R>{rx}, p0, sqrt(R(2)) * rx * p0));
   const T tx = x;
   const T log_p0 = -tx * tx / 2 - log(boost::math::constants::pi<T>()) / 4;
   const T log_p1 = log_p0 + log(sqrt(T(2)) * tx);
   // log(p_0) is itself rounded, so the error grows with x^2
   const T tol = std::numeric_limits<T>::epsilon() * (4 * x * x + 200);
   CHECK_MOLLIFIED_CLOSE(expected, clenshaw_recurrence_log(c, hermite_function_t<T>{tx}, log_p0, log_p1), tol);
}

// The b_k overflow here while the sum does not
void test_large_intermediate_values()
{
   std::vector<double> c;
   for (int k = 0; k <= 800; ++k)
      c.push_back(1e20 / (k + 1));
   const cpp_bin_float_50 x = 37;
   const cpp_bin_float_50 p0 = exp(-x * x / 2) / sqrt(sqrt(boost::math::constants::pi<cpp_bin_float_50>()));
   const double expected = static_cast<double>(forward_sum<cpp_bin_float_50>(c, hermite_function_t<cpp_bin_float_50>{x}, p0, sqrt(cpp_bin_float_50(2)) * x * p0));
   const double q0 = std::exp(-37.0 * 37.0 / 2) / std::sqrt(std::sqrt(boost::math::constants::pi<double>()));
   const double computed = clenshaw_recurrence(c, hermite_function_t<double>{37.0}, q0, std::sqrt(2.0) * 37.0 * q0);
   CHECK_MOLLIFIED_CLOSE(expected, computed, 1e-12);
}

template <class T>
void test_edges()
{
   using std::exp; using std::log;
   const chebyshev_t<T> r{T(3)};
   const std::vector<T> empty, one(1, T(5)), two{T(5), T(2)};
   CHECK_EQUAL(T(0), clenshaw_recurrence(empty, r, T(1), T(3)));
   CHECK_EQUAL(T(5), clenshaw_recurrence(one, r, T(1), T(3)));
   CHECK_EQUAL(T(11), clenshaw_recurrence(two, r, T(1), T(3)));
   CHECK_ULP_CLOSE(T(11), clenshaw_recurrence_log(two, r, T(0), T(log(T(3)))), 8);
   // p_1 < 0 and p_1 = 0
   CHECK_ULP_CLOSE(T(-1), clenshaw_recurrence_log(two, r, T(0), T(log(T(3))), 1, -1), 8);
   CHECK_ULP_CLOSE(T(5), clenshaw_recurrence_log(two, r, T(0), -std::numeric_limits<T>::infinity()), 1);

   // T_n(3) is above 2^(2.5 n - 1), so this index overflows every type
   const int n = std::numeric_limits<T>::max_exponent / 2;
   std::vector<T> big(n + 1, T(0));
   big[n] = 1;
   CHECK_THROW(clenshaw_recurrence(big, r, T(1), T(3)), std::overflow_error);
   CHECK_THROW(clenshaw_recurrence_log(big, r, T(0), T(log(T(3)))), std::overflow_error);
   using namespace boost::math::policies;
   const auto quiet = make_policy(overflow_error<ignore_error>());
   CHECK_EQUAL(std::numeric_limits<T>::infinity(), clenshaw_recurrence(big, r, T(1), T(3), quiet));
   CHECK_EQUAL(std::numeric_limits<T>::infinity(), clenshaw_recurrence_log(big, r, T(0), T(log(T(3))), quiet));
}

// J_(k+1) = (2 k / x) J_k - J_(k-1)
template <class T> struct bessel_j_t
{
   T x;
   std::pair<T, T> operator()(int k) const { return std::pair<T, T>(T(2 * k) / x, T(-1)); }
};

template <class T>
void test_minimal_bessel(int ulps)
{
   using wide = cpp_bin_float_100;
   // 2.404825557695773 is next to a zero of J_0
   const double points[] = { 0.5, 2.0, 2.404825557695773, 4.5, 10.0, 40.0, 100.0 };
   const int lengths[] = { 0, 1, 10, 30, 60 };
   for (double point : points)
   {
      const T x = static_cast<T>(point);
      const wide wx = static_cast<wide>(x);
      const T p0 = static_cast<T>(boost::math::cyl_bessel_j(0, wx));
      const T p1 = static_cast<T>(boost::math::cyl_bessel_j(1, wx));
      for (int n : lengths)
      {
         const std::vector<T> c = inverse_coefficients<T>(n);
         wide expected = 0;
         for (int k = 0; k <= n; ++k)
            expected += static_cast<wide>(c[k]) * boost::math::cyl_bessel_j(k, wx);
         CHECK_ULP_CLOSE(static_cast<T>(expected), clenshaw_recurrence_minimal(c, bessel_j_t<T>{x}, p0, p1), ulps);
      }
   }
}

template <class T>
void test_minimal_edges()
{
   using std::ldexp;
   const bessel_j_t<T> r{T(2)};
   const std::vector<T> empty, one(1, T(5)), two{T(5), T(2)};
   CHECK_EQUAL(T(0), clenshaw_recurrence_minimal(empty, r, T(1), T(3)));
   CHECK_EQUAL(T(5), clenshaw_recurrence_minimal(one, r, T(1), T(3)));
   CHECK_EQUAL(T(0), clenshaw_recurrence_minimal(two, r, T(0), T(0)));

   // a tiny argument, where 2 k / x is huge: J_0 = 1, J_1 = x / 2, and J_2 = x^2 / 8 is far below one ulp
   const T x = ldexp(T(1), -std::numeric_limits<T>::max_exponent / 2);
   const std::vector<T> c = inverse_coefficients<T>(20);
   CHECK_ULP_CLOSE(T(1), clenshaw_recurrence_minimal(c, bessel_j_t<T>{x}, T(1), x / 2), 4);

   // coefficients near the top of the range
   const T big = ldexp(T(1), std::numeric_limits<T>::max_exponent - 4);
   const std::vector<T> large(11, big);
   const T p0 = static_cast<T>(boost::math::cyl_bessel_j(0, cpp_bin_float_50(2)));
   const T p1 = static_cast<T>(boost::math::cyl_bessel_j(1, cpp_bin_float_50(2)));
   const std::vector<T> unit(11, T(1));
   CHECK_ULP_CLOSE(big * clenshaw_recurrence_minimal(unit, r, p0, p1), clenshaw_recurrence_minimal(large, r, p0, p1), 4);

   // Legendre polynomials inside (-1, 1) have no dominant solution
   CHECK_THROW(clenshaw_recurrence_minimal(two, legendre_t<T>{T(0.5)}, T(1), T(0.5)), boost::math::evaluation_error);
}

// Three differential equations solved in a basis of eigenfunctions: the coefficients come from the right hand side,
// the exact solution is used only to check the function rebuilt from them. See example/clenshaw_ode_example.cpp.
void test_ode_legendre()
{
   // ((1 - x^2) u')' = f with zero mean, u = exp(x) - sinh(1)
   const auto f = [](double x) { return std::exp(x) * (1 - x * x - 2 * x); };
   std::vector<double> c(20, 0.0);
   for (int k = 1; k < 20; ++k)
   {
      std::vector<double> unit(k + 1, 0.0);
      unit[k] = 1;
      const auto integrand = [&](double x) { return f(x) * clenshaw_recurrence(unit, legendre_t<double>{x}, 1.0, x); };
      c[k] = -(2 * k + 1) / 2.0 * boost::math::quadrature::gauss<double, 60>::integrate(integrand, -1.0, 1.0) / (k * (k + 1.0));
   }
   for (int i = -20; i <= 20; ++i)
   {
      const double x = i / 20.0;
      CHECK_ABSOLUTE_ERROR(std::exp(x) - std::sinh(1.0), clenshaw_recurrence(c, legendre_t<double>{x}, 1.0, x), 1e-13);
   }
}

void test_ode_chebyshev()
{
   // (1 - x^2) u'' - x u' - u = f, u = exp(x)
   const int m = 200;
   std::vector<double> c(20, 0.0);
   for (int k = 0; k < 20; ++k)
   {
      double fk = 0;
      for (int j = 0; j < m; ++j)
      {
         const double a = boost::math::constants::pi<double>() * (j + 0.5) / m;
         const double x = std::cos(a);
         fk -= (x * x + x) * std::exp(x) * std::cos(k * a);
      }
      c[k] = -fk * (k == 0 ? 1.0 : 2.0) / m / (k * k + 1.0);
   }
   for (int i = -20; i <= 20; ++i)
   {
      const double x = i / 20.0;
      CHECK_ABSOLUTE_ERROR(std::exp(x), clenshaw_recurrence(c, chebyshev_t<double>{x}, 1.0, x), 1e-13);
   }
}

void test_ode_harmonic_oscillator()
{
   // -u'' + x^2 u = f on the real line, u = exp(-(x - 3)^2 / 2)
   const int n = 50;
   const double h = 0.05;
   const double root4_pi = std::sqrt(std::sqrt(boost::math::constants::pi<double>()));
   std::vector<double> c(n, 0.0);
   for (int j = -400; j <= 400; ++j)
   {
      const double x = j * h;
      const double f = (6 * x - 8) * std::exp(-(x - 3) * (x - 3) / 2);
      double p0 = std::exp(-x * x / 2) / root4_pi;
      double p1 = std::sqrt(2.0) * x * p0;
      for (int k = 0; k < n; ++k)
      {
         c[k] += h * f * p0 / (2 * k + 1);
         const auto r = hermite_function_t<double>{x}(k + 1);
         const double p2 = r.first * p1 + r.second * p0;
         p0 = p1;
         p1 = p2;
      }
   }
   for (int i = -20; i <= 32; ++i)
   {
      const double x = i / 2.0;
      const double log_p0 = -x * x / 2 - std::log(root4_pi);
      const double log_p1 = log_p0 + std::log(std::sqrt(2.0) * std::fabs(x));
      const double u = clenshaw_recurrence_log(c, hermite_function_t<double>{x}, log_p0, log_p1, 1, x < 0 ? -1 : 1);
      CHECK_ABSOLUTE_ERROR(std::exp(-(x - 3) * (x - 3) / 2), u, 1e-13);
   }
}

int main()
{
   test_ode_legendre();
   test_ode_chebyshev();
   test_ode_harmonic_oscillator();

   test_families<float, cpp_bin_float_50>(100);
   test_families<double, cpp_bin_float_50>(100);
   test_families<long double, cpp_bin_float_50>(100);
   test_families<cpp_bin_float_50, cpp_bin_float_100>(1000);

   test_extreme_coefficients<float, cpp_bin_float_50>(400);
   test_extreme_coefficients<double, cpp_bin_float_50>(400);
   test_extreme_coefficients<long double, cpp_bin_float_100>(400);

   test_hermite_functions<float, cpp_bin_float_50>(15, 300);
   test_hermite_functions<double, cpp_bin_float_50>(10, 800);
   test_hermite_functions<double, cpp_bin_float_50>(40, 1200);
   test_hermite_functions<double, cpp_bin_float_50>(100, 6000);
   test_hermite_functions<long double, cpp_bin_float_50>(40, 1200);
   test_hermite_functions<cpp_bin_float_50, cpp_bin_float_100>(40, 1200);

   test_large_intermediate_values();

   test_edges<float>();
   test_edges<double>();
   test_edges<long double>();

   // The largest errors are at x = 100, where the terms are more than 20 times the sum: 70 ulp with g++ 13
   test_minimal_bessel<float>(100);
   test_minimal_bessel<double>(100);
   test_minimal_bessel<long double>(100);
   test_minimal_bessel<cpp_bin_float_50>(100);

   test_minimal_edges<float>();
   test_minimal_edges<double>();
   test_minimal_edges<long double>();

   return boost::math::test::report_errors();
}
