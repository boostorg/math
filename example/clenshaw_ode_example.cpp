//  Copyright Salvatore Pennacchio 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Three differential equations solved in a basis of eigenfunctions. A solution is kept as the vector of its
// coefficients and rebuilt at any point with clenshaw_recurrence. The coefficients come from the right hand side f,
// the exact solution is used only to measure the error.

#include <boost/math/tools/clenshaw.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <utility>
#include <vector>

using boost::math::tools::clenshaw_recurrence;
using boost::math::tools::clenshaw_recurrence_log;

//[clenshaw_ode_recurrences
struct legendre
{
   double x;
   std::pair<double, double> operator()(int k) const { return { (2 * k + 1) * x / (k + 1), -double(k) / (k + 1) }; }
};

struct chebyshev
{
   double x;
   std::pair<double, double> operator()(int) const { return { 2 * x, -1.0 }; }
};

// The Hermite functions, the orthonormal eigenfunctions of -u'' + x^2 u
struct hermite_function
{
   double x;
   std::pair<double, double> operator()(int k) const { return { x * std::sqrt(2.0 / (k + 1)), -std::sqrt(double(k) / (k + 1)) }; }
};
//]

//[clenshaw_ode_rebuild
double legendre_solution(const std::vector<double>& c, double x)
{
   return clenshaw_recurrence(c, legendre{ x }, 1.0, x);
}

double chebyshev_solution(const std::vector<double>& c, double x)
{
   return clenshaw_recurrence(c, chebyshev{ x }, 1.0, x);
}

// psi_0(x) = exp(-x^2 / 2) / pi^(1/4) underflows for large x, so its logarithm is passed
double hermite_solution(const std::vector<double>& c, double x)
{
   const double log_p0 = -x * x / 2 - std::log(boost::math::constants::pi<double>()) / 4;
   const double log_p1 = log_p0 + std::log(std::sqrt(2.0) * std::fabs(x));
   return clenshaw_recurrence_log(c, hermite_function{ x }, log_p0, log_p1, 1, x < 0 ? -1 : 1);
}
//]

//[clenshaw_ode_solve
// ((1 - x^2) u')' = f on (-1, 1), f and u with zero mean: the eigenvalues are -k (k + 1)
template <class F>
std::vector<double> solve_legendre(F f, int n)
{
   std::vector<double> c(n, 0.0);
   for (int k = 1; k < n; ++k)
   {
      auto integrand = [&](double x)
      {
         std::vector<double> unit(k + 1, 0.0);
         unit[k] = 1;
         return f(x) * legendre_solution(unit, x);
      };
      const double fk = (2 * k + 1) / 2.0 * boost::math::quadrature::gauss<double, 60>::integrate(integrand, -1.0, 1.0);
      c[k] = -fk / (k * (k + 1.0));
   }
   return c;
}

// (1 - x^2) u'' - x u' - u = f on (-1, 1): the eigenvalues are -(k^2 + 1)
template <class F>
std::vector<double> solve_chebyshev(F f, int n)
{
   const int m = 200;
   std::vector<double> c(n, 0.0);
   for (int k = 0; k < n; ++k)
   {
      double fk = 0;
      for (int j = 0; j < m; ++j)
      {
         const double t = boost::math::constants::pi<double>() * (j + 0.5) / m;
         fk += f(std::cos(t)) * std::cos(k * t);
      }
      fk *= (k == 0 ? 1.0 : 2.0) / m;
      c[k] = -fk / (double(k) * k + 1);
   }
   return c;
}

// -u'' + x^2 u = f on the real line: the eigenvalues are 2 k + 1
template <class F>
std::vector<double> solve_hermite(F f, int n)
{
   const double h = 0.05;
   std::vector<double> c(n, 0.0);
   for (int j = -400; j <= 400; ++j)
   {
      const double x = j * h;
      const double fx = f(x);
      double p0 = std::exp(-x * x / 2) / std::sqrt(std::sqrt(boost::math::constants::pi<double>()));
      double p1 = std::sqrt(2.0) * x * p0;
      for (int k = 0; k < n; ++k)
      {
         c[k] += h * fx * p0 / (2 * k + 1);
         const auto r = hermite_function{ x }(k + 1);
         const double p2 = r.first * p1 + r.second * p0;
         p0 = p1;
         p1 = p2;
      }
   }
   return c;
}
//]

template <class Solution, class Exact>
double largest_error(const std::vector<double>& c, Solution solution, Exact exact, double lower, double upper)
{
   double worst = 0;
   for (int i = 0; i <= 1000; ++i)
   {
      const double x = lower + (upper - lower) * i / 1000;
      const double e = std::fabs(solution(c, x) - exact(x));
      if (e > worst) { worst = e; }
   }
   return worst;
}

int main()
{
   const double mean = std::sinh(1.0);
   auto f1 = [](double x) { return std::exp(x) * (1 - x * x - 2 * x); };
   auto u1 = [mean](double x) { return std::exp(x) - mean; };
   auto f2 = [](double x) { return -(x * x + x) * std::exp(x); };
   auto u2 = [](double x) { return std::exp(x); };
   auto f3 = [](double x) { return (6 * x - 8) * std::exp(-(x - 3) * (x - 3) / 2); };
   auto u3 = [](double x) { return std::exp(-(x - 3) * (x - 3) / 2); };

   std::printf("equation,coefficients,largest_error\n");
   for (int n : { 5, 10, 15, 20, 25 })
      std::printf("legendre,%d,%.1e\n", n, largest_error(solve_legendre(f1, n), legendre_solution, u1, -1, 1));
   for (int n : { 5, 10, 15, 20, 25 })
      std::printf("chebyshev,%d,%.1e\n", n, largest_error(solve_chebyshev(f2, n), chebyshev_solution, u2, -1, 1));
   for (int n : { 10, 20, 30, 40, 50, 60 })
      std::printf("hermite,%d,%.1e\n", n, largest_error(solve_hermite(f3, n), hermite_solution, u3, -10, 16));
}
