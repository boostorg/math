//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <boost/math/distributions/kullback_leibler_divergence.hpp>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#ifndef BOOST_MATH_STANDALONE
#include <boost/multiprecision/cpp_bin_float.hpp>
#endif

using namespace boost::math;

#ifdef __cpp_lib_span
// Categorical distributions are views: the vectors outlive them here.
template <class Real>
static Real weights_divergence(const std::vector<Real>& p, const std::vector<Real>& q, typename std::vector<Real>::value_type* gradient_p = nullptr, typename std::vector<Real>::value_type* gradient_q = nullptr)
{
   return kullback_leibler_divergence(categorical_distribution<Real>(p), categorical_distribution<Real>(q), gradient_p, gradient_q);
}

#endif

static void check(double computed, double expected)
{
   CHECK_ULP_CLOSE(expected, computed, 8);
}

// Expected values are the textbook closed forms evaluated with 100 digits.
// The first pair of each family differs by parts in 2^24, where those closed forms lose all their digits in double.
static void test_spot_values()
{
   check(kullback_leibler_divergence(exponential_distribution<>(1.5), exponential_distribution<>(1.5000000894069672)), 1.7763567688141747e-15);
   check(kullback_leibler_divergence(exponential_distribution<>(1.5), exponential_distribution<>(40)), 22.383252320660894);
   check(kullback_leibler_divergence(poisson_distribution<>(7.25), poisson_distribution<>(7.2500004321336746)), 1.2878586573902766e-14);
   check(kullback_leibler_divergence(poisson_distribution<>(7.25), poisson_distribution<>(0.125)), 22.31321182646154);
   check(kullback_leibler_divergence(rayleigh_distribution<>(2.5), rayleigh_distribution<>(2.5000001490116119)), 7.1054266517402695e-15);
   check(kullback_leibler_divergence(rayleigh_distribution<>(2.5), rayleigh_distribution<>(0.375)), 39.650204474672684);
   check(kullback_leibler_divergence(normal_distribution<>(3, 2), normal_distribution<>(3.0000002384185791, 2.0000001192092896)), 1.0658139836438266e-14);
   check(kullback_leibler_divergence(normal_distribution<>(3, 2), normal_distribution<>(-1, 0.25)), 157.42055845832016);
   check(kullback_leibler_divergence(lognormal_distribution<>(3, 2), lognormal_distribution<>(3.0000002384185791, 2.0000001192092896)), 1.0658139836438266e-14);
   check(kullback_leibler_divergence(laplace_distribution<>(3, 2), laplace_distribution<>(3.0000002384185791, 2.0000001192092896)), 8.881783349968365e-15);
   check(kullback_leibler_divergence(laplace_distribution<>(3, 2), laplace_distribution<>(-1, 0.25)), 14.003240724213066);
   check(kullback_leibler_divergence(cauchy_distribution<>(3, 2), cauchy_distribution<>(3.0000002384185791, 2.0000001192092896)), 4.4408918338028365e-15);
   check(kullback_leibler_divergence(cauchy_distribution<>(3, 2), cauchy_distribution<>(-1, 0.25)), 2.354347027552635);
   check(kullback_leibler_divergence(uniform_distribution<>(1, 2), uniform_distribution<>(0.99999994039535522, 2.0000001192092896)), 1.7881391833896223e-07);
   check(kullback_leibler_divergence(uniform_distribution<>(1, 2), uniform_distribution<>(-3, 7.5)), 2.3513752571634776);
   check(kullback_leibler_divergence(pareto_distribution<>(2.0000001192092896, 3), pareto_distribution<>(2, 3.0000001788139343)), 1.7881394143159905e-07);
   check(kullback_leibler_divergence(pareto_distribution<>(5, 3), pareto_distribution<>(2, 0.5)), 1.4165715018317993);
   check(kullback_leibler_divergence(bernoulli_distribution<>(0.29999999999999999), bernoulli_distribution<>(0.30000001788139341)), 7.6129577008265816e-16);
   check(kullback_leibler_divergence(bernoulli_distribution<>(0.29999999999999999), bernoulli_distribution<>(0.999)), 4.2248645433326768);
   check(kullback_leibler_divergence(geometric_distribution<>(0.29999999999999999), geometric_distribution<>(0.30000001788139341)), 2.5376525669421941e-15);
   check(kullback_leibler_divergence(geometric_distribution<>(0.29999999999999999), geometric_distribution<>(0.999)), 14.082881811108924);
   check(kullback_leibler_divergence(binomial_distribution<>(40, 0.29999999999999999), binomial_distribution<>(40, 0.30000001788139341)), 3.0451830803306328e-14);
   check(kullback_leibler_divergence(extreme_value_distribution<>(3, 2), extreme_value_distribution<>(3.0000002384185791, 2.0000001192092896)), 7.3408710473359736e-15);
   check(kullback_leibler_divergence(extreme_value_distribution<>(3, 2), extreme_value_distribution<>(3.5, 2.5)), 0.045295125114791564);
   check(kullback_leibler_divergence(extreme_value_distribution<>(3, 2), extreme_value_distribution<>(-1, 0.25)), 16.965605530875575);
   check(kullback_leibler_divergence(gamma_distribution<>(3, 2), gamma_distribution<>(3.0000001788139343, 1.9999997615814422)), 6.3138945417232032e-15);
   check(kullback_leibler_divergence(gamma_distribution<>(3, 2), gamma_distribution<>(0.0625, 40)), 2.0943966928351299);
   check(kullback_leibler_divergence(gamma_distribution<>(1000000000, 2), gamma_distribution<>(1000000001, 2)), 5.0000000008333331e-10);
   check(kullback_leibler_divergence(inverse_gamma_distribution<>(3, 2), inverse_gamma_distribution<>(3.0000001788139343, 2.0000002384185862)), 6.3138945417233547e-15);
   check(kullback_leibler_divergence(inverse_gamma_distribution<>(3, 2), inverse_gamma_distribution<>(0.0625, 40)), 61.569930158640879);
   check(kullback_leibler_divergence(chi_squared_distribution<>(5), chi_squared_distribution<>(5.0000002980232239)), 5.4440645810044719e-15);
   check(kullback_leibler_divergence(chi_squared_distribution<>(5), chi_squared_distribution<>(300)), 496.00918318968115);
   check(kullback_leibler_divergence(beta_distribution<>(3, 5), beta_distribution<>(3.0000001788139343, 4.9999997019767939)), 1.5196611917445897e-14);
   check(kullback_leibler_divergence(beta_distribution<>(3, 5), beta_distribution<>(0.0625, 400)), 205.07083561155727);
   check(kullback_leibler_divergence(beta_distribution<>(100000000, 0.5), beta_distribution<>(100000003, 0.50000002980232239)), 1.5224226697281105e-15);
   check(kullback_leibler_divergence(beta_distribution<>(9.9999999999999995e-07, 1.9999999999999999e-07), beta_distribution<>(3.0000000000000001e-06, 2.4999999999999999e-07)), 0.21624426623187426);

   const double n = 1 + 1.0 / (1 << 24);
#ifdef __cpp_lib_span
   std::vector<double> p = { 0.5, 0.25, 0.125, 0, 2.5 }, q = { 1.5 * n, 0.75, 0.375 / n, 0.001, 7.5 };
   check(weights_divergence(p, q), 9.8760554460866268e-05);
#endif

   // The rest are from mpmath.
   const dirichlet alpha({ 0.5, 2, 3.25, 40 });
   check(kullback_leibler_divergence(alpha, dirichlet({ 0.5 * n, 2 / n, 3.25, 40 * n })), 2.0538289426592888e-14);
   check(kullback_leibler_divergence(alpha, dirichlet({ 3, 0.125, 1, 8 })), 10.905873543148404);
   check(kullback_leibler_divergence(continuous_bernoulli(0.3), continuous_bernoulli(0.3 * n)), 2.915587030090217e-16);
   check(kullback_leibler_divergence(continuous_bernoulli(0.3), continuous_bernoulli(0.9)), 0.37633728249904064);
   check(kullback_leibler_divergence(continuous_bernoulli(1 - std::ldexp(1.0, -40)), continuous_bernoulli(0.25)), 2.8818418239845807);
   // A well-conditioned covariance; the error grows with its condition number.
#ifdef __cpp_lib_mdspan
   const double e = std::ldexp(1.0, -24);
   const double covariance[] = { 4, 1, 0.5, 1, 3, 0.25, 0.5, 0.25, 2 };
   const double close[] = { 4 + e, 1 + e / 2, 0.5, 1 + e / 2, 3 - e, 0.25 + e / 4, 0.5, 0.25 + e / 4, 2 + 2 * e };
   const double other[] = { 1, 0, 0, 0, 2, 0.5, 0, 0.5, 5 };
   const multivariate_normal base({ 1, 2, 3 }, std::mdspan(covariance, 3, 3));
   CHECK_ULP_CLOSE(1.4497292218061371e-14, kullback_leibler_divergence(multivariate_normal({ 1 + 4 * e, 2, 3 - 2 * e }, std::mdspan(close, 3, 3)), base), 32);
   CHECK_ULP_CLOSE(3.3807212757685705, kullback_leibler_divergence(multivariate_normal({ 1, 2, 3 }, std::mdspan(other, 3, 3)), multivariate_normal({ 0, 0, 0 }, std::mdspan(covariance, 3, 3))), 32);
#endif
}

template <class Real>
static void test_zero_and_infinite()
{
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(exponential_distribution<Real>(3), exponential_distribution<Real>(3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(poisson_distribution<Real>(3), poisson_distribution<Real>(3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(rayleigh_distribution<Real>(3), rayleigh_distribution<Real>(3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(normal_distribution<Real>(1, 3), normal_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(lognormal_distribution<Real>(1, 3), lognormal_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(laplace_distribution<Real>(1, 3), laplace_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(cauchy_distribution<Real>(1, 3), cauchy_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(uniform_distribution<Real>(1, 3), uniform_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(pareto_distribution<Real>(1, 3), pareto_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(bernoulli_distribution<Real>(Real(0.3)), bernoulli_distribution<Real>(Real(0.3))));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(binomial_distribution<Real>(9, Real(0.3)), binomial_distribution<Real>(9, Real(0.3))));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(binomial_distribution<Real>(0, Real(0.3)), binomial_distribution<Real>(0, 0)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(geometric_distribution<Real>(Real(0.3)), geometric_distribution<Real>(Real(0.3))));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(extreme_value_distribution<Real>(1, 3), extreme_value_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(gamma_distribution<Real>(1, 3), gamma_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(inverse_gamma_distribution<Real>(1, 3), inverse_gamma_distribution<Real>(1, 3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(chi_squared_distribution<Real>(3), chi_squared_distribution<Real>(3)));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(beta_distribution<Real>(1, 3), beta_distribution<Real>(1, 3)));
#ifdef __cpp_lib_span
   // Proportional weights are the same distribution:
   std::vector<Real> p = { Real(0.125), 0, Real(0.75), 3 }, q = { Real(0.375), 0, Real(2.25), 9 };
   CHECK_EQUAL(Real(0), weights_divergence(p, q));
#endif

   const dirichlet_distribution<Real> alpha({ Real(0.5), 2, 7 });
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(alpha, alpha));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(continuous_bernoulli_distribution<Real>(Real(0.3)), continuous_bernoulli_distribution<Real>(Real(0.3))));
   // A beta distribution is a Dirichlet distribution with two concentrations:
   CHECK_EQUAL(kullback_leibler_divergence(beta_distribution<Real>(2, 3), beta_distribution<Real>(4, 1)),
               kullback_leibler_divergence(dirichlet_distribution<Real>({ 2, 3 }), dirichlet_distribution<Real>({ 4, 1 })));
   CHECK_THROW(kullback_leibler_divergence(alpha, dirichlet_distribution<Real>({ 1, 2 })), std::domain_error);
   using quiet = policies::policy<policies::domain_error<policies::ignore_error> >;
   CHECK_NAN(kullback_leibler_divergence(dirichlet_distribution<Real, quiet>({ 0, 1 }), dirichlet_distribution<Real, quiet>({ 1, 1 })));
   CHECK_NAN(kullback_leibler_divergence(gamma_distribution<Real, quiet>(-1, 2), gamma_distribution<Real, quiet>(1, 2)));
   CHECK_NAN(kullback_leibler_divergence(beta_distribution<Real, quiet>(0, 2), beta_distribution<Real, quiet>(1, 2)));
   CHECK_NAN(kullback_leibler_divergence(continuous_bernoulli_distribution<Real, quiet>(Real(2)), continuous_bernoulli_distribution<Real, quiet>(Real(2))));
#ifdef __cpp_lib_mdspan
   using std::ldexp;
   Real c[] = { 2, Real(0.5), Real(0.5), 1 }, one[] = { 1 }, small[] = { ldexp(Real(1), -70) }, negative[] = { -1 };
   const multivariate_normal_distribution<Real> gaussian({ 1, 2 }, std::mdspan(c, 2, 2)), unit({ 0 }, std::mdspan(one, 1, 1));
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(gaussian, gaussian));
   // A covariance of P far smaller than that of Q: (r - 1 - log(r)) / 2 with r = 2^-70.
   CHECK_ULP_CLOSE(Real(23.760151319598084), kullback_leibler_divergence(multivariate_normal_distribution<Real>({ 0 }, std::mdspan(small, 1, 1)), unit), 2);
   CHECK_THROW(kullback_leibler_divergence(gaussian, unit), std::domain_error);
   const multivariate_normal_distribution<Real, quiet> invalid({ 0 }, std::mdspan(negative, 1, 1));
   CHECK_NAN(kullback_leibler_divergence(invalid, invalid));
#endif

   // P is not absolutely continuous with respect to Q:
   CHECK_THROW(kullback_leibler_divergence(uniform_distribution<Real>(0, 3), uniform_distribution<Real>(1, 3)), std::overflow_error);
   CHECK_THROW(kullback_leibler_divergence(pareto_distribution<Real>(1, 3), pareto_distribution<Real>(2, 3)), std::overflow_error);
   CHECK_THROW(kullback_leibler_divergence(bernoulli_distribution<Real>(Real(0.5)), bernoulli_distribution<Real>(1)), std::overflow_error);
   CHECK_THROW(kullback_leibler_divergence(geometric_distribution<Real>(Real(0.5)), geometric_distribution<Real>(1)), std::overflow_error);
#ifdef __cpp_lib_span
   q[0] = 0;
   CHECK_THROW(weights_divergence(p, q), std::overflow_error);
#endif

   CHECK_THROW(kullback_leibler_divergence(binomial_distribution<Real>(9, Real(0.3)), binomial_distribution<Real>(8, Real(0.3))), std::domain_error);
#ifdef __cpp_lib_span
   q[0] = -1;
   CHECK_THROW(weights_divergence(p, q), std::domain_error);
   q[0] = 1;
   q.pop_back();
   CHECK_THROW(weights_divergence(p, q), std::domain_error);
#endif

#ifdef __cpp_lib_span
   // Weights are normalised, whatever their scale; log(3)/3 here:
   using std::ldexp;
   for (int e : { -70, 0, 60 })
   {
      std::vector<Real> x = { ldexp(Real(1), e), ldexp(Real(3), e), ldexp(Real(2), e) }, y = { ldexp(Real(3), e), ldexp(Real(1), e), ldexp(Real(2), e) };
      CHECK_ULP_CLOSE(Real(0.36620409622270322), weights_divergence(x, y), 2);
   }
#endif

   // The ends of the Bernoulli family: -log(1 - q) and -log(q).
   using std::log;
   CHECK_ULP_CLOSE(-log(Real(0.75)), kullback_leibler_divergence(bernoulli_distribution<Real>(0), bernoulli_distribution<Real>(Real(0.25))), 2);
   CHECK_ULP_CLOSE(-log(Real(0.25)), kullback_leibler_divergence(bernoulli_distribution<Real>(1), bernoulli_distribution<Real>(Real(0.25))), 2);
   Real edge;  // d/dq of -log(1 - q) at 0, and of -log(q) at 1
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(bernoulli_distribution<Real>(0), bernoulli_distribution<Real>(0), nullptr, &edge));
   CHECK_EQUAL(Real(1), edge);
   CHECK_EQUAL(Real(0), kullback_leibler_divergence(bernoulli_distribution<Real>(1), bernoulli_distribution<Real>(1), nullptr, &edge));
   CHECK_EQUAL(Real(-1), edge);
}

// Random pairs a few ulps to a few percent apart: positive in Low, and equal to the result in High.
template <class Low, class High>
static void test_against_higher_precision(int trials, int ulps)
{
   std::mt19937_64 gen(12345);
   std::uniform_real_distribution<double> u(0, 1);
   using std::ldexp;
   for (int i = 0; i < trials; ++i)
   {
      const Low a = static_cast<Low>(std::exp(-3 + 9 * u(gen))), b = static_cast<Low>(std::exp(-3 + 9 * u(gen)));
      const Low c = a * (1 + ldexp(Low(u(gen) - 0.5), -static_cast<int>(20 * u(gen)))), d = b * (1 + ldexp(Low(u(gen) - 0.5), -static_cast<int>(20 * u(gen))));
      if (a == c || b == d)
         continue;
      // Locations within a scale of each other:
      const Low m = static_cast<Low>(u(gen)), k = m + (c - a) / a * d;
      const Low normal = kullback_leibler_divergence(normal_distribution<Low>(m, b), normal_distribution<Low>(k, d));
      const Low gumbel = kullback_leibler_divergence(extreme_value_distribution<Low>(m, b), extreme_value_distribution<Low>(k, d));
      const Low gamma = kullback_leibler_divergence(gamma_distribution<Low>(a, b), gamma_distribution<Low>(c, d));
      const Low beta = kullback_leibler_divergence(beta_distribution<Low>(a, b), beta_distribution<Low>(c, d));
      CHECK_TRUE(normal > 0 && gumbel > 0 && gamma > 0 && beta > 0);
      const High A = a, B = b, C = c, D = d, M = m, K = k;
      CHECK_ULP_CLOSE(static_cast<Low>(kullback_leibler_divergence(normal_distribution<High>(M, B), normal_distribution<High>(K, D))), normal, ulps);
      CHECK_ULP_CLOSE(static_cast<Low>(kullback_leibler_divergence(extreme_value_distribution<High>(M, B), extreme_value_distribution<High>(K, D))), gumbel, ulps);
      CHECK_ULP_CLOSE(static_cast<Low>(kullback_leibler_divergence(gamma_distribution<High>(A, B), gamma_distribution<High>(C, D))), gamma, ulps);
      CHECK_ULP_CLOSE(static_cast<Low>(kullback_leibler_divergence(beta_distribution<High>(A, B), beta_distribution<High>(C, D))), beta, ulps);
   }
}

// Gradients against central differences of the value, which are good to about 1e-10 for these well separated pairs.
template <class F>
static void check_gradient(F value, std::vector<double> x, const std::vector<double>& gradient)
{
   for (std::size_t i = 0; i < x.size(); ++i)
   {
      const double xi = x[i], h = 1e-5;
      x[i] = xi + h;
      const double up = value(x);
      x[i] = xi - h;
      const double down = value(x);
      x[i] = xi;
      CHECK_ABSOLUTE_ERROR((up - down) / (2 * h), gradient[i], 1e-8);
   }
}

using doubles = std::vector<double>;

// The gradients of a family at x, which holds P's parameters and then Q's: against differences, with either
// pointer null, and at Q = P, which is a minimum.
template <class F>
static void check_family(F f, const doubles& x)
{
   const std::size_t n = x.size() / 2;
   doubles g(2 * n), only(n);
   CHECK_EQUAL(f(x, nullptr, nullptr), f(x, &g[0], &g[n]));
   check_gradient([&](const doubles& y) { return f(y, nullptr, nullptr); }, x, g);
   f(x, nullptr, &only[0]);
   CHECK_EQUAL(g[n], only[0]);
   f(x, &only[0], nullptr);
   CHECK_EQUAL(g[0], only[0]);
   doubles same(x.begin(), x.begin() + n);
   same.insert(same.end(), x.begin(), x.begin() + n);
   f(same, &g[0], &g[n]);
   for (double gi : g)
      CHECK_EQUAL(0.0, gi);
}

static void test_gradients()
{
   std::vector<double> g(4);
   const double value = kullback_leibler_divergence(normal_distribution<>(0.25, 1.5), normal_distribution<>(-1, 0.75), &g[0], &g[2]);
   CHECK_EQUAL(kullback_leibler_divergence(normal_distribution<>(0.25, 1.5), normal_distribution<>(-1, 0.75)), value);
   check_gradient([](const std::vector<double>& x) { return kullback_leibler_divergence(normal_distribution<>(x[0], x[1]), normal_distribution<>(x[2], x[3])); }, { 0.25, 1.5, -1, 0.75 }, g);
   // Nearby, from the closed forms in 100 digits: these are differences of parts in 2^24, exactly representable.
   const double e = std::ldexp(1.0, -24);
   kullback_leibler_divergence(normal_distribution<>(0.25, 1.5), normal_distribution<>(0.25 - 3 * e, 1.5 * (1 + e)), &g[0], &g[2]);
   CHECK_ULP_CLOSE(7.9472850226618541e-08, g[0], 4);
   CHECK_ULP_CLOSE(-7.947285259509404e-08, g[1], 4);
   CHECK_ULP_CLOSE(-7.9472850226618541e-08, g[2], 4);
   CHECK_ULP_CLOSE(7.9472838384241721e-08, g[3], 4);
   // Equal distributions are a minimum; either pointer may be null.
   g.assign(4, 1);
   kullback_leibler_divergence(normal_distribution<>(0.25, 1.5), normal_distribution<>(0.25, 1.5), nullptr, &g[2]);
   CHECK_EQUAL(0.0, g[2]);
   CHECK_EQUAL(0.0, g[3]);
   CHECK_EQUAL(1.0, g[0]);


   // Each family at a well separated pair, P's parameters and then Q's.
#define ONE(family) [](const doubles& y, double* gp, double* gq) { return kullback_leibler_divergence(family<>(y[0]), family<>(y[1]), gp, gq); }
#define TWO(family) [](const doubles& y, double* gp, double* gq) { return kullback_leibler_divergence(family<>(y[0], y[1]), family<>(y[2], y[3]), gp, gq); }
   check_family(ONE(exponential_distribution), { 2, 0.5 });
   check_family(ONE(poisson_distribution), { 4.5, 1.5 });
   check_family(ONE(bernoulli_distribution), { 0.3, 0.6 });
   check_family(ONE(chi_squared_distribution), { 3.5, 7 });
   check_family(TWO(laplace_distribution), { 0.5, 2, -1, 0.5 });
   check_family(TWO(laplace_distribution), { -3, 0.25, 1, 0.5 });
   check_family(TWO(cauchy_distribution), { 0.5, 2, -1, 0.5 });
   check_family(TWO(gamma_distribution), { 2.5, 1.5, 4, 0.5 });
   check_family(TWO(inverse_gamma_distribution), { 3, 2, 1.5, 0.5 });
   check_family(TWO(beta_distribution), { 2.5, 1.5, 1, 4 });
#undef ONE
#undef TWO
   // Nearby, against mpmath: gamma and beta at (2.5, 1.5) and (2.5 (1 + e), 1.5 (1 - 2 e)).
   g.assign(4, 0);
   kullback_leibler_divergence(gamma_distribution<>(2.5, 1.5), gamma_distribution<>(2.5 * (1 + e), 1.5 * (1 - 2 * e)), &g[0], &g[2]);
   CHECK_ULP_CLOSE(4.6140304098607323e-8, g[0], 8);
   CHECK_ULP_CLOSE(9.9341098310411724e-8, g[1], 8);
   CHECK_ULP_CLOSE(-4.6140299615570479e-8, g[2], 8);
   CHECK_ULP_CLOSE(-9.9341110152794888e-8, g[3], 8);
   kullback_leibler_divergence(beta_distribution<>(2.5, 1.5), beta_distribution<>(2.5 * (1 + e), 1.5 * (1 - 2 * e)), &g[0], &g[2]);
   CHECK_ULP_CLOSE(-8.1527582890936424e-8, g[0], 8);
   CHECK_ULP_CLOSE(1.5869707606825115e-7, g[1], 8);
   CHECK_ULP_CLOSE(8.1527580304089563e-8, g[2], 8);
   CHECK_ULP_CLOSE(-1.58697089282855e-7, g[3], 8);
   kullback_leibler_divergence(chi_squared_distribution<>(5), chi_squared_distribution<>(5 * (1 + e)), &g[0], &g[1]);
   CHECK_ULP_CLOSE(-3.6534499831515168e-8, g[0], 8);
   CHECK_ULP_CLOSE(3.6534498520319347e-8, g[1], 8);
   float gf[4];
   kullback_leibler_divergence(gamma_distribution<float>(2.5f, 1.5f), gamma_distribution<float>(4.0f, 0.5f), gf, gf + 2);
   kullback_leibler_divergence(gamma_distribution<>(2.5, 1.5), gamma_distribution<>(4, 0.5), &g[0], &g[2]);
   for (int i = 0; i < 4; ++i)
      CHECK_ULP_CLOSE(static_cast<float>(g[i]), gf[i], 8);

   const doubles a_p = { 0.5, 2, 3.25 }, a_q = { 3, 0.75, 1 }, a_near = { 0.5 * (1 + e), 2 * (1 - 2 * e), 3.25 * (1 + 3 * e) };
   g.assign(6, 0);
   kullback_leibler_divergence(dirichlet(a_p), dirichlet(a_q), &g[0], &g[3]);
   check_gradient([](const doubles& y) { return kullback_leibler_divergence(dirichlet(doubles(y.begin(), y.begin() + 3)), dirichlet(doubles(y.begin() + 3, y.end()))); }, { 0.5, 2, 3.25, 3, 0.75, 1 }, g);
   kullback_leibler_divergence(dirichlet(a_p), dirichlet(a_near), &g[0], &g[3]);
   const double dirichlet_near[] = { -7.6322542169809929e-8, 2.2451028776247713e-7, -1.3834905659544909e-7, 7.6322537191466226e-8, -2.2451029675294056e-7, 1.3834903744938203e-7 };
   for (int i = 0; i < 6; ++i)
      CHECK_ULP_CLOSE(dirichlet_near[i], g[i], 16);
   kullback_leibler_divergence(dirichlet(a_p), dirichlet(a_p), &g[0], &g[3]);
   for (double gi : g)
      CHECK_EQUAL(0.0, gi);

#ifdef __cpp_lib_span
   const doubles w_p = { 1, 2, 3, 4 }, w_q = { 2, 0.5, 8, 1 }, w_near = { 1 + e, 2 * (1 - 2 * e), 3 * (1 + 3 * e), 4 };
   g.assign(8, 0);
   CHECK_EQUAL(weights_divergence(w_p, w_q), weights_divergence(w_p, w_q, &g[0], &g[4]));
   check_gradient([](const doubles& y) { return weights_divergence(doubles(y.begin(), y.begin() + 4), doubles(y.begin() + 4, y.end())); }, { 1, 2, 3, 4, 2, 0.5, 8, 1 }, g);
   // Scaling either set of weights changes nothing:
   CHECK_ABSOLUTE_ERROR(0.0, g[0] * 1 + g[1] * 2 + g[2] * 3 + g[3] * 4, 1e-15);
   CHECK_ABSOLUTE_ERROR(0.0, g[4] * 2 + g[5] * 0.5 + g[6] * 8 + g[7] * 1, 1e-15);
   weights_divergence(w_p, w_near, &g[0], &g[4]);
   const double weights_near[] = { -2.3841862528683637e-9, 1.5497207712655939e-8, -1.4305113786861201e-8, 3.5762780470350219e-9, 2.3841855636419662e-9, -1.5497208934789516e-8, 1.4305111676549699e-8, -3.5762785586257496e-9 };
   for (int i = 0; i < 8; ++i)
      CHECK_ULP_CLOSE(weights_near[i], g[i], 8);
   // A weight of P that is zero has an infinite derivative, and that of Q there is 1 / sum(q):
   weights_divergence(doubles{ 0, 1, 3 }, doubles{ 2, 1, 5 }, &g[0], &g[4]);
   CHECK_EQUAL(-std::numeric_limits<double>::infinity(), g[0]);
   CHECK_ULP_CLOSE(0.125, g[4], 1);
   weights_divergence(w_p, w_p, nullptr, &g[4]);
   for (int i = 4; i < 8; ++i)
      CHECK_EQUAL(0.0, g[i]);
#endif

#ifdef __cpp_lib_mdspan
   // mean (2), then the covariance (s11, s21, s22), of P and then of Q.
   auto unpack = [](const std::vector<double>& x, double* gp, double* gq) {
      const double a[] = { x[2], x[3], x[3], x[4] }, b[] = { x[7], x[8], x[8], x[9] };
      return kullback_leibler_divergence(multivariate_normal({ x[0], x[1] }, std::mdspan(a, 2, 2)), multivariate_normal({ x[5], x[6] }, std::mdspan(b, 2, 2)), gp, gq);
   };
   const std::vector<double> x = { 0.25, 1, 2, 0.5, 1.5, -1, 0.5, 1, -0.25, 3 };
   double gp[6], gq[6];
   unpack(x, gp, gq);
   // The matrix of derivatives is symmetric, and an off-diagonal parameter moves two of its elements:
   CHECK_ULP_CLOSE(gp[3], gp[4], 4);
   CHECK_ULP_CLOSE(gq[3], gq[4], 4);
   check_gradient([&](const std::vector<double>& y) { return unpack(y, nullptr, nullptr); }, x, { gp[0], gp[1], gp[2], 2 * gp[3], gp[5], gq[0], gq[1], gq[2], 2 * gq[3], gq[5] });
   unpack({ 0.25, 1, 2, 0.5, 1.5, 0.25, 1, 2, 0.5, 1.5 }, gp, gq);
   for (int i = 0; i < 6; ++i)
   {
      CHECK_EQUAL(0.0, gp[i]);
      CHECK_EQUAL(0.0, gq[i]);
   }
#endif
}

// Densities given as functions, against the closed forms.
static void test_densities()
{
   const double inf = std::numeric_limits<double>::infinity();
   const normal_distribution<> n1(0.25, 1), n2(0.5, 1.5), n3(0.25, 1 + std::ldexp(1.0, -20));
   auto density = [](const normal_distribution<>& d) { return [d](double x) { return pdf(d, x); }; };
   CHECK_MOLLIFIED_CLOSE(kullback_leibler_divergence(n1, n2), kullback_leibler_divergence(density(n1), density(n2), -inf, inf), 1e-9);
   // About 5e-13: positive, where the integral of p log(p / q) would be noise.
   CHECK_MOLLIFIED_CLOSE(kullback_leibler_divergence(n1, n3) * 1e12, kullback_leibler_divergence(density(n1), density(n3), -inf, inf) * 1e12, 1e-6);
   CHECK_EQUAL(0.0, kullback_leibler_divergence(density(n1), density(n1), -inf, inf));

   const beta_distribution<> b1(2, 3), b2(4, 1);
   // q underflows near zero long before p does, which is not an infinite divergence:
   const double beta = kullback_leibler_divergence([&](double x) { return pdf(b1, x); }, [&](double x) { return pdf(b2, x); }, 0, 1);
   CHECK_MOLLIFIED_CLOSE(kullback_leibler_divergence(b1, b2), beta, 1e-9);
   // Half-infinite, in float:
   const exponential_distribution<float> e1(1.5f), e2(4.0f);
   const float exponential = kullback_leibler_divergence([&](float x) { return pdf(e1, x); }, [&](float x) { return pdf(e2, x); }, 0.0f, std::numeric_limits<float>::infinity());
   CHECK_MOLLIFIED_CLOSE(kullback_leibler_divergence(e1, e2), exponential, 1e-4f);

   // P much narrower than Q: q / p overflows in P's tails, and a P that no node sees is an error, not KL = 1.
   const normal_distribution<> narrow(0, 0.1), unit(0, 1), spike(3, 0.01);
   CHECK_MOLLIFIED_CLOSE(kullback_leibler_divergence(narrow, unit), kullback_leibler_divergence(density(narrow), density(unit), -inf, inf), 1e-9);
   CHECK_THROW(kullback_leibler_divergence(density(spike), density(unit), -inf, inf), boost::math::evaluation_error);
#ifdef __cpp_lib_span
   // A subnormal weight of P:
   const std::vector<double> tiny = { 4.9e-324, 1 }, even = { 0.5, 0.5 };
   CHECK_ULP_CLOSE(0.69314718055994530942, weights_divergence(tiny, even), 2);
#endif
   CHECK_ULP_CLOSE(0.69314718055994530942, kullback_leibler_divergence(bernoulli_distribution<>(4.9e-324), bernoulli_distribution<>(0.5)), 2);

   // Shapes so large that the Stirling terms underflow, and an invalid one with gradients under a quiet policy:
   CHECK_ULP_CLOSE(kullback_leibler_divergence(gamma_distribution<double>(1e14, 1), gamma_distribution<double>(2e14, 1)) / 1e14, kullback_leibler_divergence(gamma_distribution<float>(1e14f, 1), gamma_distribution<float>(2e14f, 1)) / 1e14f, 8);
   using silent = policies::policy<policies::domain_error<policies::ignore_error> >;
   double gg[4];
   CHECK_NAN(kullback_leibler_divergence(gamma_distribution<double, silent>(-1e300, 2), gamma_distribution<double, silent>(1, 2), gg, gg + 2));

   auto one = [](double) { return 1.0; };
   CHECK_THROW(kullback_leibler_divergence(one, [](double x) { return x < 0.5 ? 2.0 : 0.0; }, 0.0, 1.0), std::overflow_error);
   CHECK_THROW(kullback_leibler_divergence(one, [](double x) { return 2 * x - 0.5; }, 0.0, 1.0), std::domain_error);
   CHECK_THROW(kullback_leibler_divergence([](double x) { return 2 * x - 0.5; }, one, 0.0, 1.0), std::domain_error);
   using quiet = policies::policy<policies::domain_error<policies::ignore_error> >;
   CHECK_NAN(kullback_leibler_divergence(one, [](double) { return -1.0; }, 0.0, 1.0, quiet()));
}

int main()
{
   test_spot_values();
   test_zero_and_infinite<float>();
   test_zero_and_infinite<double>();
   test_against_higher_precision<float, double>(200, 8);
   test_densities();
   test_gradients();
#ifndef BOOST_MATH_STANDALONE
   test_against_higher_precision<double, boost::multiprecision::cpp_bin_float_50>(20, 8);
#endif
   return boost::math::test::report_errors();
}
