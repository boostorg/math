//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <boost/math/distributions/categorical.hpp>
#include <boost/math/distributions/kullback_leibler_divergence.hpp>
#include <boost/math/special_functions/softmax.hpp>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#ifdef __cpp_lib_span

using namespace boost::math;

// The distribution is a view, so a container about to be destroyed is refused:
static_assert(!std::is_constructible<categorical_distribution<double>, std::vector<double> >::value, "a temporary container");
static_assert(std::is_constructible<categorical_distribution<double>, std::vector<double>&>::value, "an lvalue container");
static_assert(std::is_constructible<categorical_distribution<double>, std::span<const double> >::value, "a span");

// The expected values are from mpmath.
template <class Real>
static void test_values()
{
   using std::log;
   const std::vector<Real> w = { Real(0.5), Real(0.25), Real(0.125), 0, Real(2.5) };
   const categorical_distribution<Real> d(w);
   CHECK_EQUAL(std::size_t(5), d.size());
   CHECK_EQUAL(true, d.weights().data() == w.data());
   CHECK_ULP_CLOSE(Real(4) / 27, pdf(d, Real(0)), 2);
   CHECK_EQUAL(Real(0), pdf(d, Real(3)));
   CHECK_EQUAL(Real(0), pdf(d, Real(1.5)));
   CHECK_ULP_CLOSE(log(Real(2) / 27), logpdf(d, Real(1)), 2);
   CHECK_EQUAL(-std::numeric_limits<Real>::infinity(), logpdf(d, Real(3)));
   CHECK_ULP_CLOSE(Real(6) / 27, cdf(d, Real(1)), 2);
   CHECK_ULP_CLOSE(Real(6) / 27, cdf(d, Real(1.75)), 2);
   CHECK_EQUAL(Real(1), cdf(d, Real(4)));
   CHECK_ULP_CLOSE(Real(20) / 27, cdf(complement(d, Real(2))), 2);
   CHECK_EQUAL(Real(0), cdf(complement(d, Real(4))));
   CHECK_ULP_CLOSE(Real(3.1111111111111111111L), mean(d), 2);
   CHECK_ULP_CLOSE(Real(2.3950617283950617284L), variance(d), 4);
   CHECK_ULP_CLOSE(Real(0.82005474464583748297L), entropy(d), 4);
   CHECK_EQUAL(Real(4), mode(d));
   CHECK_EQUAL(Real(4), median(d));
   CHECK_EQUAL(Real(0), support(d).first);
   CHECK_EQUAL(Real(4), range(d).second);
   // The least k with cdf(k) >= p, so an outcome of probability zero is never returned:
   CHECK_EQUAL(Real(0), quantile(d, Real(0)));
   CHECK_EQUAL(Real(1), quantile(d, Real(0.2)));
   CHECK_EQUAL(Real(4), quantile(d, Real(0.26)));
   CHECK_EQUAL(Real(4), quantile(d, Real(1)));
   CHECK_EQUAL(Real(4), quantile(complement(d, Real(0))));
   CHECK_EQUAL(Real(4), quantile(complement(d, Real(0.74))));
   CHECK_EQUAL(Real(2), quantile(complement(d, Real(0.75))));
   CHECK_EQUAL(Real(0), quantile(complement(d, Real(1))));
   // Never an outcome of probability zero:
   const std::vector<Real> leading_zero = { 0, 0, 1 };
   CHECK_EQUAL(Real(2), quantile(categorical_distribution<Real>(leading_zero), Real(0)));
   CHECK_EQUAL(Real(2), quantile(complement(categorical_distribution<Real>(leading_zero), Real(1))));
   for (Real k = 0; k < 5; ++k)
   {
      CHECK_EQUAL(k == 3 ? Real(2) : k, quantile(d, cdf(d, k)));
      CHECK_EQUAL(k == 3 ? Real(2) : k, quantile(complement(d, cdf(complement(d, k)))));
   }

   const std::vector<Real> l = { -1, Real(0.5), 3, Real(2.25) };
   // Logits come through softmax:
   const std::vector<Real> probabilities = softmax(l);
   const categorical_distribution<Real> s(probabilities);
   CHECK_ULP_CLOSE(Real(0.05219144901583339558L), pdf(s, Real(1)), 4);
   CHECK_ULP_CLOSE(log(Real(0.05219144901583339558L)), logpdf(s, Real(1)), 4);
   CHECK_ULP_CLOSE(Real(0.69965894782886849562L), cdf(s, Real(2)), 4);
   CHECK_ULP_CLOSE(Real(0.30034105217113150438L), cdf(complement(s, Real(2))), 4);
   CHECK_ULP_CLOSE(Real(2.2248586304007350769L), mean(s), 4);
   CHECK_ULP_CLOSE(Real(0.34855304303039658277L), variance(s), 8);
   CHECK_ULP_CLOSE(Real(0.85515296664646094788L), entropy(s), 4);
   CHECK_EQUAL(Real(2), mode(s));
   CHECK_EQUAL(Real(2), quantile(s, Real(0.5)));

   // One outcome, and nearly one: the entropy of the latter comes from the small probabilities.
   const std::vector<Real> one = { 7 }, peaked = { 0, -40, -45 };
   const categorical_distribution<Real> certain(one);
   CHECK_EQUAL(Real(1), pdf(certain, Real(0)));
   CHECK_EQUAL(Real(0), entropy(certain));
   CHECK_EQUAL(Real(0), variance(certain));
   CHECK_EQUAL(Real(0), quantile(certain, Real(0.5)));
   const std::vector<Real> nearly_one = softmax(peaked);
   const categorical_distribution<Real> nearly(nearly_one);
   CHECK_ULP_CLOSE(Real(1.7549928301400786914e-16L), entropy(nearly), 4);
   CHECK_ULP_CLOSE(Real(4.3056046269025768498e-18L), mean(nearly), 4);
   CHECK_ULP_CLOSE(Real(-40), logpdf(nearly, Real(1)), 2);

   CHECK_THROW(pdf(d, Real(5)), std::domain_error);
   CHECK_THROW(cdf(d, Real(-1)), std::domain_error);
   CHECK_THROW(quantile(d, Real(1.5)), std::domain_error);
   const std::vector<Real> none, negative = { 1, -1 }, zeros = { 0, 0 }, infinite = { 0, std::numeric_limits<Real>::infinity() };
   CHECK_THROW(categorical_distribution<Real> bad(none), std::domain_error);
   CHECK_THROW(categorical_distribution<Real> bad(negative), std::domain_error);
   CHECK_THROW(categorical_distribution<Real> bad(zeros), std::domain_error);
   CHECK_THROW(categorical_distribution<Real> bad(infinite), std::domain_error);
   // Under a policy that does not throw, an invalid distribution has no parameters and its properties are NaN:
   using quiet = policies::policy<policies::domain_error<policies::ignore_error> >;
   const categorical_distribution<Real, quiet> invalid(negative);
   CHECK_EQUAL(std::size_t(0), invalid.size());
   CHECK_NAN(pdf(invalid, Real(0)));
   CHECK_NAN(cdf(invalid, Real(0)));
   CHECK_NAN(quantile(invalid, Real(0.5)));
   CHECK_NAN(mean(invalid));
   CHECK_NAN(entropy(invalid));
   CHECK_NAN(kullback_leibler_divergence(invalid, invalid));
}

static void test_extremes()
{
   const std::vector<double> tiny = { 4.9e-324, 1 };
   const categorical_distribution<> subnormal(tiny);
   CHECK_EQUAL(4.9e-324, pdf(subnormal, 0.0));
   CHECK_EQUAL(4.9e-324, cdf(subnormal, 0.0));
   CHECK_ULP_CLOSE(3.6780226492394126051e-321, entropy(subnormal), 2);
   CHECK_EQUAL(1.0, mean(subnormal));

   // Deduction from a container, an array or a span:
   const std::array<float, 3> a = { 1, 2, 1 };
   const double b[] = { 1, 2, 1 };
   CHECK_EQUAL(0.5f, pdf(categorical_distribution(a), 1.0f));
   CHECK_EQUAL(0.5, pdf(categorical_distribution(b), 1.0));
   CHECK_EQUAL(0.5, pdf(categorical_distribution(std::span(b)), 1.0));
   CHECK_EQUAL(0.5, pdf(categorical(b), 1.0));
}

// The expected values are from mpmath; the gradients are with respect to the weights.
static void test_divergence()
{
   using std::log;
   const std::vector<double> w = { 1, 2, 3, 4 }, l = { 0.5, -1, 2, 0.25 }, holed = { 0, 2, 3, 4 }, three = { 1, 2, 3 };
   const std::vector<double> v = softmax(l);
   const categorical_distribution<> p(w), q(v), zero(holed);
   double g[8];
   CHECK_ULP_CLOSE(0.53942477261458596238, kullback_leibler_divergence(p, q, &g[0], &g[4]), 4);
   CHECK_ULP_CLOSE(0.43873366546568633236, kullback_leibler_divergence(q, p), 4);
   // Scaling the weights of either changes nothing: sum_k w_k dKL/dw_k = 0.
   CHECK_ABSOLUTE_ERROR(0.0, w[0] * g[0] + w[1] * g[1] + w[2] * g[2] + w[3] * g[3], 1e-15);
   CHECK_ABSOLUTE_ERROR(0.0, v[0] * g[4] + v[1] * g[5] + v[2] * g[6] + v[3] * g[7], 1e-15);
   CHECK_EQUAL(0.0, kullback_leibler_divergence(p, p, &g[0], &g[4]));
   for (double gi : g)
      CHECK_EQUAL(0.0, gi);
   // A weight of P that is zero, and one of Q:
   CHECK_ULP_CLOSE(0.75286649573467650992, kullback_leibler_divergence(zero, q, &g[0], &g[4]), 4);
   CHECK_EQUAL(-std::numeric_limits<double>::infinity(), g[0]);
   CHECK_THROW(kullback_leibler_divergence(q, zero), std::overflow_error);
   CHECK_THROW(kullback_leibler_divergence(q, categorical_distribution<>(three)), std::domain_error);
   // softmax(0, log 3) = (1/4, 3/4) from softmax(0, 0) = (1/2, 1/2):
   const std::vector<double> a = softmax(std::vector<double>{ 0, log(3.0) }), b = softmax(std::vector<double>{ 0, 0 });
   CHECK_ULP_CLOSE(0.75 * log(1.5) - 0.25 * log(2.0), kullback_leibler_divergence(categorical_distribution<>(a), categorical_distribution<>(b)), 8);
}

int main()
{
   test_values<float>();
   test_values<double>();
   test_extremes();
   test_divergence();
   return boost::math::test::report_errors();
}

#else // The distribution needs std::span (C++20).

int main()
{
   return 0;
}

#endif
