//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <boost/math/distributions/continuous_bernoulli.hpp>
#include <limits>
#include <random>
#include <stdexcept>

using namespace boost::math;

// From mpmath, by quadrature of the density: lambda, logit, pdf(1/4), cdf(1/4), its complement, mean, variance,
// skewness, kurtosis, entropy, quantile(1/8).
static const double data[][11] = {
   { 0.2999999999999999889, -0.84729786038720366658, 1.1997201746921557665, 0.33406325475211288046, 0.66593674524788711954, 0.43022250114382866372, 0.080425152206194661115, 0.29258174151880602639, 1.9186146709995896097, -0.029386202232129087076, 0.087463896249962840928 },
   { 0.50000000093132257462, 3.7252902984619140668e-9, 0.99999999906867742524, 0.24999999965075403463, 0.75000000034924596537, 0.50000000031044085821, 0.083333333333333333276, -1.2904784139758924361e-9, 1.8000000000000000023, -5.7824115865893569927e-19, 0.12500000020372681339 },
   { 0.99999904632568359375, 13.862942657524135034, 0.00042306414165798083675, 0.000029563952921398718893, 0.99997043604707860128, 0.92786619666931417076, 0.0052024694913882470067, -1.998008475612030516, 8.9669641019504683466, -1.6292334586124906895, 0.85000047123134275756 },
   { 9.0949470177292823792e-13, -27.725887222396902882, 0.027076061740652757389, 0.99902343750090838448, 0.00097656249909161552125, 0.036067376021315773604, 0.0013008556122190955161, 1.9999999827128674216, 8.9999994709349672786, -2.322366533558365215, 0.0048161269485553691424 },
};

static void test_spot_values()
{
   for (const auto& row : data)
   {
      const continuous_bernoulli d(row[0]);
      CHECK_ULP_CLOSE(row[1], d.logit(), 2);
      CHECK_ULP_CLOSE(row[2], pdf(d, 0.25), 8);
      CHECK_ULP_CLOSE(row[2], std::exp(logpdf(d, 0.25)), 8);
      CHECK_ULP_CLOSE(row[3], cdf(d, 0.25), 8);
      CHECK_ULP_CLOSE(row[4], cdf(complement(d, 0.25)), 8);
      CHECK_ULP_CLOSE(row[5], mean(d), 8);
      CHECK_ULP_CLOSE(row[6], variance(d), 8);
      CHECK_ULP_CLOSE(row[7], skewness(d), 16);
      CHECK_ULP_CLOSE(row[8], kurtosis(d), 16);
      CHECK_ULP_CLOSE(row[8] - 3, kurtosis_excess(d), 64);
      CHECK_ULP_CLOSE(row[9], entropy(d), 16);
      CHECK_ULP_CLOSE(row[10], quantile(d, 0.125), 8);
      // Ill-conditioned where the probability is close to one:
      CHECK_ABSOLUTE_ERROR(0.25, quantile(d, row[3]), 1e-12);
      CHECK_ABSOLUTE_ERROR(0.25, quantile(complement(d, row[4])), 1e-12);
   }
}

template <class Real>
static void test_properties()
{
   const continuous_bernoulli_distribution<Real> flat, d(Real(0.875));
   CHECK_EQUAL(Real(0.5), flat.lambda());
   CHECK_EQUAL(Real(0), flat.logit());
   CHECK_EQUAL(Real(1), pdf(flat, Real(0.375)));
   CHECK_EQUAL(Real(0.375), cdf(flat, Real(0.375)));
   CHECK_EQUAL(Real(0.375), quantile(flat, Real(0.375)));
   CHECK_EQUAL(Real(0.5), mean(flat));
   CHECK_EQUAL(Real(0.5), mode(flat));
   CHECK_EQUAL(Real(0), entropy(flat));
   CHECK_ULP_CLOSE(Real(1) / 12, variance(flat), 1);

   CHECK_EQUAL(Real(1), mode(d));
   CHECK_EQUAL(Real(0), mode(continuous_bernoulli_distribution<Real>(Real(0.125))));
   CHECK_EQUAL(Real(0), cdf(d, Real(0)));
   CHECK_EQUAL(Real(1), cdf(d, Real(1)));
   CHECK_EQUAL(Real(0), quantile(d, Real(0)));
   CHECK_EQUAL(Real(1), quantile(d, Real(1)));
   CHECK_EQUAL(Real(0), support(d).first);
   CHECK_EQUAL(Real(1), range(d).second);
   CHECK_ULP_CLOSE(quantile(d, Real(0.5)), median(d), 1);
   // 1 - X has parameter 1 - lambda:
   const continuous_bernoulli_distribution<Real> mirror(Real(0.125));
   CHECK_ULP_CLOSE(1 - mean(d), mean(mirror), 2);
   CHECK_ULP_CLOSE(cdf(complement(d, Real(0.25))), cdf(mirror, Real(0.75)), 2);

   // The upper tail when exp(logit) is far below epsilon:
   const continuous_bernoulli_distribution<Real> tiny(std::numeric_limits<Real>::min());
   CHECK_EQUAL(Real(1), quantile(tiny, Real(1)));
   CHECK_EQUAL(Real(0), quantile(complement(tiny, Real(1))));

   // Under a policy that does not throw, every property of an invalid distribution is NaN:
   using quiet = policies::policy<policies::domain_error<policies::ignore_error> >;
   const continuous_bernoulli_distribution<Real, quiet> invalid(Real(2));
   CHECK_NAN(mean(invalid));
   CHECK_NAN(variance(invalid));
   CHECK_NAN(mode(invalid));
   CHECK_NAN(entropy(invalid));
   CHECK_NAN(pdf(invalid, Real(0.5)));
   CHECK_NAN(quantile(invalid, Real(0.5)));

   CHECK_THROW(continuous_bernoulli_distribution<Real>(Real(0)), std::domain_error);
   CHECK_THROW(continuous_bernoulli_distribution<Real>(Real(1)), std::domain_error);
   CHECK_THROW(pdf(d, Real(-0.5)), std::domain_error);
   CHECK_THROW(cdf(d, Real(1.5)), std::domain_error);
   CHECK_THROW(quantile(d, Real(1.5)), std::domain_error);
}

// Across the switch from series to closed forms the moments of float must agree with those of double.
static void test_float_against_double()
{
   std::mt19937_64 gen(7);
   std::uniform_real_distribution<float> dis(0.0005f, 0.9995f);
   for (int i = 0; i < 2000; ++i)
   {
      const float lambda = dis(gen);
      const continuous_bernoulli_distribution<float> f(lambda);
      const continuous_bernoulli_distribution<double> d(lambda);
      CHECK_ULP_CLOSE(static_cast<float>(mean(d)), mean(f), 4);
      CHECK_ULP_CLOSE(static_cast<float>(variance(d)), variance(f), 8);
      CHECK_ULP_CLOSE(static_cast<float>(kurtosis(d)), kurtosis(f), 64);
      CHECK_ULP_CLOSE(static_cast<float>(cdf(d, 0.625)), cdf(f, 0.625f), 8);
   }
}

int main()
{
   test_spot_values();
   test_properties<float>();
   test_properties<double>();
   test_float_against_double();
   return boost::math::test::report_errors();
}
