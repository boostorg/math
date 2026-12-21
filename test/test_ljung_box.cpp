/*
 * Copyright Nick Thompson, 2019
 * Use, modification and distribution are subject to the
 * Boost Software License, Version 1.0. (See accompanying file
 * LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/statistics/ljung_box.hpp>
#else
import boost.math;
#endif

#include "math_unit_test.hpp"
#ifndef BOOST_MATH_BUILD_MODULE
#include <numeric>
#include <utility>
#include <random>
#endif

using boost::math::statistics::ljung_box;

template<class Real>
void test_trivial()
{

  // Validate in R:
  // > v <- c(1,2)
  // > Box.test(v, lag=1, "Ljung")
  // Box-Ljung test
  // data:  v
  // X-squared = 2, df = 1, p-value = 0.1573

  std::vector<Real> v{1,2};

  double expected_statistic = 2;
  double expected_pvalue = 0.15729920705028455;

  auto [computed_statistic, computed_pvalue] = ljung_box(v, 1);
  CHECK_ULP_CLOSE(expected_statistic, computed_statistic, 10);
  CHECK_ULP_CLOSE(expected_pvalue, computed_pvalue, 30);
}


void test_agreement_with_mathematica()
{
  std::vector<double> v{0.7739928761039216,-0.4468259278452086,0.98287381303903,-0.3943029116201079,0.6569015496559457};
  double expected_statistic = 10.2076093223439;
  double expected_pvalue = 0.0060735945812383552681;

  auto [computed_statistic, computed_pvalue] = ljung_box(v);
  CHECK_ULP_CLOSE(expected_statistic, computed_statistic, 3);
  // The relative error of the p-value is about Q/2 times the one of the statistic Q:
  CHECK_ULP_CLOSE(expected_pvalue, computed_pvalue, 20);
}

template<class Real>
void test_small_pvalue()
{
  // The exact values, from the regularized incomplete gamma function Q(lags/2, statistic/2):
  std::vector<Real> v(64);
  std::iota(v.begin(), v.end(), Real(0));

  auto [statistic1, pvalue1] = ljung_box(v, 1);
  CHECK_ULP_CLOSE(Real(60.909226190476190476L), statistic1, 10);
  CHECK_ULP_CLOSE(Real(5.9768078217987891697e-15L), pvalue1, 200);

  auto [statistic2, pvalue2] = ljung_box(v, 2);
  CHECK_ULP_CLOSE(Real(116.86850938896268567L), statistic2, 10);
  CHECK_ULP_CLOSE(Real(4.1910769240839822329e-26L), pvalue2, 200);
}

int main()
{
    test_trivial<double>();
    test_agreement_with_mathematica();
    test_small_pvalue<float>();
    test_small_pvalue<double>();
    return boost::math::test::report_errors();
}
