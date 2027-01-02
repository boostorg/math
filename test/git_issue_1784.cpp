//  (C) Copyright Jeremy W. Murphy 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// binomial_coefficient returned inf without an overflow error when 1 / C(n, k) was subnormal. Which C(n, k) overflow
// comes from Python's math.comb, compared with the largest finite value of each type.

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/special_functions/binomial.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <cerrno>
#include <limits>
#include <stdexcept>
#else
import boost.math;
#include <errno.h>
#endif

#include "math_unit_test.hpp"

namespace {

namespace policies = boost::math::policies;

template <class T, class... Policies>
void test_overflow(unsigned n, unsigned k)
{
   using throwing = policies::policy<Policies..., policies::overflow_error<policies::throw_on_error>>;
   using setting_errno = policies::policy<Policies..., policies::overflow_error<policies::errno_on_error>>;
   CHECK_THROW(boost::math::binomial_coefficient<T>(n, k, throwing()), std::overflow_error);
   errno = 0;
   const auto value = boost::math::binomial_coefficient<T>(n, k, setting_errno());
   CHECK_EQUAL(ERANGE, errno);
   CHECK_TRUE(value > (std::numeric_limits<T>::max)());
}

template <class T, class... Policies>
void test_finite(unsigned n, unsigned k)
{
   using throwing = policies::policy<Policies..., policies::overflow_error<policies::throw_on_error>>;
   T value{};
   CHECK_NO_THROW(value = boost::math::binomial_coefficient<T>(n, k, throwing()));
   CHECK_TRUE((boost::math::isfinite)(value));
}

} // namespace

int main()
{
   // C(1029, 514) = 1.43e308 is the largest central one that double holds, and C(1030, 515) = 2.86e308 is too large.
   // 1 / C(1030, 515) is subnormal, which hid the overflow; 1 / C(1100, 550) underflows to zero.
   test_finite<double>(1029, 514);
   test_overflow<double>(1030, 515);
   test_overflow<double>(1072, 536);
   test_overflow<double>(1100, 550);
   // C(2^32 - 1, 36) = 1.6e305, and C(2^32 - 1, 37) = 1.9e313:
   test_finite<double>(4294967295u, 36);
   test_overflow<double>(4294967295u, 37);
   // float without promotion: C(130, 65) = 9.5e37 and C(132, 66) = 3.8e38, above FLT_MAX = 3.4e38:
   test_finite<float, policies::promote_float<false>>(130, 65);
   test_overflow<float, policies::promote_float<false>>(132, 66);
   test_overflow<float>(132, 66);
   // The x87 and IEEE quadruple long double: C(16390, 8195) = 4.7e4931, C(16392, 8196) = 1.9e4932 > 1.19e4932.
   if (std::numeric_limits<long double>::max_exponent == 16384)
   {
      test_finite<long double>(16390, 8195);
      test_overflow<long double>(16392, 8196);
   }
   return boost::math::test::report_errors();
}
