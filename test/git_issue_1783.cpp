//  (C) Copyright Jeremy W. Murphy 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// binomial_coefficient was one too low for odd results in [2^(digits-1), 2^digits), and often wrong near there. Every
// C(n, k) below 2^64 should be the exact integer, rounded once: compare with Pascal's triangle in 64-bit integers.

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/special_functions/binomial.hpp>
#include <algorithm>
#include <cstdint>
#include <iterator>
#include <limits>
#include <vector>
#else
import boost.math;
#endif

#include "math_unit_test.hpp"

namespace {

constexpr std::uint64_t saturated = (std::numeric_limits<std::uint64_t>::max)();

template <class T, class Policy>
void test_pascal(unsigned last, const Policy& pol)
{
   // Row n of Pascal's triangle, with saturated for entries of 2^64 - 1 or more (entries are at least 1):
   const auto add = [](std::uint64_t a, std::uint64_t b) { return a > saturated - b ? saturated : a + b; };
   std::vector<std::uint64_t> row{1};
   for (unsigned n = 1; n <= last; ++n)
   {
      std::vector<std::uint64_t> next(n + 1, 1);
      std::transform(row.cbegin(), std::prev(row.cend()), std::next(row.cbegin()), std::next(next.begin()), add);
      row.swap(next);
      for (unsigned k = 0; k <= n; ++k)
      {
         if (row[k] != saturated)
         {
            CHECK_EQUAL(static_cast<T>(row[k]), boost::math::binomial_coefficient<T>(n, k, pol));
         }
      }
   }
}

template <class T, class Policy>
void test_type(const Policy& pol)
{
   test_pascal<T>(1100, pol);
   // The case in the issue, exact in double (Python's math.comb(57, 24)):
   CHECK_EQUAL(static_cast<T>(7522327487513475ull), boost::math::binomial_coefficient<T>(57, 24, pol));
   // Large n, from n (n - 1) / 2 and n (n - 1) (n - 2) / 6 in 64-bit integers:
   for (unsigned n : {4294967295u, 3037000500u, 100000u, 2642245u})
   {
      CHECK_EQUAL(static_cast<T>(std::uint64_t{n} * (n - 1) / 2), boost::math::binomial_coefficient<T>(n, 2, pol));
   }
   CHECK_EQUAL(static_cast<T>(2642245ull * 2642244ull / 6 * 2642243ull),
               boost::math::binomial_coefficient<T>(2642245, 3, pol));
}

} // namespace

int main()
{
   namespace policies = boost::math::policies;
   test_type<float>(policies::policy<>());
   test_type<float>(policies::policy<policies::promote_float<false>>());
   test_type<double>(policies::policy<>());
   test_type<long double>(policies::policy<>());
   return boost::math::test::report_errors();
}
