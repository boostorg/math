//  (C) Copyright Jeremy W. Murphy 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// binomial_coefficient lost up to about a thousand ulps for n > max_factorial and large k, through beta(k, n - k + 1).
// Compare whole rows of Pascal's triangle with exact rows from Pascal's rule in cpp_int.

#include <boost/math/special_functions/binomial.hpp>
#include <boost/math/special_functions/next.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <vector>

#include "math_unit_test.hpp"

namespace {

using boost::multiprecision::cpp_int;

// Each of the rows n (ascending) within ulps of the exact C(n, k), where that is finite in T.
template <class T, class Policy>
void test_rows(std::vector<unsigned> const& ns, double ulps, const Policy& pol)
{
   const cpp_int largest{(std::numeric_limits<T>::max)()};
   std::vector<cpp_int> row{1};
   unsigned n = 0;
   for (unsigned target : ns)
   {
      while (n < target)
      {
         ++n;
         std::vector<cpp_int> next(n + 1, 1);
         std::transform(row.cbegin(), std::prev(row.cend()), std::next(row.cbegin()), std::next(next.begin()),
                        std::plus<cpp_int>{});
         row.swap(next);
      }
      for (unsigned k = 0; k <= n; ++k)
      {
         if (row[k] > largest)
            continue;
         const auto expected = static_cast<T>(row[k]);
         const auto computed = boost::math::binomial_coefficient<T>(n, k, pol);
         CHECK_LE(std::fabs(static_cast<double>(boost::math::float_distance(expected, computed))), ulps);
      }
   }
}

} // namespace

int main()
{
   namespace policies = boost::math::policies;
   // The largest errors measured on these rows were 16 ulps in double, 37 in long double and 5 in float, against
   // up to 1486, 2442 and 119 before.
   test_rows<double>({200, 500, 1000, 1029, 1300}, 32, policies::policy<>());
   test_rows<long double>({200, 500, 1000, 1300, 2000, 5000}, 64, policies::policy<>());
   test_rows<float>({50, 100, 130, 200}, 10, policies::policy<policies::promote_float<false>>());
   return boost::math::test::report_errors();
}
