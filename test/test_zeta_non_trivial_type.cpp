//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// zeta at odd integers caches its values per thread for types beyond 113 bits. Where thread_local
// does not work for types with destructors (some mingw builds) it must still compile and give the
// same values: see issue 1671. Defined here so that every platform takes that path:
#define BOOST_MATH_NO_THREAD_LOCAL_WITH_NON_TRIVIAL_TYPES
#include "math_unit_test.hpp"
#include <boost/math/special_functions/zeta.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/debug_adaptor.hpp>
#include <limits>
#include <type_traits>

int main()
{
   using boost::multiprecision::cpp_bin_float_50;
   // The same number with a std::string beside it, so it has a destructor:
   using Real = boost::multiprecision::number<boost::multiprecision::debug_adaptor<cpp_bin_float_50::backend_type>, boost::multiprecision::et_off>;
   static_assert(!std::is_trivially_destructible<Real>::value, "the test needs a type with a destructor");

   // Beyond 113 bits, or zeta takes its values from a table:
   static_assert(std::numeric_limits<Real>::digits > 113, "the test needs a type of more than 113 bits");

   // The conversion from a string is itself only good to a few ulps:
   CHECK_ULP_CLOSE(cpp_bin_float_50(boost::math::zeta(Real(3))), cpp_bin_float_50("1.2020569031595942853997381615114499907649862923404988817922715553"), 10);
   CHECK_ULP_CLOSE(cpp_bin_float_50(boost::math::zeta(Real(5))), cpp_bin_float_50("1.0369277551433699263313654864570341680570809195019128119741926779"), 10);
   for (int s : {51, 101, 103, 151})
   {
      cpp_bin_float_50 sum = 0;
      for (int n = 12; n > 0; --n)
      {
         sum += pow(cpp_bin_float_50(n), -s);
      }
      CHECK_ULP_CLOSE(cpp_bin_float_50(boost::math::zeta(Real(s))), sum, 2);
   }
   return boost::math::test::report_errors();
}
