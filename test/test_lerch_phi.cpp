//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Lerch transcendent and the polylogarithm for float, double and long double: a table of arb, identities and the errors of the policy.

#include "math_unit_test.hpp"
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/lerch_phi.hpp>

#include "lerch_phi_data.ipp"

using boost::math::lerch_phi;
using boost::math::lerch_polylog;

using ignore_all = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::evaluation_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::overflow_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::underflow_error<boost::math::policies::ignore_error>>;

// The relative tolerance of the function for T: float is evaluated in double and rounded
template <class T>
double tolerance()
{
   return 1.01 * static_cast<double>(boost::math::detail::lerch_default_tol<T>());
}

template <>
double tolerance<float>()
{
   return 2 * static_cast<double>(std::numeric_limits<float>::epsilon());
}

// every value that is returned is within the tolerance
template <class T>
void test_table(const char* name, int min_answered)
{
   int answered = 0;
   double worst = 0;
   for (const auto& row : lerch_data)
   {
      const std::complex<T> z(row.z_re, row.z_im), s(row.s_re, row.s_im);
      const std::complex<T> ref(static_cast<T>(std::strtold(row.v_re, nullptr)), static_cast<T>(std::strtold(row.v_im, nullptr)));
      const std::complex<T> v = lerch_phi(z, s, static_cast<T>(row.a), ignore_all());
      if (std::isnan(v.real()))
      {
         continue;
      }
      ++answered;
      const double err = static_cast<double>(std::abs(v - ref) / std::abs(ref));
      worst = (std::max)(worst, err);
      CHECK_LE(err, tolerance<T>());
   }
   CHECK_GE(answered, min_answered);
   std::cout << name << ": answered " << answered << " of " << sizeof(lerch_data) / sizeof(lerch_data[0]) << ", worst " << worst << "\n";
}

template <class T>
void test_identities()
{
   using C = std::complex<T>;
   const double tol = 4 * tolerance<T>();
   const auto check = [&](const C& value, const C& expected) { CHECK_LE(static_cast<double>(std::abs(value - expected) / std::abs(expected)), tol); };
   // Phi(z, s, a) = a^(-s) + z Phi(z, s, a + 1)
   for (const C& z : {C(T(0.5), T(0.25)), C(T(-0.75), T(0.5)), C(T(0.875), T(0.125))})
   {
      const C s(T(1.5), T(-2));
      const T a = T(1.25);
      check(lerch_phi(z, s, a), std::exp(-s * std::log(C(a))) + z * lerch_phi(z, s, a + T(1)));
   }
   // Li_1(z) = -log(1 - z), Li_0(z) = z / (1 - z), Li_2(-1) = -pi^2 / 12
   for (const C& z : {C(T(0.5), T(0)), C(T(-0.5), T(0.75)), C(T(0.25), T(-0.5))})
   {
      check(lerch_polylog(C(T(1), T(0)), z), -std::log(T(1) - z));
      check(lerch_polylog(C(T(0), T(0)), z), z / (T(1) - z));
   }
   const T pi = boost::math::constants::pi<T>();
   check(lerch_polylog(C(T(2), T(0)), C(T(-1), T(0))), C(-pi * pi / 12, T(0)));
}

template <class T>
void test_errors()
{
   using C = std::complex<T>;
   const C s(T(2), T(0)), z(T(0.5), T(0.5));
   CHECK_THROW(lerch_phi(C(T(2), T(0)), s, T(1)), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, T(0)), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, T(-1.5)), std::domain_error);
   CHECK_THROW(lerch_phi(C(std::numeric_limits<T>::infinity(), T(0)), s, T(1)), std::domain_error);
   CHECK_THROW(lerch_polylog(s, C(T(1), T(0))), std::domain_error);
   CHECK_NAN(lerch_phi(z, s, T(-1), ignore_all()).real());
}

int main()
{
   test_table<float>("float", 105);
   test_table<double>("double", 105);
   test_identities<float>();
   test_identities<double>();
   test_errors<float>();
   test_errors<double>();
#if LDBL_MANT_DIG <= 64
   test_table<long double>("long double", 105);
   test_identities<long double>();
   test_errors<long double>();
#endif
   return boost::math::test::report_errors();
}
