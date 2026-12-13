//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/policies/policy.hpp>

#include "hurwitz_zeta_data.ipp"

using boost::math::hurwitz_zeta;
using boost::math::hurwitz_zeta_near_one;

using ignore_all = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::pole_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::evaluation_error<boost::math::policies::ignore_error>>;

// zeta(s, a) of arb at 800 bits rounded to double, 220 points: complex s and a, real a, large a, large s, small a.
void test_table()
{
   const double eps = std::numeric_limits<double>::epsilon();
   double worst = 0;
   for (const auto& row : hurwitz_zeta_data)
   {
      const std::complex<double> s(row[0], row[1]), a(row[2], row[3]), ref(row[4], row[5]);
      const std::complex<double> v = hurwitz_zeta(s, a);
      const double rel = std::abs(v - ref) / std::abs(ref);
      worst = (std::max)(worst, rel);
      CHECK_LE(rel, 4 * eps);
   }
   CHECK_LE(worst, 4 * eps);
}

// zeta(1 + eps, a) for abs(eps) from 1e-30 to 1e-2, where 1 + eps is not representable for the smallest eps.
void test_near_one()
{
   const double eps = std::numeric_limits<double>::epsilon();
   for (const auto& row : hurwitz_zeta_near_one_data)
   {
      const std::complex<double> e(row[0], row[1]), a(row[2], row[3]), ref(row[4], row[5]);
      const std::complex<double> v = hurwitz_zeta_near_one(e, a);
      CHECK_LE(std::abs(v - ref) / std::abs(ref), 4 * eps);
   }
   // zeta(1 + e, a) - 1/e tends to -psi(a)
   for (double a : {0.3, 1.0, 2.5, 10.0})
   {
      const double e = 1e-8;
      const std::complex<double> v = hurwitz_zeta_near_one(std::complex<double>(e, 0), std::complex<double>(a, 0));
      CHECK_LE(std::abs(v.real() - 1.0 / e + boost::math::digamma(a)), 1e-6);
   }
}

void test_known_values()
{
   const double eps = std::numeric_limits<double>::epsilon();
   const double pi = boost::math::constants::pi<double>();
   CHECK_LE(std::abs(hurwitz_zeta(2.0, 1.0) / (pi * pi / 6) - 1), 4 * eps);
   for (double s : {0.5, 2.0, 3.0, 5.5, -1.5, 10.0})
   {
      CHECK_LE(std::abs(hurwitz_zeta(s, 1.0) / boost::math::zeta(s) - 1), 8 * eps);
      // zeta(s, 1/2) = (2^s - 1) zeta(s)
      CHECK_LE(std::abs(hurwitz_zeta(s, 0.5) / ((std::pow(2.0, s) - 1) * boost::math::zeta(s)) - 1), 8 * eps);
   }
   for (double a : {0.25, 1.5, 7.0})
   {
      CHECK_LE(std::abs(hurwitz_zeta(0.0, a) / (0.5 - a) - 1), 8 * eps);
      CHECK_LE(std::abs(hurwitz_zeta(-1.0, a) / (-(a * a - a + 1.0 / 6) / 2) - 1), 8 * eps);
      CHECK_LE(std::abs(hurwitz_zeta(2.0, a) - hurwitz_zeta(2.0, a + 1) - 1 / (a * a)), 8 * eps / (a * a));
   }
}

void test_float()
{
   const float eps = std::numeric_limits<float>::epsilon();
   const float v = hurwitz_zeta(2.0f, 1.0f);
   CHECK_LE(std::abs(v / 1.6449340668482264f - 1), 2 * eps);
   const std::complex<float> w = hurwitz_zeta(std::complex<float>(0.5f, 14.0f), std::complex<float>(1.0f, 0.0f));
   const std::complex<double> wd = hurwitz_zeta(std::complex<double>(0.5, 14.0), std::complex<double>(1.0, 0.0));
   CHECK_LE(std::abs(std::complex<double>(w.real(), w.imag()) - wd) / std::abs(wd), static_cast<double>(2 * eps));
}

void test_errors()
{
   CHECK_THROW(hurwitz_zeta(2.0, -1.0), std::domain_error);
   CHECK_THROW(hurwitz_zeta(2.0, 0.0), std::domain_error);
   CHECK_THROW(hurwitz_zeta(1.0, 2.0), std::domain_error);
   CHECK_THROW(hurwitz_zeta(std::complex<double>(500.0, 0.0), std::complex<double>(1.0, 0.0)), std::domain_error);
   CHECK_NAN(hurwitz_zeta(2.0, -1.0, ignore_all()));
   CHECK_NAN(hurwitz_zeta(1.0, 2.0, ignore_all()));
   CHECK_NAN(hurwitz_zeta(std::complex<double>(500.0, 0.0), std::complex<double>(1.0, 0.0), ignore_all()).real());
   // a value of 1e130 with a cancellation that the double-double cannot absorb, or beyond the range of double
   CHECK_NAN(hurwitz_zeta(std::complex<double>(-95.0, 90.0), std::complex<double>(30.0, 3.0), ignore_all()).real());
   CHECK_NAN(hurwitz_zeta_near_one(std::complex<double>(0.0, 0.0), std::complex<double>(1.0, 0.0), ignore_all()).real());
}

int main()
{
   test_table();
   test_near_one();
   test_known_values();
   test_float();
   test_errors();
   return boost::math::test::report_errors();
}
