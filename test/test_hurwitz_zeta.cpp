//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The type-agnostic Hurwitz zeta function: the double-word path (double), the native double path (float), long double, and two
// multiprecision types, against tables of arb at 800 bits. Besides the checks, the test prints for every type the largest ratio of
// the error to (eps kappa) over the answered points, which is what the coefficient c_W of the estimate has to cover.

#include "math_unit_test.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <type_traits>
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

#include "hurwitz_zeta_data.ipp"
#include "hurwitz_zeta_mp_data.ipp"
#include "hurwitz_zeta_mp_data2.ipp"

using boost::math::hurwitz_zeta;
using boost::math::hurwitz_zeta_near_one;

using ignore_all = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::pole_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::evaluation_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::overflow_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::underflow_error<boost::math::policies::ignore_error>>;

namespace {

template <class T>
T parse(const char* str)
{
   if constexpr (std::is_floating_point<T>::value)
   {
      return static_cast<T>(std::strtold(str, nullptr));
   }
   else
   {
      return T(str);
   }
}

// the table of the double test, 220 points of arb rounded to double
void test_double_table()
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
   for (const auto& row : hurwitz_zeta_near_one_data)
   {
      const std::complex<double> e(row[0], row[1]), a(row[2], row[3]), ref(row[4], row[5]);
      CHECK_LE(std::abs(hurwitz_zeta_near_one(e, a) - ref) / std::abs(ref), 4 * eps);
   }
}

// float: the answered points of the same table are within a few eps of the float rounding of the reference
void test_float_table()
{
   const float eps = std::numeric_limits<float>::epsilon();
   int answered = 0, out_of_range = 0, underflow = 0;
   double worst = 0;
   for (const auto& row : hurwitz_zeta_data)
   {
      const std::complex<float> s(static_cast<float>(row[0]), static_cast<float>(row[1])), a(static_cast<float>(row[2]), static_cast<float>(row[3]));
      const std::complex<double> sd(s.real(), s.imag()), ad(a.real(), a.imag());
      const std::complex<double> ref = hurwitz_zeta(sd, ad);
      if (std::isnan(ref.real()))
      {
         continue;
      }
      const std::complex<float> v = hurwitz_zeta(s, a, ignore_all());
      if (!std::isfinite(v.real()) || !std::isfinite(v.imag()))
      {
         ++out_of_range;
         continue;
      }
      if (v.real() == 0.0 && v.imag() == 0.0)
      {
         // the modulus is below the smallest normal float: the underflow error, which a policy that ignores it answers with 0
         ++underflow;
         continue;
      }
      ++answered;
      const double rel = std::abs(std::complex<double>(v.real(), v.imag()) - ref) / std::abs(ref);
      worst = (std::max)(worst, rel);
      CHECK_LE(rel, 2.0 * eps);
   }
   CHECK_GE(answered, 100);
   std::cout << "FLOAT overflow error " << out_of_range << ", underflow error (0) " << underflow << ", answered " << answered << " of " << sizeof(hurwitz_zeta_data) / sizeof(hurwitz_zeta_data[0]) << ", largest relative error over eps " << worst / eps << "\n";
}

// the modulus in the type T: std::abs of a complex number needs std::hypot(T, T), which a multiprecision type does not have in libc++
template <class T>
T cabs_t(const std::complex<T>& z)
{
   using std::sqrt;
   return sqrt(z.real() * z.real() + z.imag() * z.imag());
}

template <class T, std::size_t N>
void test_mp_table(const char* name, const hz_mp_row (&data)[N])
{
   using boost::math::detail::hzg_zeta;
   const T eps = std::numeric_limits<T>::epsilon();
   int answered = 0, refused = 0;
   double worst_ratio = 0;
   double worst_over_est = 0;
   double worst_model = 0;
   for (const auto& row : data)
   {
      const std::complex<T> a(T(row.a_re), T(row.a_im));
      const T zr = parse<T>(row.z_re), zi = parse<T>(row.z_im);
      const std::complex<T> ref(zr, zi);
      std::complex<T> s(T(row.s_re), T(row.s_im));
      std::complex<T> e(T(row.eps_re), T(row.eps_im));
      if (row.near_pole)
      {
         s = std::complex<T>(T(1), T(0)) + e;
      }
      const auto r = hzg_zeta<T>(s, a, row.near_pole ? &e : nullptr, boost::math::detail::hzg_default_tolerance<T>());
      if (r.status != 0)
      {
         ++refused;
         continue;
      }
      ++answered;
      const double rel = static_cast<double>(cabs_t(r.value - ref) / cabs_t(ref));
      // the reference of 70 digits is only as exact as the type allows to compare: the error is measured in the type
      const double ratio = rel / (static_cast<double>(eps) * r.kappa);
      worst_ratio = (std::max)(worst_ratio, ratio);
      worst_over_est = (std::max)(worst_over_est, rel / r.error);
      worst_model = (std::max)(worst_model, ratio / (1.0 + static_cast<double>(cabs_t(s)) * std::log(static_cast<double>(cabs_t(a)) + r.terms + 1.0)));
      if (false) std::cout << "DATA " << name << " " << rel / static_cast<double>(eps) << " " << r.kappa << " " << r.terms << " " << static_cast<double>(cabs_t(s)) << " " << static_cast<double>(cabs_t(a)) << "\n";
      CHECK_LE(rel, r.error);
   }
   CHECK_GE(answered, 40);
   std::cout << name << " answered " << answered << ", refused " << refused << ", largest error over (eps kappa) " << worst_ratio << ", largest error over its estimate " << worst_over_est << ", largest error over eps kappa (1 + abs(s) ln(abs(a) + terms + 1)) " << worst_model << "\n";
}

void test_errors()
{
   CHECK_NAN(hurwitz_zeta(2.0, -1.0, ignore_all()));
   CHECK_NAN(hurwitz_zeta(1.0, 2.0, ignore_all()));
   CHECK_NAN(hurwitz_zeta(2.0L, -1.0L, ignore_all()));
   CHECK_NAN(hurwitz_zeta(1.0L, 2.0L, ignore_all()));
   CHECK_NAN(hurwitz_zeta(std::complex<double>(-95.0, 90.0), std::complex<double>(30.0, 3.0), ignore_all()).real());
   CHECK_NAN(hurwitz_zeta(std::complex<float>(-95.0f, 90.0f), std::complex<float>(30.0f, 3.0f), ignore_all()).real());
   using R = boost::multiprecision::cpp_bin_float_50;
   CHECK_TRUE((boost::math::isnan)(hurwitz_zeta(R(2), R(-1), ignore_all())));
   CHECK_TRUE((boost::math::isnan)(hurwitz_zeta(std::complex<R>(R(-300), R(300)), std::complex<R>(R(1), R(0)), ignore_all()).real()));
   CHECK_THROW(hurwitz_zeta(2.0L, -1.0L), std::domain_error);
}

void test_known_values()
{
   const long double pi = 3.14159265358979323846264338327950288L;
   const long double z2 = hurwitz_zeta(2.0L, 1.0L);
   CHECK_LE(std::fabs(z2 / (pi * pi / 6) - 1), 1e-17L);
   using R = boost::multiprecision::cpp_bin_float_50;
   const R pi50 = boost::math::constants::pi<R>();
   const R z50 = hurwitz_zeta(R(2), R(1));
   CHECK_LE(static_cast<double>(abs(z50 / (pi50 * pi50 / 6) - 1)), 1e-45);
   // zeta(0, a) = 1/2 - a and the recurrence in a, at 50 digits
   for (double a : {0.25, 1.5, 7.0})
   {
      const R v = hurwitz_zeta(R(0), R(a));
      CHECK_LE(static_cast<double>(abs(v - (R(1) / 2 - R(a)))), 1e-44 * (std::max)(1.0, a));
      const R lhs = hurwitz_zeta(R(2), R(a)) - hurwitz_zeta(R(2), R(a) + 1);
      CHECK_LE(static_cast<double>(abs(lhs - 1 / (R(a) * R(a))) * R(a) * R(a)), 1e-44);
   }
}

} // namespace

int main()
{
   test_double_table();
   test_float_table();
   test_errors();
   test_known_values();
   test_mp_table<long double>("LONG DOUBLE calibration", hz_mp_data);
   test_mp_table<long double>("LONG DOUBLE validation", hz_mp_data2);
   test_mp_table<boost::multiprecision::cpp_bin_float_50>("CPP_BIN_FLOAT_50 calibration", hz_mp_data);
   test_mp_table<boost::multiprecision::cpp_bin_float_50>("CPP_BIN_FLOAT_50 validation", hz_mp_data2);
   test_mp_table<boost::multiprecision::cpp_bin_float_100>("CPP_BIN_FLOAT_100 calibration", hz_mp_data);
   test_mp_table<boost::multiprecision::cpp_bin_float_100>("CPP_BIN_FLOAT_100 validation", hz_mp_data2);
   return boost::math::test::report_errors();
}
