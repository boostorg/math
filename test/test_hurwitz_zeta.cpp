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
#include <boost/math/policies/error_handling.hpp>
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
   int answered = 0, out_of_range = 0, underflow = 0, evaluation = 0;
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
      // the policy that ignores the errors returns what the error raises: an infinity for the overflow error, 0 for the underflow error
      // (the modulus is below the smallest normal float), a NaN for the evaluation error
      if (std::isnan(v.real()) || std::isnan(v.imag()))
      {
         ++evaluation;
         continue;
      }
      if (std::isinf(v.real()) || std::isinf(v.imag()))
      {
         ++out_of_range;
         continue;
      }
      if (v.real() == 0.0 && v.imag() == 0.0)
      {
         ++underflow;
         continue;
      }
      ++answered;
      const double rel = std::abs(std::complex<double>(v.real(), v.imag()) - ref) / std::abs(ref);
      worst = (std::max)(worst, rel);
      CHECK_LE(rel, 2.0 * eps);
   }
   // 9 points beyond the range of a float, 26 below it, and 3 that the estimate refuses (the values are in the range of a float, 6e-35, 4e9 and 5e31, and the
   // estimates, 5e-2, 19 and 2e-4, are above the tolerance 7e-5): an earlier version returned an infinity for these three, with a NaN estimate that passed the tolerance
   CHECK_EQUAL(out_of_range, 9);
   CHECK_EQUAL(underflow, 26);
   CHECK_EQUAL(evaluation, 3);
   CHECK_GE(answered, 182);
   std::cout << "FLOAT overflow error " << out_of_range << ", underflow error (0) " << underflow << ", evaluation error " << evaluation << ", answered " << answered << " of " << sizeof(hurwitz_zeta_data) / sizeof(hurwitz_zeta_data[0]) << ", largest relative error over eps " << worst / eps << "\n";
}

// the modulus in the type T: std::abs of a complex number needs std::hypot(T, T), which a multiprecision type does not have in libc++
template <class T>
T cabs_t(const std::complex<T>& z)
{
   using std::sqrt;
   return sqrt(z.real() * z.real() + z.imag() * z.imag());
}

template <class T, std::size_t N>
void test_mp_table(const char* name, const hz_mp_row (&data)[N], int min_answered)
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
   CHECK_GE(answered, min_answered);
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

// the errors of the policies, one by one: a point that is refused must raise the error of its class
void test_error_classes()
{
   using boost::math::policies::policy;
   using boost::math::policies::underflow_error;
   using boost::math::policies::throw_on_error;
   // the overflow error: (1e-5)^(-30) = 1e150 is beyond the range of a float
   CHECK_THROW(hurwitz_zeta(30.0f, 1e-5f), std::overflow_error);
   CHECK_TRUE(std::isinf(hurwitz_zeta(30.0f, 1e-5f, ignore_all())));
   // the underflow error: 1e5^(-30) = 1e-150 is below the smallest normal float; the default policy ignores it and returns 0
   CHECK_EQUAL(hurwitz_zeta(30.0f, 1e5f), 0.0f);
   CHECK_THROW(hurwitz_zeta(30.0f, 1e5f, policy<underflow_error<throw_on_error>>()), std::underflow_error);
   // the evaluation error: the cancellation is too large
   CHECK_THROW(hurwitz_zeta(std::complex<float>(-95.0f, 90.0f), std::complex<float>(30.0f, 3.0f)), boost::math::evaluation_error);
   CHECK_THROW(hurwitz_zeta(std::complex<double>(-95.0, 90.0), std::complex<double>(30.0, 3.0)), boost::math::evaluation_error);
   // the pole and the domain
   CHECK_THROW(hurwitz_zeta(1.0, 2.0), std::domain_error);
   CHECK_THROW(hurwitz_zeta(2.0, -1.0), std::domain_error);
   CHECK_THROW(hurwitz_zeta(2.0, 0.0), std::domain_error);
}

// the intermediate underflow and overflow: values that the function used to return with an estimate of 1e-16 and an error of 1e-9 to 1e-2, or to refuse
void test_range_cases()
{
   const double eps = std::numeric_limits<double>::epsilon();
   const long double epsl = std::numeric_limits<long double>::epsilon();
   // near the pole, with an offset whose square is below the smallest normal number: zeta(1 + e, 1) = 1/e + 0.5772..., and the constant is below the rounding
   for (double e : {1e-100, 1e-150, 1e-155, 1e-158, 1e-160, 1e-161, 1e-162, 1e-200, 1e-300})
   {
      const std::complex<double> v = hurwitz_zeta_near_one(std::complex<double>(e, 0.0), std::complex<double>(1.0, 0.0), ignore_all());
      CHECK_LE(std::fabs(v.real() * e - 1), 4 * eps);
      CHECK_EQUAL(v.imag(), 0.0);
   }
   // large a, where w^(-s) is subnormal and w^(1 - s) is not: zeta(3, a) = 1/(2 a^2) (1 + 1/a) + O(a^(-4))
   for (double a : {1e50, 1e100, 1e105, 1e106, 1e107, 1e108, 1e120, 1e150})
   {
      const double v = hurwitz_zeta(3.0, a, ignore_all());
      const long double A = a;
      const double expected = static_cast<double>(0.5L / (A * A) * (1 + 1 / A));
      CHECK_LE(std::fabs(v / expected - 1), 4 * eps);
   }
   // long double with a below the range of a double: zeta(2, a) = 1/a^2 + zeta(2, 1 + a), the second term is below the rounding
   // 10^e built at run time: a constant such as 1e-400L is truncated to zero where long double is a double, and the compiler warns
   for (int e : {-100, -200, -300, -400, -1000})
   {
      const long double a = std::pow(10.0L, static_cast<long double>(e));
      const long double expected = 1 / (a * a);
      if (a * a == 0 || !std::isfinite(expected))
      {
         continue; // the type is a double: the value is not representable
      }
      const long double v = hurwitz_zeta(2.0L, a, ignore_all());
      const auto r = boost::math::detail::hzg_zeta<long double>(std::complex<long double>(2.0L, 0.0L), std::complex<long double>(a, 0.0L), nullptr, boost::math::detail::hzg_default_tolerance<long double>());
      CHECK_EQUAL(r.status, 0);
      CHECK_TRUE(r.error == r.error); // the estimate is not a NaN (a comparison with a NaN is false, so that a NaN estimate passed the tolerance)
      CHECK_TRUE(r.kappa == r.kappa);
      // the error of exp(-s log a) is about abs(s log a) eps, which is 5e-16 for a = 1e-1000 with the 64 digits of the mantissa of an x87 long double,
      // and 2e-14 for a = 1e-300 where long double is a double (macOS on arm, MSVC): the estimate has to cover it, and it is about abs(s log a) eps
      const double rel = static_cast<double>(std::fabs(v / expected - 1));
      CHECK_LE(rel, r.error);
      CHECK_LE(rel, 16 * (1 + 2 * static_cast<double>(std::fabs(std::log(a)))) * static_cast<double>(epsl));
   }
}

// the values that are known exactly: zeta(0, a) = 1/2 - a and the trivial zeros zeta(-2k, 1) = zeta(-2k, 1/2) = 0
void test_exact_values()
{
   const double eps = std::numeric_limits<double>::epsilon();
   CHECK_EQUAL(hurwitz_zeta(0.0, 0.5), 0.0);
   CHECK_EQUAL(hurwitz_zeta(0.0, 0.25), 0.25);
   CHECK_EQUAL(hurwitz_zeta(0.0, 3.0), -2.5);
   CHECK_EQUAL(hurwitz_zeta(-2.0, 1.0), 0.0);
   CHECK_EQUAL(hurwitz_zeta(-4.0, 1.0), 0.0);
   CHECK_EQUAL(hurwitz_zeta(-10.0, 1.0), 0.0);
   CHECK_EQUAL(hurwitz_zeta(0.0f, 0.5f), 0.0f);
   CHECK_EQUAL(hurwitz_zeta(-2.0f, 1.0f), 0.0f);
   CHECK_EQUAL(hurwitz_zeta(0.0L, 0.5L), 0.0L);
   CHECK_EQUAL(hurwitz_zeta(-6.0L, 1.0L), 0.0L);
   using R = boost::multiprecision::cpp_bin_float_50;
   CHECK_TRUE(hurwitz_zeta(R(0), R(0.5)) == R(0));
   CHECK_TRUE(hurwitz_zeta(R(-2), R(1)) == R(0));
   const std::complex<double> z0 = hurwitz_zeta(std::complex<double>(0.0, 0.0), std::complex<double>(0.25, 1.5));
   CHECK_EQUAL(z0.real(), 0.25);
   CHECK_EQUAL(z0.imag(), -1.5);
   // zeta(-2k, a) is zero for a = 1 and a = 1/2 (zeta(s, 1/2) = (2^s - 1) zeta(s)), and nowhere else that is exactly representable; the recurrence
   // zeta(s, a + 1) = zeta(s, a) - a^(-s) gives zeta(-2, 2) = -1 and zeta(-2, 1.5) = -1/4
   CHECK_EQUAL(hurwitz_zeta(-2.0, 0.5), 0.0);
   CHECK_EQUAL(hurwitz_zeta(-8.0, 0.5), 0.0);
   CHECK_LE(std::fabs(hurwitz_zeta(-2.0, 2.0) + 1.0), 4 * eps);
   CHECK_LE(std::fabs(hurwitz_zeta(-2.0, 1.5) + 0.25), 4 * eps * 0.25);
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
   test_error_classes();
   test_range_cases();
   test_exact_values();
   test_known_values();
   // the minimum of points answered (of 136) is a little below what the two sets give today (long double 132 and 128, 50 digits 135 and 135, 100 digits 136 and 136):
   // a change that makes the function refuse more points than that fails the test
   // long double: 126 with the 64 digits of an x87 mantissa (128 and 132 answered), 118 where it is a double (macOS on arm, MSVC: 123 and 131 answered)
   const int min_long_double = std::numeric_limits<long double>::digits > 53 ? 126 : 118;
   test_mp_table<long double>("LONG DOUBLE calibration", hz_mp_data, min_long_double);
   test_mp_table<long double>("LONG DOUBLE validation", hz_mp_data2, min_long_double);
   test_mp_table<boost::multiprecision::cpp_bin_float_50>("CPP_BIN_FLOAT_50 calibration", hz_mp_data, 133);
   test_mp_table<boost::multiprecision::cpp_bin_float_50>("CPP_BIN_FLOAT_50 validation", hz_mp_data2, 133);
   test_mp_table<boost::multiprecision::cpp_bin_float_100>("CPP_BIN_FLOAT_100 calibration", hz_mp_data, 134);
   test_mp_table<boost::multiprecision::cpp_bin_float_100>("CPP_BIN_FLOAT_100 validation", hz_mp_data2, 134);
   return boost::math::test::report_errors();
}
