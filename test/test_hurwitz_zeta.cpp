//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Hurwitz zeta function for float, double, long double and two multiprecision types, against tables of arb at 800 bits. Besides the checks, the test prints for every type the largest ratio of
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
#include <boost/math/special_functions/polygamma.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

#include "hurwitz_zeta_mp_data.ipp"

// The guard digits of hurwitz_zeta need a type with more digits than the real type: the header names no type of Boost.Multiprecision (it would make Boost.Math depend on
// it), so that the library of the type specializes hzg_wider. cpp_bin_float has it here; the decimal digits are bits for digit_base_2.
namespace boost { namespace math { namespace detail {
template <unsigned D, ::boost::multiprecision::backends::digit_base_type DB, class A, class E, E MinE, E MaxE, ::boost::multiprecision::expression_template_option ET, int Extra>
struct hzg_wider<::boost::multiprecision::number<::boost::multiprecision::backends::cpp_bin_float<D, DB, A, E, MinE, MaxE>, ET>, Extra>
{
   static constexpr bool value = true;
   static constexpr unsigned more = DB == ::boost::multiprecision::backends::digit_base_10 ? static_cast<unsigned>(Extra) : static_cast<unsigned>((Extra * 10 + 2) / 3);
   using type = ::boost::multiprecision::number<::boost::multiprecision::backends::cpp_bin_float<D + more, DB, A, E, MinE, MaxE>, ET>;
};
}}}

using boost::math::hurwitz_zeta;
using boost::math::hurwitz_zeta_1p;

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

// float and double against 50 digits: every value that is returned is within the estimate of the function
template <class T>
void test_against_50_digits(int min_answered)
{
   using boost::math::detail::hzg_zeta;
   using R = boost::multiprecision::cpp_bin_float_50;
   using CR = boost::multiprecision::cpp_complex_50;
   int answered = 0;
   for (T re_s : {-6.5f, -2.25f, -0.5f, 0.75f, 2.5f, 9.0f, 25.0f})
   {
      for (T im_s : {0.0f, 1.25f, -7.5f, 22.0f})
      {
         for (T re_a : {0.07f, 0.6f, 1.3f, 5.5f, 48.0f})
         {
            for (T im_a : {0.0f, -0.8f, 3.5f})
            {
               const auto r = hzg_zeta<T>(std::complex<T>(re_s, im_s), std::complex<T>(re_a, im_a), nullptr, boost::math::detail::hzg_default_tolerance<T>());
               const auto ref = hzg_zeta<R>(CR(R(re_s), R(im_s)), CR(R(re_a), R(im_a)), nullptr, 1e-20);
               if (r.status != 0 || ref.status != 0)
               {
                  continue;
               }
               ++answered;
               CHECK_LE(static_cast<double>(abs(CR(R(r.value.real()), R(r.value.imag())) - ref.value) / abs(ref.value)), r.error);
            }
         }
      }
   }
   CHECK_GE(answered, min_answered);
   std::cout << "against 50 digits: answered " << answered << " of 420\n";
}

// zeta(s, a) = a^(-s) + zeta(s, a + 1) and zeta(s, a / 2) + zeta(s, (a + 1) / 2) = 2^s zeta(s, a), within the estimates of the function
template <class T>
void test_identities()
{
   using std::abs;
   using std::exp;
   using std::log;
   using boost::math::detail::hzg_zeta;
   using C = boost::math::tools::detail::complex_from_real_t<T>;
   const double eps = static_cast<double>(std::numeric_limits<T>::epsilon()), tol = boost::math::detail::hzg_default_tolerance<T>();
   const auto bound = [](const boost::math::detail::hzg_result<T>& r) { return r.error * static_cast<double>(abs(r.value)); };
   for (const C& s : {C(T(-3.25), T(0)), C(T(0.5), T(14.125)), C(T(2.75), T(-1.5)), C(T(11.5), T(6.25))})
   {
      for (const C& a : {C(T(0.375), T(0)), C(T(1.75), T(-2.5)), C(T(13.5), T(4.25))})
      {
         const auto z = hzg_zeta<T>(s, a, nullptr, tol), up = hzg_zeta<T>(s, C(a + T(1)), nullptr, tol);
         const auto low = hzg_zeta<T>(s, C(a / T(2)), nullptr, tol), high = hzg_zeta<T>(s, C((a + T(1)) / T(2)), nullptr, tol);
         CHECK_EQUAL(z.status + up.status + low.status + high.status, 0);
         const C power = exp(-s * log(a)), two_s = exp(s * log(T(2)));
         const double rounding = 8 * eps * (1 + static_cast<double>(abs(s)) * (1 + static_cast<double>(abs(log(a)))));
         CHECK_LE(static_cast<double>(abs(z.value - up.value - power)), bound(z) + bound(up) + rounding * static_cast<double>(abs(power)));
         CHECK_LE(static_cast<double>(abs(low.value + high.value - two_s * z.value)), bound(low) + bound(high) + static_cast<double>(abs(two_s)) * (bound(z) + rounding * static_cast<double>(abs(z.value))));
      }
   }
   // the estimate of the function, and the rounding of the other side
   const auto allowed = [&](const C& s, const C& a) { return hzg_zeta<T>(s, a, nullptr, tol).error + 64 * eps; };
   // zeta(-n, a) = -B_(n + 1)(a) / (n + 1), a Bernoulli polynomial
   for (const C& a : {C(T(0.25), T(0)), C(T(2.5), T(1.5)), C(T(7), T(-3))})
   {
      const C a2 = a * a, b2 = a2 - a + T(1) / 6, b4 = a2 * a2 - T(2) * a2 * a + a2 - T(1) / 30;
      CHECK_LE(static_cast<double>(abs(hurwitz_zeta(C(T(-1), T(0)), a) + b2 / T(2)) / abs(b2 / T(2))), allowed(C(T(-1), T(0)), a));
      CHECK_LE(static_cast<double>(abs(hurwitz_zeta(C(T(-3), T(0)), a) + b4 / T(4)) / abs(b4 / T(4))), allowed(C(T(-3), T(0)), a));
   }
   // zeta(s, 1) is the Riemann zeta function, and zeta(n + 1, a) = (-1)^(n + 1) polygamma(n, a) / n!
   for (T s : {T(-3.5), T(0.5), T(3), T(12.5)})
   {
      CHECK_LE(static_cast<double>(abs(hurwitz_zeta(s, T(1)) / boost::math::zeta(s) - 1)), allowed(C(s, T(0)), C(T(1), T(0))));
   }
   for (T a : {T(0.375), T(2.5), T(40)})
   {
      CHECK_LE(static_cast<double>(abs(hurwitz_zeta(T(2), a) / boost::math::polygamma(1, a) - 1)), allowed(C(T(2), T(0)), C(a, T(0))));
      CHECK_LE(static_cast<double>(abs(6 * hurwitz_zeta(T(4), a) / boost::math::polygamma(3, a) - 1)), allowed(C(T(4), T(0)), C(a, T(0))));
   }
}

template <class C>
boost::math::tools::detail::real_from_complex_t<C> cabs_t(const C& z)
{
   using std::abs;
   return abs(z);
}

template <class T, std::size_t N>
void test_mp_table(const char* name, const hz_mp_row (&data)[N], int min_answered)
{
   using boost::math::detail::hzg_zeta;
   int answered = 0, refused = 0;
   double worst_over_est = 0;
   for (const auto& row : data)
   {
      const boost::math::tools::detail::complex_from_real_t<T> a(T(row.a_re), T(row.a_im));
      const T zr = parse<T>(row.z_re), zi = parse<T>(row.z_im);
      const boost::math::tools::detail::complex_from_real_t<T> ref(zr, zi);
      boost::math::tools::detail::complex_from_real_t<T> s(T(row.s_re), T(row.s_im));
      boost::math::tools::detail::complex_from_real_t<T> e(T(row.eps_re), T(row.eps_im));
      if (row.near_pole)
      {
         s = boost::math::tools::detail::complex_from_real_t<T>(T(1), T(0)) + e;
      }
      const auto r = hzg_zeta<T>(s, a, row.near_pole ? &e : nullptr, boost::math::detail::hzg_default_tolerance<T>());
      if (r.status != 0)
      {
         ++refused;
         continue;
      }
      ++answered;
      const double rel = static_cast<double>(cabs_t(r.value - ref) / cabs_t(ref));
      worst_over_est = (std::max)(worst_over_est, rel / r.error);
      CHECK_LE(rel, r.error);
   }
   CHECK_GE(answered, min_answered);
   std::cout << name << " answered " << answered << ", refused " << refused << ", largest error over its estimate " << worst_over_est << "\n";
}

// zeta(s) = -1/2 - s log(2 pi) / 2 + O(s^2), through the functional equation, where 1 - s is rounded
void test_small_negative_s()
{
   const double eps = std::numeric_limits<double>::epsilon();
   for (double s : {-3e-16, -1e-12, -1e-8})
   {
      const double z = -0.5 - s * std::log(2 * boost::math::constants::pi<double>()) / 2;
      CHECK_LE(std::fabs(hurwitz_zeta(s, 1.0) / z - 1), 4 * eps);
      CHECK_LE(std::fabs(hurwitz_zeta(s, 0.5) / (std::expm1(s * boost::math::constants::ln_two<double>()) * z) - 1), 8 * eps);
   }
}

void test_errors()
{
   CHECK_NAN(hurwitz_zeta(2.0, -1.0, ignore_all()));
   CHECK_NAN(hurwitz_zeta(1.0, 2.0, ignore_all()));
   CHECK_NAN(hurwitz_zeta(2.0L, -1.0L, ignore_all()));
   CHECK_NAN(hurwitz_zeta(1.0L, 2.0L, ignore_all()));
   CHECK_NAN(hurwitz_zeta(std::complex<double>(-150.0, 20.0), std::complex<double>(40.0, 1.0), ignore_all()).real());
   CHECK_NAN(hurwitz_zeta(std::complex<float>(-150.0f, 20.0f), std::complex<float>(40.0f, 0.0f), ignore_all()).real());
   using R = boost::multiprecision::cpp_bin_float_50;
   CHECK_TRUE((boost::math::isnan)(hurwitz_zeta(R(2), R(-1), ignore_all())));
   CHECK_TRUE((boost::math::isnan)(hurwitz_zeta(boost::math::tools::detail::complex_from_real_t<R>(R(-300), R(300)), boost::math::tools::detail::complex_from_real_t<R>(R(1), R(0)), ignore_all()).real()));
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
   // the same in double
   CHECK_THROW(hurwitz_zeta(2.0, 1e-300), std::overflow_error);
   CHECK_EQUAL(hurwitz_zeta(300.0, 0.01, ignore_all()), std::numeric_limits<double>::infinity());
   CHECK_EQUAL(hurwitz_zeta(50.0, 1e7), 0.0);
   // the evaluation error: the cancellation is too large
   CHECK_THROW(hurwitz_zeta(std::complex<float>(-150.0f, 20.0f), std::complex<float>(40.0f, 0.0f)), boost::math::evaluation_error);
   CHECK_THROW(hurwitz_zeta(std::complex<double>(-150.0, 20.0), std::complex<double>(40.0, 1.0)), boost::math::evaluation_error);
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
      const std::complex<double> v = hurwitz_zeta_1p(std::complex<double>(e, 0.0), std::complex<double>(1.0, 0.0), ignore_all());
      CHECK_LE(std::fabs(v.real() * e - 1), 4 * eps);
      CHECK_EQUAL(v.imag(), 0.0);
   }
   // large a, where w^(-s) is subnormal and w^(1 - s) is not: zeta(3, a) = 1/(2 a^2) (1 + 1/a) + O(a^(-4))
   for (double a : {1e50, 1e100, 1e105, 1e106, 1e107, 1e108, 1e120, 1e150})
   {
      const double v = hurwitz_zeta(3.0, a, ignore_all());
      const long double A = a;
      const double expected = static_cast<double>(0.5L / (A * A) * (1 + 1 / A));
      // the conditioning in s is abs(s ln a), up to 1000 here
      CHECK_LE(std::fabs(v / expected - 1), 3 * std::log(a) * eps);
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
   CHECK_LE(std::fabs(z2 / (pi * pi / 6) - 1), 4 * std::numeric_limits<long double>::epsilon());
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

// a = 1 and a = 1/2 with Re s < 0 use the functional equation: against the Euler-Maclaurin formula at 50 digits
void test_functional_equation()
{
   using R = boost::multiprecision::cpp_bin_float_50;
   const double eps = std::numeric_limits<double>::epsilon();
   for (double a : {1.0, 0.5})
   {
      for (double re : {-0.25, -1.5, -4.75, -11.5})
      {
         for (double im : {-33.0, -2.5, 0.125, 7.0, 21.5})
         {
            const std::complex<double> v = hurwitz_zeta(std::complex<double>(re, im), std::complex<double>(a, 0.0));
            // a looser tolerance than the default of the type: 20 digits are enough for a double
            const auto r = boost::math::detail::hzg_zeta<R>(boost::math::tools::detail::complex_from_real_t<R>(R(re), R(im)), boost::math::tools::detail::complex_from_real_t<R>(R(a), R(0)), nullptr, 1e-20);
            CHECK_EQUAL(r.status, 0);
            const boost::math::tools::detail::complex_from_real_t<R> ref = r.value;
            const std::complex<double> expected(static_cast<double>(ref.real()), static_cast<double>(ref.imag()));
            // the conditioning in s grows like abs(s) ln abs(s)
            CHECK_LE(std::abs(v - expected) / std::abs(expected), 32 * eps * (1 + std::abs(std::complex<double>(re, im))));
         }
      }
   }
}

} // namespace

// Hurwitz's formula (a real, Re s <= 1 - ceil(log(1/eps) / log(128))): the values are from Arb. The last three points of the first table are
// ones that the Euler-Maclaurin formula and Hermite's integral refused in double (a large abs(Im s)).
struct hf_row { double re_s, im_s, a; const char* re; const char* im; };

template <class C, std::size_t N>
void test_hurwitz_formula(const hf_row (&data)[N], double bound)
{
   using R = typename C::value_type;
   for (const hf_row& r : data)
   {
      const C v = hurwitz_zeta(C(R(r.re_s), R(r.im_s)), C(R(r.a), R(0)));
      const C ref(parse<R>(r.re), parse<R>(r.im));
      CHECK_LE(static_cast<double>(abs(v - ref) / abs(ref)), bound);
   }
}

void test_hurwitz_formula_all()
{
   static const hf_row data[] = {
      {-12.5, 3.25, 0.3, "-1.0997693290559253586005875651533557560759089109166930684210831489232221918646080", "-2.9672452807116525687313922719178157750208906325146992012366813918813677056926828"},
      {-20.25, 300.5, 7.3, "19913061538847337651349407928414745.341660615127594593334754663686062993544958146", "-69685612241744899553034614563236981.805205825178720971258587480122140931972134414"},
      {-9.5, 390.0, 0.05, "751128964584834250.83747816911631490671274047329913980860734796667443511356962458", "-398722477250644872.83871539767890887468518985672427558946498755308538056988825477"},
      {-8.0, 0.5, 1.0, "0.00068153846853793278628798015817752559618037403872678414775205252794169385028871680", "0.0044798151187189244303018669692781344705503353847334484399962894056477533601720682"},
      {-30.0, -200.25, 60.0, "-82459003752556291901351643605533156962479970931343548.099959877535103216797602220", "15820325011425626542456450796674236303652380453272160.773460685548513813640227441"},
      {-22.463002149182305, 363.07371292253197, 0.7860261187831985, "12609231017252154266094969068001787050658.769396763743134661473032248581570925745", "-26174609395257999377304024045148572420222.326444929755138791208454437922271152123"},
      {-23.047848303438162, 378.2285450147589, 51.567075845763064, "215397590195668394354917153040366426358111.38812226807827883095549886339981670232", "787568700549538093288453989904223767993678.98760019886646333036343098040550830623"},
      {-24.542516442960128, 289.2628549696792, 5.894434123730344, "289797476507251959250000910279510589761486.41624424953788857793295347449730493832", "356310919523653849215815496076973781129563.51461072847329802098915869306615804696"},
   };
   static const hf_row data50[] = {
      {-30.5, 100.25, 2.5, "20314416670161205944376854104788062753.719296271487296910723924538927948129120236", "24107505779510186775698506821471507792.139607752504534439829296660755044788552692"},
      {-25.0, 300.0, 0.1, "-4284421177155081590496351892619765832805749.8974292438112632892210838442506113376", "5155750742108410289594633476573678599919650.9687412474463019642942244024526335126"},
      {-40.0, 2.0, 1.0, "-18673584274117131.802720593246697877211499929261298861936364947792801318983095031", "-28124945877679816.548572576288922039624159152278784612163755887699425848469726544"},
      {-28.5, -250.0, 12.7, "22756805871945948687417330423971014431400349055.645377934401171132530771487606219", "13330023626823812576264670350728677250100604217.493912505397835501341269379190043"},
   };
   static const hf_row data100[] = {
      {-60.5, 50.25, 1.5, "613169966120984999403062131028344108169396189904760194035560.14916203603933766190", "-273947262086026833933821830325625795676390782877512400307303.84258615159160283908"},
      {-80.0, -100.0, 0.2, "-8.9937039855866870511777674473355445571877912745132624166967255021539748281254411e+99", "3.2972863527905601890074765776395877698481269888428974774291769521254511614959526e+98"},
      {-55.0, 300.5, 5.5, "-5.8652768252414183046656210107013281406032660426989968183148330713644491548169604e+92", "2.1983415844963667818002355234460999020045664157540175236696253969395508680699073e+93"},
   };
   test_hurwitz_formula<std::complex<double>>(data, 1e-9);
   test_hurwitz_formula<std::complex<long double>>(data, 1e-12);
   test_hurwitz_formula<boost::multiprecision::cpp_complex_50>(data50, 1e-30);
   test_hurwitz_formula<boost::multiprecision::cpp_complex_100>(data100, 1e-45);
}

// the plain complex struct used where a real multiprecision type has no complex type of Multiprecision (#1732): an infinite part gives an
// infinite modulus and the logarithm of an infinite number is infinite, as for std::complex (inf / inf would give a NaN)
void test_plain_complex_infinities()
{
   using P = boost::math::detail::hzg_plain_complex<double>;
   const double inf = std::numeric_limits<double>::infinity();
   CHECK_EQUAL(abs(P(inf, 1.0)), inf);
   CHECK_EQUAL(abs(P(1.0, -inf)), inf);
   CHECK_EQUAL(abs(P(3.0, 4.0)), 5.0);
   CHECK_EQUAL(log(P(inf, 0.0)).re, inf);
   CHECK_EQUAL(log(P(0.0, 0.0)).re, -inf);
}

// A real a and a negative Re s, the sum of Hurwitz's formula: the phase of exp(i pi s / 2) and the factor 2 Gamma(1 - s) (2 pi)^(s - 1) must not lose digits as abs(s) grows.
// With the phase taken from a rounded pi and the factor from the exponential of a sum of logarithms, these points were off by 140 to 2200 epsilons.
template <class Real>
void test_formula_rounding(const double (&data)[4][2])
{
   using R = boost::multiprecision::cpp_bin_float_50;
   for (const auto& d : data)
   {
      const Real s = static_cast<Real>(d[0]), a = static_cast<Real>(d[1]);
      const R ref = hurwitz_zeta(R(s), R(a));
      const R err = abs(R(hurwitz_zeta(s, a)) - ref) / abs(ref);
      CHECK_LE(static_cast<double>(err), 64 * static_cast<double>(std::numeric_limits<Real>::epsilon()));
   }
}

void test_formula_rounding_all()
{
   static const double data_float[4][2] = {{-29.325, 1.325}, {-24.735, 0.695}, {-6.915, 1.225}, {-10.695, 1.185}};
   static const double data_double[4][2] = {{-7.115, 1.275}, {-11.945, 0.985}, {-24.135, 1.035}, {-29.195, 0.785}};
   test_formula_rounding<float>(data_float);
   test_formula_rounding<double>(data_double);
}

// Complex s and a with a negative Re s, 100 digits: the terms of the Euler-Maclaurin formula grow like N^(1 - Re s) and cancel (the cancellation index is
// 1e10 to 1e14 here), so that a computation at the digits of the type loses 11 to 15 of them. The function works with guard digits where the type has a wider one
// (cpp_bin_float and cpp_dec_float), and returns the digits of the type. The six points are those of boostorg/math#1757 (a comment of ckormanyos), with the values
// of a computer algebra system for the rational s and a, which Arb at 700 bits confirms to 1e-102.
void test_complex_negative_re_s_100_digits()
{
   using R = boost::multiprecision::cpp_bin_float_100;
   using CR = boost::multiprecision::cpp_complex_100;
   struct row { const char* s_re; const char* s_im; const char* a_re; const char* a_im; const char* z_re; const char* z_im; };
   static const row data[] = {
      {"-6.84067103067275249547409296489549427833768870390815640155451728328338316239827722521550984345348717377e+00", "-5.20911628778508718184940856827861025466655658191332856498625952218882361867942479627990035637469567248e-01", "5.96996076498431926086295771996581709672068703478061698488114135641729978725052982379491663837602182934e-01", "9.47341713453982484330807237896361690945541380292560608438481065337553366313781775145603507028821735130e-01", "-2.01759387425415180924237166625362508055332116636150246898161311601908901020618298730390528077523502387e-01", "1.38312722542323520355511596531293459299867119917378405622949346971632103776937534913349957932787891050e-01"},
      {"-4.27490447211713942311539270635465043415488568647467081125304750665934954651674282525193227632055152436e+00", "-1.52840278719832894813291657156442115006055123243662876171404959965610746334719395536409678432356104923e+00", "9.00122809515538293173328493353928283850878346314466797552959218624980763992467768747679337740992410109e-01", "9.78720537615059783879859963059125990164114624947547093988569864181913749435464476881294004818441126898e-01", "-4.50206156689078902599645479993202594462083951241003985095548395095392034157798041997359568980933075586e-02", "-2.59959420699515871080925784990792848453770540523306107807232704507723671957688042157264812692468815093e-02"},
      {"-6.16271061647981644026211718037532614511207947365603172867051234763600051368517804392846651505075876049e+00", "1.70564251955048740725615492535115303493111163945395497364818597984233205752733284699713188781954995588e+00", "1.32457292152706867287348816820567501264703916060362170303137587660355034749917624451007389109646571538e-01", "-1.83381546365711732090108610340498102700128346583741430527936766366657984596301217109336498085495537325e+00", "-5.27572851158535245433569244068678991013190393779864349620260924797707822683170084280018953872032223786e-01", "8.30316826047202881241879037186668277599767652377185319711887467484310601332779856692339882742263729522e-01"},
      {"-4.96083717376171324876534251145916130518112975631457032684736406323323340708031593994250575861573093096e+00", "-2.04109764520112009951800962896254420261537076209760382113802677674577857249635603675477778661559904674e+00", "1.14431516509288580093846256439613614500030511478419091679011708780696842108756283107289872617018655128e+00", "2.44016404765019538535974234080339886714502510632468621411906810738849997116947705350968976920372357639e-01", "-5.27288744617221654293100649069163267011224574293420385132321395968661082013674422982916817970961805085e-03", "-4.70589747976126298118346241206593350799969635612844654315003992477914128971546970867112304312325085991e-03"},
      {"-7.58360307912331591291759103748644996937948089246328122722778842865544762992370014978843257356663918477e+00", "-1.03977121996015726032879028046839535392985600037191263612054484826061692811506021495405038525877182856e+00", "1.14913668495242508253387550093473611329339918292682317211433206927096845893659156039902308571694602736e+00", "-1.19005171449050301390628096730985131644080525358315935126656574997945104119629951443888423933212070637e+00", "1.37546246441878344777233230201443837343210691178688209630027153827311343396521485284853341081022158902e+01", "-5.02559817994603556536419929822134825786559830551505703428370731558061648729947993540196682348254161957e+00"},
      {"-5.71313608596376500490042948562462716513497095337645639898807523705761512873587402077928944620118214251e+00", "-1.01414796005344579008798842577808933814821501219225800417086359606488524090584277946269581410037529726e+00", "1.00591849491831151441497383877078670435506490663169117131896149773217210063273634048793068870706641419e+00", "6.79705724201363137361590934021545073593601811463440539145869553364461803323231927926346531795582868607e-01", "-1.67970826341184918022412492486378214809700734305385102295950666312889992147026739765343575945248818613e-03", "-3.25392730154384627662604637065141982898896251920601188895293602404201086068413600208493179204324598202e-02"},
   };
   for (const row& d : data)
   {
      const CR s(R(d.s_re), R(d.s_im)), a(R(d.a_re), R(d.a_im)), ref(R(d.z_re), R(d.z_im));
      const CR z = hurwitz_zeta(s, a);
      CHECK_LE(static_cast<double>(abs(z - ref) / abs(ref)), 1e-96);
   }
}

int main()
{
   test_functional_equation();
   test_small_negative_s();
   test_against_50_digits<float>(340);
   test_against_50_digits<double>(400);
   test_plain_complex_infinities();
   test_hurwitz_formula_all();
   test_identities<double>();
   test_identities<boost::multiprecision::cpp_bin_float_50>();
   test_errors();
   test_error_classes();
   test_range_cases();
   test_formula_rounding_all();
   test_exact_values();
   test_known_values();
   test_mp_table<double>("DOUBLE", hz_mp_data, 9);
   test_mp_table<long double>("LONG DOUBLE", hz_mp_data, 9);
   test_mp_table<boost::multiprecision::cpp_bin_float_50>("CPP_BIN_FLOAT_50", hz_mp_data, 9);
   test_mp_table<boost::multiprecision::cpp_bin_float_100>("CPP_BIN_FLOAT_100", hz_mp_data, 9);
   test_complex_negative_re_s_100_digits();
   return boost::math::test::report_errors();
}
