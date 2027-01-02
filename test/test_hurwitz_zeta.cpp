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

#if __has_include(<stdfloat>)
#  include <stdfloat>
#endif

#include "hurwitz_zeta_mp_data.ipp"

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

// Single precision, Re s in [-36, -20], complex a (a real a is served by Hurwitz's formula): the Euler-Maclaurin sum leaves the range of float and
// Hermite's integral is taken instead, where the quadrature can stop on a false convergence (the integrand underflows near the origin and the first
// levels miss its peak). The values are from Arb. Each point of the first table was answered with a relative error of about 1 and no error; now it is
// refused or answered to 1e-3. The points of the second table were answered correctly and must still be answered.
void test_single_precision_false_convergence()
{
   struct row { float re_s, im_s, re_a, im_a; double re, im; };
   static const row false_convergence[] = {
      {-31.2308101f, -43.4459413f, 6.04546184f, 0.000206188925f, -2.525808908395703e+27, -4.5059818126314536e+27},
      {-31.2277118f, 42.4640573f, 2.04143057f, 0.0161946429f, -1.476518904671669e+27, -2.6638846155070884e+27},
      {-35.1715949f, 12.5857031f, 3.0353078f, 0.0770945845f, -1.8157268844406653e+19, 1.2405836969174648e+18},
      {-32.8864875f, 40.4429196f, 2.03586057f, 0.0133776522f, -2.5898117973239896e+28, -5.789769443859454e+27},
      {-32.2451886f, -42.9924709f, 5.04192635f, 0.00124717924f, -2.8276641829507654e+28, 1.8818830909575883e+28},
      {-28.2448568f, 41.9293927f, 6.0275006f, 0.00705011465f, -3.4515899389849645e+24, -1.5705787513736202e+24},
      {-28.8916381f, 44.6814623f, 3.03402861f, 0.000152101862f, -2.4453203820395328e+25, -6.840075773916069e+25},
      {-25.3967684f, 44.1934878f, 2.04458161f, 0.0122636502f, -3.5077543668295037e+22, -9.003287548985173e+21},
      {-34.4596049f, 41.4284934f, 5.04896134f, 0.0006029608f, -8.999046525222391e+29, 1.0792253921735867e+30},
      {-28.3375456f, 43.9817858f, 5.04188977f, 0.00169065762f, 1.0510632017361044e+25, -1.0672508733609709e+25},
      {-32.988615f, -44.5110502f, 7.04323438f, -0.000556832533f, 2.8196382473091945e+29, -3.636877736453325e+29},
      {-29.0796478f, 43.2687508f, 3.04295916f, 0.00780897847f, 2.0095051761729954e+25, 4.512316385156324e+25},
      {-33.8739901f, 34.3520841f, 7.0278461f, 0.0264239503f, -1.1936850620273075e+27, -2.582529303452031e+27},
      {-27.3653133f, -44.1220369f, 7.02667767f, 0.000326458587f, 4.228134683061179e+22, 2.0397072472277602e+24},
      {-30.6992991f, 40.983947f, 6.02099071f, 0.0094515972f, 2.4302623637315937e+26, 2.7406122172314823e+26},
      {-24.9097666f, -44.6096114f, 7.03069069f, -0.00102927776f, -1.0624014347198156e+22, -1.0698867825457058e+22},
      {-27.2966633f, -44.3489988f, 4.04839588f, -0.000381692911f, -1.1945128073394983e+24, 1.6181742414047542e+24},
      {-28.5889992f, 43.1326998f, 3.04970575f, 0.0255233952f, 8.092104436124511e+24, 1.6091703203512776e+25},
      {-31.8336824f, -42.9601281f, 3.04974571f, -0.00334357342f, -1.3323318992878997e+28, 4.726559527758861e+27},
      {-30.9405744f, -37.8417342f, 2.03175905f, -0.0164343698f, 2.8097736986792886e+25, -7.128534999626449e+25},
      {-24.9603876f, -44.7901748f, 6.02925021f, 0.00141812466f, -7.669860948054084e+21, -1.6454798317881697e+22},
      {-29.5257744f, 41.0118513f, 4.0323776f, 0.00358208976f, 3.0650025721932276e+25, -1.1462034547999588e+24},
      {-28.5630925f, -43.6753465f, 5.02818621f, -0.00625406946f, 2.0749811317477904e+25, -1.5681587590120942e+24},
      {-34.5440696f, -42.3247253f, 3.04888947f, -0.00921175452f, 3.0763438983426054e+30, -1.256147666639244e+30},
      {-31.6079954f, 40.7800113f, 7.04538343f, -0.000379256844f, -3.0286948255733714e+26, 2.0163175902285614e+27},
      {-31.6812668f, 35.73376f, 4.04595891f, 0.0235820682f, 7.665507500092145e+25, -2.6681653390608354e+25},
      {-31.7470573f, 43.5544343f, 6.03074457f, 0.0122494481f, -1.1665785868922283e+28, 1.3924975801105829e+28},
      {-28.923235f, 43.4870286f, 5.03551855f, 0.00118053159f, 3.102154891745885e+25, 2.319018835098135e+25},
      {-33.1544389f, -37.8592822f, 2.04243285f, -0.028970921f, -7.330837348406176e+27, -3.7934622677383586e+27},
      {-29.5946703f, 40.8480126f, 4.03058419f, 0.000143521297f, 2.924458074022618e+25, 1.1004692507166058e+25},
      {-28.2374528f, 40.7492505f, 4.02414659f, 0.0117746873f, 1.8232144617837484e+24, -4.500965576327418e+23},
      {-30.2365745f, -40.723202f, 5.03117094f, -0.00370283207f, 5.828119573240284e+25, -9.674275738700778e+25},
      {-32.5694006f, 43.2724995f, 7.04686695f, 0.0147021856f, -8.941421463436147e+28, -1.4760316923624515e+28},
      {-30.0710387f, -41.0239671f, 2.03094226f, -0.00736640028f, 9.490815407974697e+25, -2.865073747182548e+25},
      {-30.8254148f, -41.6069819f, 7.04562925f, -0.00582163684f, 5.9819668417626584e+26, 3.615039016357146e+26},
      {-27.3026202f, 44.7438268f, 2.04209848f, 0.00918920219f, -2.657255654364147e+24, -3.731927414659154e+23},
      {-27.1219586f, 43.3811822f, 3.03578534f, 0.0221000331f, 9.087768044591723e+23, -1.6792470046234417e+23},
      {-33.239835f, 38.7424908f, 5.04441465f, 0.0297377364f, 1.2187801181000895e+28, 1.4260343361669906e+28},
      {-27.9926096f, -43.0256131f, 7.04417033f, -0.000750293751f, 2.175760473692116e+24, -3.498538405444724e+24},
      {-29.846346f, -44.6293386f, 4.03766773f, -0.00539824156f, 1.7149333710019063e+26, 5.381760068797091e+26},
   };
   static const row still_answered[] = {
      {-31.4754769f, 0.354834079f, 7.01024617f, 0.00113562885f, -2.659500725315636e+24, 1.93998539887986e+24},
      {-22.2433789f, 12.292156f, 3.01246065f, -0.000172968799f, 2365788452.546226, 6402355833.889806},
      {-30.5469141f, 5.39548291f, 7.01700853f, -0.0130190136f, 6.0372833829733285e+23, -2.0062278536448152e+23},
      {-27.8754339f, 4.9097247f, 3.03078738f, 0.00283901556f, 3045032978.606191, -8760853.676365193},
      {-21.4518164f, -7.99453988f, 4.02252809f, -0.144290049f, -726008348.8442779, -30249096212.86568},
      {-28.5171401f, 6.49047051f, 1.01891724f, 0.336173503f, 68732825018.90012, -509385564048.8231},
      {-28.9787124f, -1.18928991f, 7.01402274f, 0.22803205f, 3.7075613704083787e+22, 3.391686511825658e+21},
      {-20.3148427f, -10.9428005f, 6.04463442f, 0.0105493233f, -82460283841991.42, 164271304261498.8},
   };
   const auto eval = [](const row& r) {
      return boost::math::detail::hzg_zeta<float>(std::complex<float>(r.re_s, r.im_s), std::complex<float>(r.re_a, r.im_a), nullptr,
                                                  boost::math::detail::hzg_default_tolerance<float>());
   };
   const auto error = [](const row& r, const std::complex<float>& v) {
      const std::complex<double> ref(r.re, r.im);
      return std::abs(std::complex<double>(v.real(), v.imag()) - ref) / std::abs(ref);
   };
   for (const row& r : false_convergence)
   {
      const auto v = eval(r);
      if (v.status == 0)
      {
         CHECK_LE(error(r, v.value), 1e-3);
      }
   }
   // these points are near the refusal threshold, where the rounding of the platform (fused multiply-add) can turn one into a refusal
   int answered = 0;
   for (const row& r : still_answered)
   {
      const auto v = eval(r);
      if (v.status == 0)
      {
         ++answered;
         CHECK_LE(error(r, v.value), 1e-3);
      }
      else
      {
         std::cout << "refused: s = (" << r.re_s << ", " << r.im_s << "), a = (" << r.re_a << ", " << r.im_a << ")\n";
      }
   }
   CHECK_LE(7, answered);
}

// std::float32_t (C++23): the function works for the single precision types of <stdfloat>, with real and with complex arguments, and a value
// that is returned is within the refusal threshold sqrt(eps). The values are from Arb.
void test_float32_t()
{
#ifdef __STDCPP_FLOAT32_T__
   using T = std::float32_t;
   using C = std::complex<T>;
   struct row { T re_s, im_s, re_a, im_a; double re, im; };
   static const row data[] = {
      {-3.5f, 0.0f, 0.7f, 0.0f, -0.0053117853278071636, 0},
      {-28.2f, 0.0f, 1.006f, 0.0f, -1605766.1332745303, 0},
      {-5.0f, 0.0f, 1.2f, 0.0f, -0.0014722539682539689, 0},
      {-28.20272445678711f, 8.079463958740234f, 1.0059887170791626f, 0.0f, -141142540953.70663, 278605713947.42767},
      {-5.0f, 3.0f, 1.2f, 0.5f, -1.4726605941000468, 1.3817674203668178},
   };
   const double threshold = std::sqrt(static_cast<double>(std::numeric_limits<T>::epsilon()));
   int answered = 0;
   for (const row& r : data)
   {
      const C v = hurwitz_zeta(C(r.re_s, r.im_s), C(r.re_a, r.im_a), ignore_all());
      if ((boost::math::isnan)(v.real()) || (boost::math::isnan)(v.imag()))
      {
         continue;
      }
      ++answered;
      const std::complex<double> ref(r.re, r.im);
      CHECK_LE(std::abs(std::complex<double>(static_cast<double>(v.real()), static_cast<double>(v.imag())) - ref) / std::abs(ref), threshold);
      if (r.im_s == 0 && r.im_a == 0)
      {
         const T x = hurwitz_zeta(r.re_s, r.re_a, ignore_all());
         if (!(boost::math::isnan)(x))
         {
            CHECK_LE(std::fabs(static_cast<double>(x) - r.re) / std::fabs(r.re), threshold);
         }
      }
   }
   CHECK_GE(answered, 3);
#endif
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

int main()
{
   test_functional_equation();
   test_small_negative_s();
   test_against_50_digits<float>(340);
   test_against_50_digits<double>(400);
   test_plain_complex_infinities();
   test_hurwitz_formula_all();
   test_single_precision_false_convergence();
   test_float32_t();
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
   return boost::math::test::report_errors();
}
