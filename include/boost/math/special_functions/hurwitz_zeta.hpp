//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Hurwitz zeta function zeta(s, a) = sum_{k >= 0} (a + k)^(-s), for complex s and a with Re a > 0, for any real type T, by the
// Euler-Maclaurin formula
//
//    zeta(s, a) = sum_{k<N} (a+k)^(-s) + w^(1-s) / (s-1) + w^(-s) / 2 + sum_{j=1}^{M} B_2j / (2j)! (s)_(2j-1) w^(-s-2j+1) + R,
//
// with w = a + N. The algorithm is written once, on a "working arithmetic" that says how a complex working number is added, multiplied,
// divided, exponentiated and logarithmed; the working arithmetic is chosen from the result type T:
//
//    float                 double
//    double                double-word (a pair of doubles, boost/math/tools/double_word_functions.hpp): about 32 digits
//    any other type T      T itself (long double, the types of Boost.Multiprecision, ...), with the Bernoulli numbers of bernoulli_b2n<T>
//
// The cancellation index kappa (the sum of the absolute values of the terms over the absolute value of the result) gives the estimate
// e_W + 0.55 eps_T of the relative error, e_W the estimate of the working arithmetic (2e-29 kappa for the double-word, and
// 15 eps_W kappa (1 + abs(s) ln(abs(a) + terms + 1)) for the native types); the function raises an evaluation error
// (NaN with a policy that does not throw) when the estimate is above the tolerance, when kappa is above 1 / eps_W (every digit of the
// working arithmetic lost), when the series does not converge, and when a value leaves the range of the working type; a result beyond the
// range of T is an overflow error (an infinity with a policy that ignores it) and one below the smallest normal number an underflow error. A domain
// error is raised for Re a <= 0 and abs(s) > 400, a pole error for s = 1. For abs(s - 1) < 0.5 the pole is split off and the
// function computes zeta(s, a) - 1/(s - 1), where (w^(1-s) - 1)/(s - 1) is evaluated by its Taylor series; at s = 1 this regular part is
// -psi(a).
//
// The constants of the estimates are measured, not derived; they are stated in each working arithmetic, with the points they come from. The double-word arithmetic needs the IEEE 754 rounding of every operation:
// do not compile with -ffast-math (or /fp:fast).

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_HURWITZ_ZETA_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_HURWITZ_ZETA_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>

#ifdef BOOST_MATH_NO_CXX17_IF_CONSTEXPR
#error "The header <boost/math/special_functions/hurwitz_zeta.hpp> requires C++17 or later."
#endif

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>
#include <vector>
#endif
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/tools/double_word_functions.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

inline constexpr double hz_coef[61][2] = {
   {0x0p+0, 0x0p+0},
   {0x1.5555555555555p-4, 0x1.5555555555555p-58},
   {-0x1.6c16c16c16c17p-10, 0x1.f49f49f49f49fp-65},
   {0x1.1566abc011567p-15, -0x1.50ffbaa655100p-69},
   {-0x1.bbd779334ef0bp-21, 0x1.4e65f77088199p-75},
   {0x1.66a8f2bf70ebep-26, -0x1.75a7bb0599f07p-80},
   {-0x1.22805d644267fp-31, 0x1.16a73200360d2p-88},
   {0x1.d6db2c4e09162p-37, -0x1.1ed444b9ec588p-95},
   {-0x1.7da4e1f79955cp-42, -0x1.2ff894d037a17p-96},
   {0x1.355871d652e9ep-47, -0x1.88d4ccd141422p-101},
   {-0x1.f57d968caacf1p-53, 0x1.9c31f0af5255fp-108},
   {0x1.967e1f09c376fp-58, -0x1.3ea5a927db8abp-116},
   {-0x1.497d9033a2b5cp-63, -0x1.b843f32aad364p-117},
   {0x1.0b132d7c6ad06p-68, 0x1.01d4526c8e75ep-122},
   {-0x1.b0f72d59f1c16p-74, -0x1.f30b7489fb679p-128},
   {0x1.5ef2da4cca26dp-79, 0x1.6b993adfdd467p-133},
   {-0x1.1c77df96de38bp-84, 0x1.dac59dd0d33acp-143},
   {0x1.cd299de521b62p-90, -0x1.4075f86821e83p-144},
   {-0x1.75cde656574a7p-95, 0x1.89cf9cb4d5178p-150},
   {0x1.2efe8db3b4adfp-100, -0x1.cc0e9671edd3fp-155},
   {-0x1.eb322904761ffp-106, 0x1.3082df2e94ceep-162},
   {0x1.8e25ff9328464p-111, 0x1.857b060807e1ap-166},
   {-0x1.42ba1a349b5d3p-116, 0x1.a4e6a837d57bbp-171},
   {0x1.0597b61cb30d4p-121, -0x1.c3c944137025dp-175},
   {-0x1.a813f6eaa7073p-127, 0x1.625a078b3ac75p-182},
   {0x1.57bea2950f124p-132, -0x1.7a0aec792749ep-186},
   {-0x1.16a101c5fde97p-137, -0x1.b396f8faef3cep-192},
   {0x1.c3b23b05e39f9p-143, 0x1.05c83a5d11a4bp-198},
   {-0x1.6e2193ae496d5p-148, -0x1.6c0e0eaa78934p-202},
   {0x1.28c65557ea2a6p-153, -0x1.ef314e3332960p-207},
   {-0x1.e11cf33c632a8p-159, -0x1.b8a3195fa69e3p-214},
   {0x1.85f9bf8d6b2b2p-164, -0x1.2a07632a10a42p-218},
   {-0x1.3c1a3035e663dp-169, 0x1.b6e0246478591p-225},
   {0x1.00390e238ecb8p-174, 0x1.210d2954046e1p-228},
   {-0x1.9f5f74b6c8690p-180, 0x1.d8eb035c302f1p-234},
   {0x1.50b0462832a12p-185, -0x1.89d3a4722aac7p-240},
   {-0x1.10e8d36905d5ep-190, 0x1.94a5316b7a0d6p-245},
   {0x1.ba6c96ed10bc4p-196, 0x1.af25ec432751fp-251},
   {-0x1.669d9371721f7p-201, 0x1.ab74e14fc6b0cp-255},
   {0x1.22aecc05ace19p-206, 0x1.3a34b6509977dp-260},
   {-0x1.d73cb99591091p-212, 0x1.3f16a443b1f3dp-268},
   {0x1.7df8723315bfcp-217, -0x1.e8372dc5edf4fp-271},
   {-0x1.359d1628b7da8p-222, 0x1.7e42b2944ce8dp-279},
   {0x1.f5ed3bd476459p-228, 0x1.3a5ee75eca690p-286},
   {-0x1.96d8b1366dc40p-233, -0x1.c9e0dc2e84aa4p-287},
   {0x1.49c6fe119408fp-238, -0x1.3d0d9a9e6c56dp-294},
   {-0x1.0b4eb33edc78ap-243, -0x1.c349246cf8c54p-297},
   {0x1.b157ac319d001p-249, 0x1.091b7c48a8286p-305},
   {-0x1.5f4111bbef1f7p-254, -0x1.fc360fb21e576p-310},
   {0x1.1cb745fc9b633p-259, -0x1.7b4cd68b4f4dap-316},
   {-0x1.cd9065a12ae55p-265, 0x1.183f76a50de9bp-320},
   {0x1.762135d3b7626p-270, 0x1.1457e57f3daf2p-327},
   {-0x1.2f42151d3e836p-275, -0x1.5ee53db84bf1ap-329},
   {0x1.eb9fa2508e48dp-281, -0x1.f767a4488925bp-335},
   {-0x1.8e7ebc0670e83p-286, -0x1.2889d042de776p-341},
   {0x1.4302077771e3dp-291, 0x1.4bd139c45b822p-345},
   {-0x1.05d20356e10a9p-296, -0x1.4304c82894791p-350},
   {0x1.a8727ac8a00c8p-302, 0x1.747a92c233abbp-357},
   {-0x1.580b3f036df3ap-307, -0x1.2845f888f054bp-361},
   {0x1.16df1b02e485dp-312, -0x1.1a5c178a36a27p-367},
   {-0x1.c416e6a7847b9p-318, -0x1.532f2e3d4880dp-373}
};


// ------------------------------------------------------------------------------------------------------------------------------
// The working arithmetics. Each one has: real, complex, from(std::complex<U>), zero, one, from_int, add, sub, neg, mul, div, scale,
// exp, log, abs (a modulus, in the type mag: a double for the double-word, the type itself for the native arithmetics, so that a modulus
// outside the range of a double is not lost), abs_d (the same as a double, for the quantities that are moderate: abs(s), abs(eps)),
// re_positive, is_zero, finite, coef(j) = B_2j / (2j)!, max_terms, stop (the threshold of a series, a mag), tiny (a mag), est (the estimate
// of the relative error of the working arithmetic from kappa, abs(s) and ln(abs(a) + terms + 1)), log_scale, eps_w (the unit roundoff),
// to<T>(complex).
// ------------------------------------------------------------------------------------------------------------------------------

struct hzg_double_word
{
   using real = dw64;
   using complex = dw_complex;
   template <class U>
   static complex from(const std::complex<U>& z) { return dw_cfrom(std::complex<double>(static_cast<double>(z.real()), static_cast<double>(z.imag()))); }
   static complex zero() { return {{0.0, 0.0}, {0.0, 0.0}}; }
   static complex one() { return {{1.0, 0.0}, {0.0, 0.0}}; }
   static complex from_int(int n) { return {{static_cast<double>(n), 0.0}, {0.0, 0.0}}; }
   static complex add(const complex& a, const complex& b) { return dw_cadd(a, b); }
   static complex sub(const complex& a, const complex& b) { return dw_csub(a, b); }
   static complex neg(const complex& a) { return dw_cneg(a); }
   static complex mul(const complex& a, const complex& b) { return dw_cmul(a, b); }
   static complex div(const complex& a, const complex& b) { return dw_cdiv(a, b); }
   static complex scale_half(const complex& a) { return dw_creal(a, dw64{0.5, 0.0}); }
   static complex scale_coef(const complex& a, int j) { return dw_creal(a, coef(j)); }
   static complex exp(const complex& a) { return dw_cexp(a); }
   static complex log(const complex& a) { return dw_clog(a); }
   using mag = double;
   static mag abs(const complex& a) { return dw_cabs(a); }
   static double abs_d(const complex& a) { return dw_cabs(a); }
   static double to_d(mag m) { return m; }
   static bool re_positive(const complex& a) { return a.re.hi > 0.0; }
   static bool is_zero(const complex& a) { return a.re.hi == 0.0 && a.im.hi == 0.0; }
   static bool finite(const complex& a) { return dw_cfinite(a); }
   static real coef(int j) { return real{hz_coef[j][0], hz_coef[j][1]}; }
   static int max_terms() { return 60; }
   static mag stop() { return 1e-33; }
   static mag tiny() { return 1e-300; }
   static double log_scale(const complex& a, int terms) { return std::log(dw_cabs(a) + terms + 1.0); }
   // the estimate of the relative error of the working arithmetic: 2e-29 kappa, measured (6.1e-30 kappa was the largest ratio of the calibration)
   static double est(double kappa, double, double) { return 2e-29 * kappa; }
   static double eps_w() { return 1.2325951644078309e-32; } // 2^-106
   template <class T>
   static std::complex<T> to(const complex& a) { return std::complex<T>(static_cast<T>(a.re.hi + a.re.lo), static_cast<T>(a.im.hi + a.im.lo)); }
};

template <class T>
struct hzg_native
{
   using real = T;
   struct complex
   {
      T re;
      T im;
   };
   template <class U>
   static complex from(const std::complex<U>& z) { return {T(z.real()), T(z.imag())}; }
   static complex zero() { return {T(0), T(0)}; }
   static complex one() { return {T(1), T(0)}; }
   static complex from_int(int n) { return {T(n), T(0)}; }
   static complex add(const complex& a, const complex& b) { return {a.re + b.re, a.im + b.im}; }
   static complex sub(const complex& a, const complex& b) { return {a.re - b.re, a.im - b.im}; }
   static complex neg(const complex& a) { return {-a.re, -a.im}; }
   static complex mul(const complex& a, const complex& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
   // a / b with the divisor scaled by a power of two, exactly, so that its larger part is in [0.5, 1): the square of a small or large divisor
   // underflows or overflows, and the quotient does not
   static complex div(const complex& a, const complex& b)
   {
      using std::fabs;
      using std::frexp;
      using std::ldexp;
      const T m = (std::max)(fabs(b.re), fabs(b.im));
      int e = 0;
      if (m > T(0) && (BOOST_MATH_NAMESPACE::isfinite)(m))
      {
         frexp(m, &e);
      }
      const T br = ldexp(b.re, -e), bi = ldexp(b.im, -e);
      const T den = br * br + bi * bi;
      return {ldexp((a.re * br + a.im * bi) / den, -e), ldexp((a.im * br - a.re * bi) / den, -e)};
   }
   static complex scale_half(const complex& a) { return {a.re / 2, a.im / 2}; }
   static complex scale_coef(const complex& a, int j) { const T c = coef(j); return {a.re * c, a.im * c}; }
   static complex exp(const complex& a)
   {
      using std::exp;
      using std::cos;
      using std::sin;
      const T e = exp(a.re);
      return {e * cos(a.im), e * sin(a.im)};
   }
   static complex log(const complex& w)
   {
      using std::fabs;
      using std::log;
      using std::atan2;
      const T m = (std::max)(fabs(w.re), fabs(w.im));
      if (m == T(0))
      {
         return {-std::numeric_limits<T>::infinity(), atan2(w.im, w.re)};
      }
      const T x = w.re / m, y = w.im / m;
      return {log(m) + log(x * x + y * y) / 2, atan2(w.im, w.re)};
   }
   using mag = T;
   static mag abs(const complex& a)
   {
      using std::fabs;
      using std::sqrt;
      const T m = (std::max)(fabs(a.re), fabs(a.im));
      if (m == T(0))
      {
         return T(0);
      }
      const T x = a.re / m, y = a.im / m;
      return m * sqrt(x * x + y * y);
   }
   static double abs_d(const complex& a) { return static_cast<double>(abs(a)); }
   static double to_d(mag m) { return static_cast<double>(m); }
   static bool re_positive(const complex& a) { return a.re > T(0); }
   static bool is_zero(const complex& a) { return a.re == T(0) && a.im == T(0); }
   static bool finite(const complex& a) { return (BOOST_MATH_NAMESPACE::isfinite)(a.re) && (BOOST_MATH_NAMESPACE::isfinite)(a.im); }
   static real coef(int j)
   {
      static const std::vector<T> table = [] {
         std::vector<T> t(static_cast<std::size_t>(max_terms()) + 1);
         for (int k = 1; k <= max_terms(); ++k)
         {
            t[static_cast<std::size_t>(k)] = bernoulli_b2n<T>(k) / factorial<T>(static_cast<unsigned>(2 * k));
         }
         return t;
      }();
      return table[static_cast<std::size_t>(j)];
   }
   static int max_terms()
   {
      const int digits = std::numeric_limits<T>::digits;
      // max_bernoulli_b2n<T>::value is the size of the table that Boost has precomputed, not a limit of bernoulli_b2n<T>(k), which goes on beyond it
      // (from the tangent numbers); using it here kept cpp_bin_float_200 at 17 terms, with which the sum does not converge
      return 40 + digits / 2;
   }
   static double eps_w()
   {
      const double e = static_cast<double>(std::numeric_limits<T>::epsilon());
      return e > 1e-300 ? e : 1e-300;
   }
   static mag stop() { return static_cast<mag>(0.1 * eps_w()); }
   static mag tiny() { return (std::numeric_limits<T>::min)(); }
   // The error of exp(-s log(a + k)) is about abs(s) abs(log(a + k)) eps: the logarithm is large for the largest a + k, and for a small a (the
   // term k = 0 is a^(-s)); the larger of the two is the scale of the estimate.
   static double log_scale(const complex& a, int terms)
   {
      using std::fabs;
      using std::log;
      const T m = abs(a);
      const double up = static_cast<double>(log(m + T(terms + 1)));
      const double down = m > T(0) ? static_cast<double>(fabs(log(m))) : 0.0;
      return (std::max)(up, down);
   }
   // eps_w kappa (c_1 + c_2 abs(s) ln(abs(a) + terms + 1)): the second term is the error of exp(-s log(a + k)), which is about
   // abs(s log(a + k)) eps_w. On the 136 calibration points (seeds 6001 and 6002) of long double, cpp_bin_float_50 and cpp_bin_float_100
   // the largest error over eps_w kappa (1 + abs(s) ln(abs(a) + terms + 1)) was 1.3, 4.3 and 4.4, and c = 15 is about 3.4 times the largest;
   // the validation on other seeds is in the tests.
   static double est(double kappa, double abs_s, double log_scale_a) { return 15.0 * eps_w() * kappa * (1.0 + abs_s * log_scale_a); }
   template <class U>
   static std::complex<U> to(const complex& a) { return std::complex<U>(static_cast<U>(a.re), static_cast<U>(a.im)); }
};

// the working arithmetic of a result type
template <class T>
struct hzg_working
{
   using type = hzg_native<T>;
};
template <>
struct hzg_working<float>
{
   using type = hzg_native<double>;
};
template <>
struct hzg_working<double>
{
   using type = hzg_double_word;
};

// ------------------------------------------------------------------------------------------------------------------------------
// the algorithm
// ------------------------------------------------------------------------------------------------------------------------------

// sum_{n >= 0} x^n / (n + 1)!, the series of (exp(x) - 1) / x, for abs(x) < 0.5
template <class Ops>
typename Ops::complex hzg_phi(const typename Ops::complex& x)
{
   using C = typename Ops::complex;
   C total = Ops::one();
   C term = Ops::one();
   for (int n = 1; n < 400; ++n)
   {
      term = Ops::div(Ops::mul(term, x), Ops::from_int(n + 1));
      total = Ops::add(total, term);
      if (Ops::abs(term) < Ops::stop() / 10)
      {
         break;
      }
   }
   return total;
}

template <class Ops>
struct hzg_core
{
   typename Ops::complex value;
   typename Ops::mag abs_sum;
   int terms;
   bool ok;
};

// zeta(s, a) - 1/(s - 1) (split true) or zeta(s, a) (split false); eps = s - 1 is given apart, so that it is exact when abs(eps) < eps_w
template <class Ops>
hzg_core<Ops> hzg_regular(const typename Ops::complex& s, const typename Ops::complex& a, const typename Ops::complex& eps, bool split)
{
   using C = typename Ops::complex;
   using M = typename Ops::mag;
   const C zero = Ops::zero();
   const C one = Ops::one();
   hzg_core<Ops> bad = {zero, M(0), 0, false};
   if (!Ops::re_positive(a) || !(Ops::abs_d(s) <= 400.0))
   {
      return bad;
   }
   const int jmax = Ops::max_terms();
   int n = (std::max)(10, static_cast<int>(Ops::abs_d(s) / 2.0) + 4);
   C partial = zero;
   int k_done = 0;
   M abs_sum = M(0);
   for (int attempt = 0; attempt < 14; ++attempt)
   {
      while (k_done < n)
      {
         const C w_k = Ops::add(a, Ops::from_int(k_done));
         const C t = Ops::exp(Ops::mul(Ops::neg(s), Ops::log(w_k)));
         if (!Ops::finite(t))
         {
            return bad;
         }
         partial = Ops::add(partial, t);
         abs_sum += Ops::abs(t);
         ++k_done;
      }
      const C w = Ops::add(a, Ops::from_int(n));
      const C lw = Ops::log(w);
      const C w_pow = Ops::exp(Ops::mul(Ops::neg(s), lw));
      if (!Ops::finite(w_pow))
      {
         return bad;
      }
      const C x = Ops::neg(Ops::mul(eps, lw));
      // w^(1 - s) = exp(-eps log w), computed directly: w^(-s) alone is below the smallest normal number (or above the largest number) for
      // some w where w^(1 - s) is not, and the product w * w^(-s) would lose the digits (or the result)
      const C w1s = Ops::exp(x);
      C pole;
      if (!split)
      {
         pole = Ops::div(w1s, eps);
      }
      else if (Ops::abs_d(x) < 0.5)
      {
         pole = Ops::neg(Ops::mul(lw, hzg_phi<Ops>(x)));
      }
      else
      {
         pole = Ops::div(Ops::sub(w1s, one), eps);
      }
      C total = Ops::add(partial, pole);
      const M abs_pole = Ops::abs(pole);
      const C half = Ops::scale_half(w_pow);
      total = Ops::add(total, half);
      const C winv = Ops::div(one, w);
      const C winv2 = Ops::mul(winv, winv);
      C poch = s;
      C wodd = winv;
      M extra = M(0);
      bool converged = false;
      M prev = (std::numeric_limits<M>::max)();
      int used = 0;
      for (int j = 1; j <= jmax; ++j)
      {
         const C term = Ops::mul(Ops::scale_coef(Ops::mul(poch, w_pow), j), wodd);
         const M m = Ops::abs(term);
         if (m > prev && j > 3)
         {
            break;
         }
         total = Ops::add(total, term);
         extra += m;
         used = j;
         prev = m;
         if (m <= Ops::stop() * (std::max)(Ops::abs(total), Ops::tiny()))
         {
            converged = true;
            break;
         }
         poch = Ops::mul(poch, Ops::mul(Ops::add(s, Ops::from_int(2 * j - 1)), Ops::add(s, Ops::from_int(2 * j))));
         wodd = Ops::mul(wodd, winv2);
      }
      if (converged && Ops::finite(total))
      {
         return {total, abs_sum + abs_pole + Ops::abs(half) + extra, n + used, true};
      }
      n = static_cast<int>(n * 1.6) + 4;
      if (n > 6000)
      {
         return bad;
      }
   }
   return bad;
}

template <class T>
struct hzg_result
{
   std::complex<T> value;
   double kappa;
   double error;
   int status; // 0 ok, 1 domain (Re a <= 0 or abs(s) > 400), 2 pole, 3 evaluation (series, cancellation), 4 overflow, 5 underflow
   int terms;  // the number of terms of the sum and of the Bernoulli series
};

// the default tolerance: 1e-10 for double (the double-word arithmetic), eps^0.6 for the other types (float: 7e-5)
template <class T>
double hzg_default_tolerance()
{
   if (std::is_same<T, double>::value)
   {
      return 1e-10;
   }
   return std::pow(static_cast<double>(std::numeric_limits<T>::epsilon()), 0.6);
}

// s = 1 + eps when eps_given, else s as given
template <class T>
hzg_result<T> hzg_zeta(std::complex<T> s, std::complex<T> a, const std::complex<T>* eps, double tol)
{
   using Ops = typename hzg_working<T>::type;
   using C = typename Ops::complex;
   const double nan = std::numeric_limits<double>::quiet_NaN();
   const std::complex<T> nan_value(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN());
   const hzg_result<T> domain = {nan_value, nan, nan, 1, 0};
   if (!(BOOST_MATH_NAMESPACE::isfinite)(a.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(a.imag()) || !(BOOST_MATH_NAMESPACE::isfinite)(s.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(s.imag()) ||
       (eps != nullptr && (!(BOOST_MATH_NAMESPACE::isfinite)(eps->real()) || !(BOOST_MATH_NAMESPACE::isfinite)(eps->imag()))))
   {
      return domain;
   }
   const C one = Ops::one();
   const C a_w = Ops::from(a);
   const C eps_c = eps ? Ops::from(*eps) : Ops::sub(Ops::from(s), one);
   const C s_w = eps ? Ops::add(one, eps_c) : Ops::from(s);
   if (!Ops::re_positive(a_w) || !(Ops::abs_d(s_w) <= 400.0))
   {
      return domain;
   }
   if (Ops::is_zero(eps_c))
   {
      return {nan_value, nan, nan, 2, 0};
   }
   if (eps == nullptr && s.imag() == T(0))
   {
      // The values that are known exactly, and that the series cannot give with a relative error: zeta(0, a) = 1/2 - a, and the trivial zeros
      // zeta(-2k, 1) = zeta(-2k, 1/2) = 0 (the Bernoulli polynomial of odd degree is zero at 0, 1/2 and 1; zeta(s, 1/2) = (2^s - 1) zeta(s)).
      // The relative error of a zero is not defined, and the cancellation index of the series is infinite.
      using std::floor;
      if (s.real() == T(0))
      {
         const std::complex<T> v(T(1) / 2 - a.real(), -a.imag());
         return {v, 1.0, 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon()), 0, 0};
      }
      if (s.real() < T(0) && floor(s.real() / 2) == s.real() / 2 && (a.real() == T(1) || a.real() == T(1) / 2) && a.imag() == T(0))
      {
         return {std::complex<T>(T(0), T(0)), 1.0, 0.0, 0, 0};
      }
   }
   const bool split = Ops::abs_d(eps_c) < 0.5;
   const hzg_core<Ops> core = hzg_regular<Ops>(s_w, a_w, eps_c, split);
   const double inf = std::numeric_limits<double>::infinity();
   if (!core.ok)
   {
      return {nan_value, inf, inf, 3, 0};
   }
   const C pole = split ? Ops::div(one, eps_c) : Ops::zero();
   const C z = Ops::add(core.value, pole);
   const typename Ops::mag zabs = Ops::abs(z);
   if (zabs == typename Ops::mag(0) || !Ops::finite(z))
   {
      return {nan_value, inf, inf, 3, 0};
   }
   // kappa is formed in the type of the moduli, so that a sum and a result outside the range of a double do not give inf / inf
   const double kappa = Ops::to_d((core.abs_sum + Ops::abs(pole)) / zabs);
   const double est = Ops::est(kappa, Ops::abs_d(s_w), Ops::log_scale(a_w, core.terms)) + 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon());
   // written so that a NaN fails: a comparison with a NaN is false
   if (!(kappa <= 1.0 / Ops::eps_w()) || !(est <= tol))
   {
      return {nan_value, kappa, est, 3, core.terms};
   }
   // a result outside the range of T is not rounded: overflow (an infinite part), or underflow (a modulus below the smallest normal number)
   const std::complex<T> value = Ops::template to<T>(z);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(value.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(value.imag()))
   {
      return {nan_value, kappa, est, 4, core.terms};
   }
   if (zabs < static_cast<typename Ops::mag>((std::numeric_limits<T>::min)()))
   {
      return {nan_value, kappa, est, 5, core.terms};
   }
   return {value, kappa, est, 0, core.terms};
}

template <class RealType, class Policy>
std::complex<RealType> hzg_finish(const hzg_result<RealType>& r, const char* function, const std::complex<RealType>& s, const Policy& pol)
{
   using policies::raise_domain_error;
   using policies::raise_evaluation_error;
   using policies::raise_overflow_error;
   using policies::raise_pole_error;
   using policies::raise_underflow_error;
   if (r.status == 0)
   {
      return r.value;
   }
   RealType bad = std::numeric_limits<RealType>::quiet_NaN();
   if (r.status == 1)
   {
      bad = raise_domain_error<RealType>(function, "Requires Re(a) > 0 and abs(s) <= 400, but got s = %1%.", s.real(), pol);
   }
   else if (r.status == 2)
   {
      bad = raise_pole_error<RealType>(function, "The function has a pole at s = 1, s = %1%.", s.real(), pol);
   }
   else if (r.status == 4)
   {
      // the value is beyond the range of the type: the overflow error of the policy (an infinity, or an exception)
      bad = raise_overflow_error<RealType>(function, nullptr, pol);
   }
   else if (r.status == 5)
   {
      bad = raise_underflow_error<RealType>(function, nullptr, pol);
   }
   else
   {
      // with a policy that ignores the error, raise_evaluation_error returns the value it is given: give it a NaN
      bad = raise_evaluation_error<RealType>(function, "The series did not converge, the cancellation is too large or the value is out of range, got %1%.", std::numeric_limits<RealType>::quiet_NaN(), pol);
   }
   return std::complex<RealType>(bad, bad);
}

} // namespace detail

// zeta(s, a) for complex s and a with Re a > 0 and abs(s) <= 400, s != 1, for any real type RealType.
BOOST_MATH_EXPORT template <class RealType, class Policy>
std::complex<RealType> hurwitz_zeta(std::complex<RealType> s, std::complex<RealType> a, const Policy& pol)
{
   constexpr const char* function = "boost::math::hurwitz_zeta<%1%>(complex<%1%>, complex<%1%>)";
   return detail::hzg_finish<RealType>(detail::hzg_zeta<RealType>(s, a, nullptr, detail::hzg_default_tolerance<RealType>()), function, s, pol);
}

BOOST_MATH_EXPORT template <class RealType>
std::complex<RealType> hurwitz_zeta(std::complex<RealType> s, std::complex<RealType> a)
{
   return hurwitz_zeta(s, a, policies::policy<>());
}

// zeta(1 + eps, a), with the offset eps from the pole given exactly: 1 + eps is not representable when abs(eps) is below the unit roundoff.
BOOST_MATH_EXPORT template <class RealType, class Policy>
std::complex<RealType> hurwitz_zeta_near_one(std::complex<RealType> eps, std::complex<RealType> a, const Policy& pol)
{
   constexpr const char* function = "boost::math::hurwitz_zeta_near_one<%1%>(complex<%1%>, complex<%1%>)";
   const std::complex<RealType> s = std::complex<RealType>(RealType(1), RealType(0)) + eps;
   return detail::hzg_finish<RealType>(detail::hzg_zeta<RealType>(s, a, &eps, detail::hzg_default_tolerance<RealType>()), function, s, pol);
}

BOOST_MATH_EXPORT template <class RealType>
std::complex<RealType> hurwitz_zeta_near_one(std::complex<RealType> eps, std::complex<RealType> a)
{
   return hurwitz_zeta_near_one(eps, a, policies::policy<>());
}

// the real function, for real s != 1 and real a > 0
BOOST_MATH_EXPORT template <class RealType, class Policy>
RealType hurwitz_zeta(RealType s, RealType a, const Policy& pol)
{
   return hurwitz_zeta(std::complex<RealType>(s, RealType(0)), std::complex<RealType>(a, RealType(0)), pol).real();
}

BOOST_MATH_EXPORT template <class RealType>
RealType hurwitz_zeta(RealType s, RealType a)
{
   return hurwitz_zeta(s, a, policies::policy<>());
}

BOOST_MATH_NAMESPACE_END

#endif
