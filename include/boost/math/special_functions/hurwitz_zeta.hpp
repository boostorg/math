//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Hurwitz zeta function zeta(s, a) = sum_{k >= 0} (a + k)^(-s), for complex s and a with Re a > 0, for any real type T, by the
// Euler-Maclaurin formula
//
//    zeta(s, a) = sum_{k<N} (a+k)^(-s) + w^(1-s) / (s-1) + w^(-s) / 2 + sum_{j=1}^{M} B_2j / (2j)! (s)_(2j-1) w^(-s-2j+1) + R,
//
// with w = a + N, in the arithmetic of T (float is computed in double). For float, double and long double, where the terms of that
// formula cancel (Re s < 0 and a small) the function uses the functional equation of the Riemann zeta function when a is 1 or 1/2, and
// otherwise also evaluates Hermite's integral on a rotated ray and keeps the result whose terms cancel less.
//
// The cancellation index kappa (the sum of the absolute values of the terms over the absolute value of the result) gives the estimate
// 15 eps kappa (1 + abs(s) ln(abs(a) + terms + 1)) + 0.55 eps of the relative error; the function raises an evaluation error
// (NaN with a policy that does not throw) when the estimate is above the tolerance, when kappa is above 1 / eps, when the series does
// not converge, and when a value leaves the range of the working type; a result beyond the
// range of T is an overflow error (an infinity with a policy that ignores it) and one below the smallest normal number an underflow error. A domain
// error is raised for Re a <= 0 and abs(s) > 400, a pole error for s = 1. For abs(s - 1) < 0.5 the pole is split off and the
// function computes zeta(s, a) - 1/(s - 1), where (w^(1-s) - 1)/(s - 1) is evaluated by its Taylor series; at s = 1 this regular part is
// -psi(a).
//
// The constants of the estimate are measured, not derived; they are stated with the points they come from.

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_HURWITZ_ZETA_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_HURWITZ_ZETA_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/precision.hpp>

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
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/quadrature/exp_sinh.hpp>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/complex_gamma.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/fpclassify.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

// ------------------------------------------------------------------------------------------------------------------------------
// The working arithmetic: real, complex, from(std::complex<U>), zero, one, from_int, add, sub, neg, mul, div, scale,
// exp, log, abs (a modulus, in the type itself, so that a modulus outside the range of a double is not lost), abs_d (the same as a
// double, for the quantities that are moderate: abs(s), abs(eps)), re_positive, is_zero, finite, coef(j) = B_2j / (2j)!, max_terms,
// stop (the threshold of a series), tiny, est (the estimate of the relative error from kappa, abs(s) and ln(abs(a) + terms + 1)),
// log_scale, eps_w (the unit roundoff), to<T>(complex).
// ------------------------------------------------------------------------------------------------------------------------------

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
   const hzg_core<Ops> bad = {zero, M(0), 0, false};
   const int jmax = Ops::max_terms();
   // the forward sum stops where the Bernoulli series converges, abs(a + n) of about abs(s) / 2 + 4: a longer sum only adds cancellation
   int n = static_cast<int>((std::max)(0.0, std::ceil((std::max)(10.0, Ops::abs_d(s) / 2.0 + 4.0) - Ops::abs_d(a))));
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
            // an infinite sum of moduli marks a term beyond the range of the type
            return {t, std::numeric_limits<M>::infinity(), 0, false};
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

// Hermite's integral
//
//    zeta(s, a) = a^(-s) / 2 + a^(1-s) / (s - 1) + 2 int_0^inf sin(s atan(t / a)) (a^2 + t^2)^(-s/2) / (exp(2 pi t) - 1) dt,
//
// for Im s >= 0, along the ray t = r exp(i phi): on the real axis the integrand cancels like exp(pi Im(s) / 2), on a ray turned towards its
// saddle point t = -s / (2 pi) it does not. The ray has to stay clear of the branch points t = +-i a. The integral is taken at
// Re a in (0, 1] and the terms a^(-s), (a + 1)^(-s), ... are subtracted, the stable direction of the recurrence for Re s < 0, which is
// where the terms of the Euler-Maclaurin formula cancel. Returns the value and writes the sum of the moduli of its terms and the
// error estimate of the quadrature.
template <class T>
std::complex<T> hzg_hermite(std::complex<T> s, std::complex<T> a, T* abs_sum, T* error, int* terms)
{
   using std::abs;
   using C = std::complex<T>;
   static const quadrature::exp_sinh<T> integrator;
   // Re a in (c, c + 1] with c = floor(abs(Im a)), so that the branch points are at least 45 degrees from the real axis
   const int m = static_cast<int>(std::ceil(a.real())) - 1 - static_cast<int>(std::fabs(a.imag()));
   *terms = std::abs(m);
   a -= T(m);
   const T branch = std::atan2(a.real(), std::fabs(a.imag()));
   const T low = a.imag() >= 0 ? T(-0.9) * branch : T(-1.4), high = a.imag() >= 0 ? T(1.4) : T(0.9) * branch;
   const C ray = std::polar(T(1), (std::min)(high, (std::max)(low, (std::max)(T(-1.4), std::arg(-s))))), i(0, 1);
   bool in_range = true;
   const auto f = [&](T r) -> C {
      const C t = r * ray, x = 2 * constants::pi<T>() * t;
      if (!(x.real() < tools::log_max_value<T>()))
      {
         return C(0);
      }
      const C lp = std::log(a + i * t), lm = std::log(a - i * t);
      // half the difference of the logarithms is i atan(t / a): the difference cancels for small t
      const C d = abs(t) < T(0.3) * abs(a) ? i * std::atan(t / a) : (lp - lm) / T(2);
      const T h = std::sin(x.imag() / 2);
      const C expm1x(std::expm1(x.real()) * std::cos(x.imag()) - 2 * h * h, std::exp(x.real()) * std::sin(x.imag()));
      const C y = T(2) * i * std::exp(-s * (lp + lm) / T(2)) * std::sinh(-s * d) / expm1x * ray;
      if (!(BOOST_MATH_NAMESPACE::isfinite)(y.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(y.imag()))
      {
         in_range = false;
         return C(0);
      }
      return y;
   };
   T l1;
   const C integral = integrator.integrate(f, std::sqrt(std::numeric_limits<T>::epsilon()) / 1024, error, &l1);
   const C half = std::exp(-s * std::log(a)) / T(2), pole = T(2) * half * a / (s - T(1));
   C value = half + pole + integral;
   *abs_sum = in_range ? abs(half) + abs(pole) + l1 : std::numeric_limits<T>::infinity();
   for (int j = (std::min)(m, 0); j < (std::max)(m, 0); ++j)
   {
      const C term = std::exp(-s * std::log(a + T(j)));
      value += m < 0 ? term : -term;
      *abs_sum += abs(term);
   }
   return value;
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

// the default tolerance: eps^0.6 (double: 4e-10, float: 7e-5)
template <class T>
double hzg_default_tolerance()
{
   return std::pow(static_cast<double>(std::numeric_limits<T>::epsilon()), 0.6);
}

// s = 1 + eps when eps_given, else s as given
template <class T>
hzg_result<T> hzg_zeta(std::complex<T> s, std::complex<T> a, const std::complex<T>* eps, double tol)
{
   // float is computed in double, as the promote_float policy of the library does by default
   using W = typename std::conditional<std::is_same<T, float>::value, double, T>::type;
   using Ops = hzg_native<W>;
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
   C z = Ops::zero();
   typename Ops::mag zabs(0);
   double kappa = inf;
   int terms = core.terms;
   double quadrature = 0;
   if (!core.ok && core.abs_sum > typename Ops::mag(0) && s.real() > T(0))
   {
      // the terms decrease from the first, so the value is beyond the range as well
      return {Ops::template to<T>(core.value), inf, inf, 4, 0};
   }
   if (core.ok && core.abs_sum < Ops::tiny())
   {
      return {nan_value, inf, inf, 5, core.terms};
   }
   if (core.ok)
   {
      const C pole = split ? Ops::div(one, eps_c) : Ops::zero();
      z = Ops::add(core.value, pole);
      zabs = Ops::abs(z);
      // kappa is formed in the type of the moduli, so that a sum and a result outside the range of a double do not give inf / inf
      kappa = Ops::to_d((core.abs_sum + Ops::abs(pole)) / zabs);
   }
   if constexpr (std::is_floating_point<T>::value)
   {
      // where the terms of the Euler-Maclaurin formula cancel (Re s < 0 and a small), Hermite's integral often does not: take the one that cancels less
      if (!split && !(kappa <= 4.0) && s.real() < 0 && a.imag() == 0 && (a.real() == 1 || a.real() == T(0.5)))
      {
         // the functional equation zeta(s) = 2^s pi^(s - 1) sin(pi s / 2) Gamma(1 - s) zeta(1 - s), and zeta(s, 1/2) = (2^s - 1) zeta(s):
         // a product, and the Euler-Maclaurin formula does not cancel at 1 - s
         const std::complex<W> s_r(s.real(), s.imag());
         // 1 - s is rounded where the offset -s from the pole is not
         const std::complex<W> offset = -s_r;
         const hzg_result<W> r = hzg_zeta<W>(W(1) - s_r, std::complex<W>(W(1), W(0)), std::abs(s_r) < W(0.5) ? &offset : nullptr, tol);
         if (r.status == 0)
         {
            const W pi = constants::pi<W>();
            const std::complex<W> sine(sin_pi(s_r.real() / 2) * std::cosh(pi * s_r.imag() / 2), cos_pi(s_r.real() / 2) * std::sinh(pi * s_r.imag() / 2));
            const std::complex<W> two_s = std::exp(s_r * constants::ln_two<W>());
            std::complex<W> v = std::exp(BOOST_MATH_NAMESPACE::lgamma(W(1) - s_r) + (s_r - W(1)) * std::log(pi)) * two_s * sine * r.value;
            if (a.real() != 1)
            {
               // 2^s - 1, which cancels for a small s
               const W x = s_r.real() * constants::ln_two<W>(), y = s_r.imag() * constants::ln_two<W>(), h = std::sin(y / 2);
               v *= std::complex<W>(std::expm1(x) * std::cos(y) - 2 * h * h, two_s.imag());
            }
            z = Ops::from(v);
            zabs = Ops::abs(z);
            kappa = r.kappa;
            terms = r.terms;
         }
      }
      else if (!split && !(kappa <= 4.0) && a.real() < T(2000) && std::fabs(a.imag()) < T(2000))
      {
         const bool conjugate = s.imag() < 0;
         const std::complex<W> s_h(s.real(), conjugate ? -s.imag() : s.imag()), a_h(a.real(), conjugate ? -a.imag() : a.imag());
         W abs_sum, error;
         int shift;
         const std::complex<W> h = hzg_hermite(s_h, a_h, &abs_sum, &error, &shift);
         const double kappa_h = static_cast<double>(abs_sum / std::abs(h));
         if (kappa_h < kappa)
         {
            z = Ops::from(conjugate ? std::conj(h) : h);
            zabs = Ops::abs(z);
            kappa = kappa_h;
            quadrature = static_cast<double>(error / std::abs(h));
            terms = shift;
         }
      }
   }
   if (!(kappa < inf) || zabs == typename Ops::mag(0) || !Ops::finite(z))
   {
      return {nan_value, inf, inf, 3, 0};
   }
   const double est = Ops::est(kappa, Ops::abs_d(s_w), Ops::log_scale(a_w, terms)) + quadrature + 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon());
   // written so that a NaN fails: a comparison with a NaN is false
   if (!(kappa <= 1.0 / Ops::eps_w()) || !(est <= tol))
   {
      return {nan_value, kappa, est, 3, terms};
   }
   // a result outside the range of T is not rounded: overflow (an infinite part), or underflow (a modulus below the smallest normal number)
   const std::complex<T> value = Ops::template to<T>(z);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(value.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(value.imag()))
   {
      return {value, kappa, est, 4, terms};
   }
   if (zabs < static_cast<typename Ops::mag>((std::numeric_limits<T>::min)()))
   {
      return {nan_value, kappa, est, 5, terms};
   }
   return {value, kappa, est, 0, terms};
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
   // an overflow keeps the sign of each part, and a part that is in range
   const auto part = [&](const RealType& v) { return r.status != 4 || (BOOST_MATH_NAMESPACE::isnan)(v) ? bad : (BOOST_MATH_NAMESPACE::isfinite)(v) ? v : (BOOST_MATH_NAMESPACE::copysign)(bad, v); };
   return std::complex<RealType>(part(r.value.real()), part(r.value.imag()));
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
