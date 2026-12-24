//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Hurwitz zeta function zeta(s, a) = sum_{k >= 0} (a + k)^(-s), for complex s and a with Re a > 0, by the Euler-Maclaurin formula
//
//    zeta(s, a) = sum_{k<N} (a+k)^(-s) + w^(1-s) / (s-1) + w^(-s) / 2 + sum_{j=1}^{M} B_2j / (2j)! (s)_(2j-1) w^(-s-2j+1) + R,
//
// with w = a + N, in the arithmetic of T. Where its terms cancel (Re s < 0 and a small), float, double
// and long double use the functional equation of the Riemann zeta function when a is 1 or 1/2, and otherwise Hermite's integral on a
// rotated ray if its terms cancel less.
//
// The cancellation index kappa (the sum of the moduli of the terms over the modulus of the result) gives the estimate of the relative
// error; above the tolerance the function raises an evaluation error.

#ifndef BOOST_MATH_SPECIAL_FUNCIONS_HURWITZ_ZETA_HPP
#define BOOST_MATH_SPECIAL_FUNCIONS_HURWITZ_ZETA_HPP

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
#include <boost/math/special_functions/complex_gamma.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/sign.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/tools/complex.hpp>
#include <boost/math/tools/detail/complex_from_real.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

// The complex type of the working arithmetic for a real type T. For float, double and long double it is std::complex<T>, and for a
// Boost.Multiprecision real type whose complex type is known (<boost/multiprecision/cpp_complex.hpp> and the like are included: the
// trait complex_result_from_scalar<T> is then complete) it is that complex type. Otherwise it is the plain struct below, so that the
// function of a real multiprecision type compiles without Multiprecision's complex headers being included (boostorg/math#1732).
// The detection is by substitution: an incomplete trait is a substitution failure, not an error.
template <class T, class = void>
struct hzg_has_complex_trait : std::false_type {};
template <class T>
struct hzg_has_complex_trait<T, typename std::conditional<false, typename ::boost::multiprecision::complex_result_from_scalar<T>::type, void>::type> : std::true_type {};

template <class T>
struct hzg_plain_complex
{
   using value_type = T;
   T re, im;
   hzg_plain_complex(const T& r = T(0), const T& i = T(0)) : re(r), im(i) {}
   const T& real() const { return re; }
   const T& imag() const { return im; }
   hzg_plain_complex& operator+=(const hzg_plain_complex& b) { re += b.re; im += b.im; return *this; }
   hzg_plain_complex& operator-=(const hzg_plain_complex& b) { re -= b.re; im -= b.im; return *this; }
   hzg_plain_complex& operator*=(const hzg_plain_complex& b) { return *this = *this * b; }
   hzg_plain_complex& operator/=(const hzg_plain_complex& b) { return *this = *this / b; }
   friend hzg_plain_complex operator+(const hzg_plain_complex& a, const hzg_plain_complex& b) { return {a.re + b.re, a.im + b.im}; }
   friend hzg_plain_complex operator-(const hzg_plain_complex& a, const hzg_plain_complex& b) { return {a.re - b.re, a.im - b.im}; }
   friend hzg_plain_complex operator-(const hzg_plain_complex& a) { return {-a.re, -a.im}; }
   friend hzg_plain_complex operator*(const hzg_plain_complex& a, const hzg_plain_complex& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
   friend hzg_plain_complex operator+(const hzg_plain_complex& a, const T& b) { return {a.re + b, a.im}; }
   friend hzg_plain_complex operator+(const T& a, const hzg_plain_complex& b) { return {a + b.re, b.im}; }
   friend hzg_plain_complex operator-(const hzg_plain_complex& a, const T& b) { return {a.re - b, a.im}; }
   friend hzg_plain_complex operator-(const T& a, const hzg_plain_complex& b) { return {a - b.re, -b.im}; }
   friend hzg_plain_complex operator*(const hzg_plain_complex& a, const T& b) { return {a.re * b, a.im * b}; }
   friend hzg_plain_complex operator*(const T& a, const hzg_plain_complex& b) { return {a * b.re, a * b.im}; }
   friend hzg_plain_complex operator/(const hzg_plain_complex& a, const T& b) { return {a.re / b, a.im / b}; }
   // the divisor is scaled by a power of two so that its larger part is in [0.5, 1): the square of a small or large divisor
   // underflows or overflows, and the quotient does not
   friend hzg_plain_complex operator/(const hzg_plain_complex& a, const hzg_plain_complex& b)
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
   friend hzg_plain_complex operator/(const T& a, const hzg_plain_complex& b) { return hzg_plain_complex(a) / b; }
   friend bool operator==(const hzg_plain_complex& a, const hzg_plain_complex& b) { return a.re == b.re && a.im == b.im; }
   friend bool operator!=(const hzg_plain_complex& a, const hzg_plain_complex& b) { return !(a == b); }
   friend hzg_plain_complex exp(const hzg_plain_complex& a)
   {
      using std::cos;
      using std::exp;
      using std::sin;
      const T e = exp(a.re);
      return {e * cos(a.im), e * sin(a.im)};
   }
   // the modulus, scaled so that it is not lost outside the range of the squares; an infinite part gives an infinity, as for std::complex
   friend T abs(const hzg_plain_complex& a)
   {
      using std::fabs;
      using std::sqrt;
      if ((BOOST_MATH_NAMESPACE::isinf)(a.re) || (BOOST_MATH_NAMESPACE::isinf)(a.im))
      {
         return std::numeric_limits<T>::infinity();
      }
      const T m = (std::max)(fabs(a.re), fabs(a.im));
      if (m == T(0))
      {
         return T(0);
      }
      const T x = a.re / m, y = a.im / m;
      return m * sqrt(x * x + y * y);
   }
   friend hzg_plain_complex log(const hzg_plain_complex& w)
   {
      using std::atan2;
      using std::fabs;
      using std::log;
      if ((BOOST_MATH_NAMESPACE::isinf)(w.re) || (BOOST_MATH_NAMESPACE::isinf)(w.im))
      {
         return {std::numeric_limits<T>::infinity(), atan2(w.im, w.re)};
      }
      const T m = (std::max)(fabs(w.re), fabs(w.im));
      if (m == T(0))
      {
         return {-std::numeric_limits<T>::infinity(), atan2(w.im, w.re)};
      }
      const T x = w.re / m, y = w.im / m;
      return {log(m) + log(x * x + y * y) / 2, atan2(w.im, w.re)};
   }
};

template <class T, bool = std::is_floating_point<T>::value || hzg_has_complex_trait<T>::value>
struct hzg_complex_select
{
   using type = tools::detail::complex_from_real_t<T>;
};
template <class T>
struct hzg_complex_select<T, false>
{
   using type = hzg_plain_complex<T>;
};
template <class T>
using hzg_complex_t = typename hzg_complex_select<T>::type;

// the modulus, as the real type
template <class C>
tools::detail::real_from_complex_t<C> hzg_abs(const C& z)
{
   using std::abs;
   return abs(z);
}

template <class C>
bool hzg_finite(const C& z)
{
   return (BOOST_MATH_NAMESPACE::isfinite)(z.real()) && (BOOST_MATH_NAMESPACE::isfinite)(z.imag());
}

// B_2j / (2j)! = (-1)^(j + 1) 2 zeta(2j) / (2 pi)^(2j) for j >= 1: the series converges within these terms or not at all
template <class T>
const std::vector<T>& hzg_coefficients()
{
   static const std::vector<T> table = [] {
      using std::pow;
      std::vector<T> t(static_cast<std::size_t>(41 + tools::digits<T>() / 2));
      for (std::size_t k = 1; k < t.size(); ++k)
      {
         const T c = 2 * BOOST_MATH_NAMESPACE::zeta(T(2 * k)) * pow(constants::two_pi<T>(), -T(2 * k));
         t[k] = (k & 1) ? c : T(-c);
      }
      return t;
   }();
   return table;
}

// The estimate of the relative error, eps kappa (c_1 + c_2 abs(s) L): the second term is the error of exp(-s log(a + k)), and L is the
// larger of the logarithm of the largest a + k and of that of a small a. On the 136 calibration points of long double, cpp_bin_float_50
// and cpp_bin_float_100 the largest error over eps kappa (1 + abs(s) L) was 1.3, 4.3 and 4.4; c = 15 is about 3.4 times the largest.
template <class C>
double hzg_estimate(double kappa, const C& s, const C& a, int terms)
{
   using std::fabs;
   using std::log;
   using T = tools::detail::real_from_complex_t<C>;
   const T m = hzg_abs(a);
   const double up = static_cast<double>(log(T(m + (terms + 1))));
   const double down = m > T(0) ? static_cast<double>(fabs(log(m))) : 0.0;
   return 15.0 * static_cast<double>(tools::epsilon<T>()) * kappa * (1.0 + static_cast<double>(hzg_abs(s)) * (std::max)(up, down));
}

template <class C>
struct hzg_core
{
   C value;
   tools::detail::real_from_complex_t<C> abs_sum;
   int terms;
   bool ok;
};

// The Euler-Maclaurin formula; eps = s - 1 is given apart, so that it is exact when abs(eps) is below the unit roundoff
template <class C>
hzg_core<C> hzg_euler_maclaurin(const C& s, const C& a, const C& eps)
{
   using std::exp;
   using std::log;
   using T = tools::detail::real_from_complex_t<C>;
   const hzg_core<C> bad = {C(), T(0), 0, false};
   const T stop = tools::epsilon<T>() / 10;
   const double abs_s = static_cast<double>(hzg_abs(s));
   // the forward sum stops where the Bernoulli series converges, abs(a + n) of about abs(s) / 2 + 4: a longer sum only adds cancellation
   int n = static_cast<int>((std::max)(0.0, std::ceil((std::max)(10.0, abs_s / 2.0 + 4.0) - static_cast<double>(hzg_abs(a)))));
   C partial(T(0));
   int k_done = 0;
   T abs_sum(0);
   // a series that does not converge is tried again from a longer sum
   for (; n <= 6000; n = static_cast<int>(n * 1.6) + 4)
   {
      for (; k_done < n; ++k_done)
      {
         const C w_k = a + T(k_done), t = exp(-s * log(w_k));
         if (!hzg_finite(t))
         {
            // an infinite sum of moduli marks a term beyond the range of the type
            return {t, std::numeric_limits<T>::infinity(), 0, false};
         }
         partial += t;
         abs_sum += hzg_abs(t);
      }
      const C w = a + T(n), lw = log(w), w_pow = exp(-s * lw);
      if (!hzg_finite(w_pow))
      {
         return bad;
      }
      // w^(1 - s) = exp(-eps log w), computed directly: w^(-s) alone is below the smallest normal number (or above the largest number) for
      // some w where w^(1 - s) is not, and the product w * w^(-s) would lose the digits (or the result)
      const C pole = exp(-eps * lw) / eps, half = w_pow / T(2), winv = T(1) / w, winv2 = winv * winv;
      C total = partial + pole + half, poch = s, wodd = winv;
      T extra(0), prev = (std::numeric_limits<T>::max)();
      bool converged = false;
      int used = 0;
      const std::vector<T>& coefficients = hzg_coefficients<T>();
      for (int j = 1; j < static_cast<int>(coefficients.size()); ++j)
      {
         const C term = poch * w_pow * coefficients[static_cast<std::size_t>(j)] * wodd;
         const T m = hzg_abs(term);
         if (m > prev && j > 3)
         {
            break;
         }
         total += term;
         extra += m;
         used = j;
         prev = m;
         if (m <= stop * (std::max)(hzg_abs(total), (std::numeric_limits<T>::min)()))
         {
            converged = true;
            break;
         }
         poch *= (s + T(2 * j - 1)) * (s + T(2 * j));
         wodd *= winv2;
      }
      if (converged && hzg_finite(total))
      {
         return {total, abs_sum + hzg_abs(pole) + hzg_abs(half) + extra, n + used, true};
      }
   }
   return bad;
}

// Hurwitz's formula, for a real and Re s < 0:
//
//    zeta(s, a0) = 2 Gamma(1 - s) (2 pi)^(s - 1) sum_{n >= 1} sin(2 pi n a0 + pi s / 2) n^(s - 1),   0 < a0 <= 1,
//
// and zeta(s, a) = zeta(s, a0) - sum_{j < m} (a0 + j)^(-s) with a = a0 + m. The terms decrease like n^(Re s - 1), so that it is used only where
// a few hundred terms are enough; for a complex a they grow like exp(2 pi n abs(Im a)). On the other side the sum does not cancel and the
// formula has a cancellation index of about one, where the Euler-Maclaurin formula cancels and Hermite's integral cancels for a large abs(Im s).
template <class T>
double hzg_fourier_re_s_limit()
{
   // n^(Re s - 1) below the unit roundoff for n = 128
   return 1.0 - std::ceil(-std::log(static_cast<double>(std::numeric_limits<T>::epsilon())) / std::log(128.0));
}

template <class C>
hzg_core<C> hzg_fourier(const C& s, const tools::detail::real_from_complex_t<C>& a)
{
   using std::ceil;
   using std::exp;
   using std::log;
   using std::pow;
   using T = tools::detail::real_from_complex_t<C>;
   const hzg_core<C> bad = {C(), T(0), 0, false};
   const T pi = constants::pi<T>();
   // sin(x + pi s / 2) is the difference of two exponentials, one of modulus exp(pi abs(Im s) / 2): it has to stay in the range of the type
   if (!(pi * hzg_abs(C(T(0), s.imag())) / 2 < T(0.9) * tools::log_max_value<T>()))
   {
      return bad;
   }
   const T m = ceil(a) - 1;
   const T a0 = a - m;
   const C i_unit(T(0), T(1));
   // exp(+-i pi s / 2): the phase from cos_pi and sin_pi, which reduce Re s / 2 exactly, while a product with a rounded pi loses digits as abs(s) grows
   const T c = cos_pi(s.real() / 2), d = sin_pi(s.real() / 2), grow = exp(pi * s.imag() / 2);
   const C e_plus(c / grow, d / grow), e_minus(c * grow, -d * grow);
   const T stop = tools::epsilon<T>() / 10;
   C sum(T(0));
   T abs_terms(0);
   bool converged = false;
   int n = 1;
   for (; n <= 512; ++n)
   {
      const T ln_n = log(static_cast<T>(n));
      const T x = 2 * static_cast<T>(n) * a0;
      const C u(cos_pi(x), sin_pi(x));
      const C sine = (u * e_plus - C(u.real(), -u.imag()) * e_minus) / C(T(0), T(2));
      const C term = sine * exp(C((s.real() - 1) * ln_n, s.imag() * ln_n));
      const T m_term = hzg_abs(term);
      sum += term;
      abs_terms += m_term;
      if (n > 3 && m_term <= stop * hzg_abs(sum))
      {
         converged = true;
         break;
      }
   }
   if (!converged || !hzg_finite(sum))
   {
      return bad;
   }
   // 2 Gamma(1 - s) (2 pi)^(s - 1). For a real s the two factors are computed apart: the logarithm of one and of the other are large, partly cancel,
   // and their rounding errors are multiplied by the exponential
   const C pref = s.imag() == T(0) && T(1) - s.real() < T(max_factorial<T>::value)
      ? C(2 * BOOST_MATH_NAMESPACE::tgamma(T(1) - s.real()) * pow(2 * pi, s.real() - 1), T(0))
      : C(exp(BOOST_MATH_NAMESPACE::lgamma(C(T(1) - s)) + (s - T(1)) * log(2 * pi)) * T(2));
   C value = pref * sum;
   T abs_sum = hzg_abs(pref) * abs_terms;
   for (int j = 0; j < static_cast<int>(m); ++j)
   {
      const C shift = exp(-s * log(a0 + static_cast<T>(j)));
      value -= shift;
      abs_sum += hzg_abs(shift);
   }
   if (!hzg_finite(value) || !(abs_sum < (std::numeric_limits<T>::max)()))
   {
      return bad;
   }
   return {value, abs_sum, n, true};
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
   // an integral that fails is not taken: the caller looks at its error estimate
   static const quadrature::exp_sinh<T, policies::policy<policies::domain_error<policies::ignore_error>, policies::evaluation_error<policies::ignore_error>>> integrator;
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
      if (!hzg_finite(y))
      {
         in_range = false;
         return C(0);
      }
      return y;
   };
   T l1 = std::numeric_limits<T>::infinity();  // stays infinite, so the result is refused, if the integrator gives up early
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
   detail::hzg_complex_t<T> value;
   double kappa;
   double error;
   int status; // 0 ok, 1 domain (Re a <= 0 or abs(s) > 400), 2 pole, 3 evaluation (series, cancellation), 4 overflow, 5 underflow
   int terms;  // the number of terms of the sum and of the Bernoulli series
};

// the default tolerance: half the digits
template <class T>
double hzg_default_tolerance()
{
   return std::sqrt(static_cast<double>(std::numeric_limits<T>::epsilon()));
}

// eps, when given, is s - 1 exactly
template <class T>
hzg_result<T> hzg_zeta(const detail::hzg_complex_t<T>& s, const detail::hzg_complex_t<T>& a, const detail::hzg_complex_t<T>* eps, double tol)
{
   using C = detail::hzg_complex_t<T>;
   const double nan = std::numeric_limits<double>::quiet_NaN();
   const C nan_value(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN());
   const hzg_result<T> domain = {nan_value, nan, nan, 1, 0};
   if (!hzg_finite(a) || !hzg_finite(s) || (eps != nullptr && !hzg_finite(*eps)))
   {
      return domain;
   }
   const C offset = eps ? *eps : C(s - T(1));
   if (!(a.real() > T(0)) || !(hzg_abs(s) <= T(400)))
   {
      return domain;
   }
   if (offset.real() == T(0) && offset.imag() == T(0))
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
         const C v(T(T(1) / 2 - a.real()), T(-a.imag()));
         return {v, 1.0, 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon()), 0, 0};
      }
      if (s.real() < T(0) && floor(s.real() / 2) == s.real() / 2 && (a.real() == T(1) || a.real() == T(1) / 2) && a.imag() == T(0))
      {
         return {C(T(0), T(0)), 1.0, 0.0, 0, 0};
      }
   }
   if constexpr (std::is_floating_point<T>::value || tools::is_complex_type<C>::value)
   {
      // Hurwitz's formula for a real a and a negative Re s: a few terms where the other methods cancel or are slow, and no cancellation itself
      if (eps == nullptr && a.imag() == T(0) && a.real() <= T(100) && static_cast<double>(s.real()) <= hzg_fourier_re_s_limit<T>())
      {
         const hzg_core<C> f = hzg_fourier(s, a.real());
         if (f.ok)
         {
            const T fabs_z = hzg_abs(f.value);
            if (fabs_z >= (std::numeric_limits<T>::min)())
            {
               const double fk = static_cast<double>(f.abs_sum / fabs_z);
               const double fest = hzg_estimate(fk, s, a, f.terms) + 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon());
               if (fest <= tol)
               {
                  return {f.value, fk, fest, 0, f.terms};
               }
            }
         }
      }
   }
   const hzg_core<C> core = hzg_euler_maclaurin(s, a, offset);
   const double inf = std::numeric_limits<double>::infinity();
   C z(T(0));
   T zabs(0);
   double kappa = inf;
   int terms = core.terms;
   double quadrature = 0;
   if (!core.ok && core.abs_sum > T(0) && s.real() > T(0))
   {
      // the terms decrease from the first, so the value is beyond the range as well
      return {core.value, inf, inf, 4, 0};
   }
   if (core.ok && core.abs_sum < (std::numeric_limits<T>::min)())
   {
      return {nan_value, inf, inf, 5, core.terms};
   }
   if (core.ok)
   {
      z = core.value;
      zabs = hzg_abs(z);
      // the quotient is formed in T: a sum and a result outside the range of a double would give inf / inf
      kappa = static_cast<double>(core.abs_sum / zabs);
   }
   if constexpr (std::is_floating_point<T>::value)
   {
      // where the terms of the Euler-Maclaurin formula cancel (Re s < 0 and a small), Hermite's integral often does not: take the one that cancels less
      if (!(kappa <= 4.0) && s.real() < 0 && a.imag() == 0 && (a.real() == 1 || a.real() == T(0.5)))
      {
         // the functional equation zeta(s) = 2^s pi^(s - 1) sin(pi s / 2) Gamma(1 - s) zeta(1 - s), and zeta(s, 1/2) = (2^s - 1) zeta(s):
         // a product, and the Euler-Maclaurin formula does not cancel at 1 - s
         // 1 - s is rounded where the offset -s from the pole is not
         const C minus_s = -s;
         const hzg_result<T> r = hzg_zeta<T>(T(1) - s, C(T(1), T(0)), std::abs(s) < T(0.5) ? &minus_s : nullptr, tol);
         if (r.status == 0)
         {
            const T pi = constants::pi<T>();
            const C sine(sin_pi(s.real() / 2) * std::cosh(pi * s.imag() / 2), cos_pi(s.real() / 2) * std::sinh(pi * s.imag() / 2));
            const C two_s = std::exp(s * constants::ln_two<T>());
            C v = std::exp(BOOST_MATH_NAMESPACE::lgamma(T(1) - s) + (s - T(1)) * std::log(pi)) * two_s * sine * r.value;
            if (a.real() != 1)
            {
               // 2^s - 1, which cancels for a small s
               const T x = s.real() * constants::ln_two<T>(), y = s.imag() * constants::ln_two<T>(), h = std::sin(y / 2);
               v *= C(std::expm1(x) * std::cos(y) - 2 * h * h, two_s.imag());
            }
            z = v;
            zabs = hzg_abs(z);
            kappa = r.kappa;
            terms = r.terms;
         }
      }
      else if (!(kappa <= 4.0) && a.real() < T(2000) && std::fabs(a.imag()) < T(2000))
      {
         const bool conjugate = s.imag() < 0;
         const C s_h(s.real(), conjugate ? -s.imag() : s.imag()), a_h(a.real(), conjugate ? -a.imag() : a.imag());
         T abs_sum, error = std::numeric_limits<T>::infinity();
         int shift;
         const C h = hzg_hermite(s_h, a_h, &abs_sum, &error, &shift);
         const double kappa_h = static_cast<double>(abs_sum / std::abs(h)), quadrature_h = static_cast<double>(error / std::abs(h));
         if (kappa_h < kappa && quadrature_h < tol)
         {
            z = conjugate ? std::conj(h) : h;
            zabs = hzg_abs(z);
            kappa = kappa_h;
            quadrature = quadrature_h;
            terms = shift;
         }
      }
   }
   if (!(kappa < inf) || zabs == T(0) || !hzg_finite(z))
   {
      return {nan_value, inf, inf, 3, 0};
   }
   const double est = hzg_estimate(kappa, s, a, terms) + quadrature + 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon());
   // written so that a NaN fails: a comparison with a NaN is false
   if (!(est <= tol))
   {
      return {nan_value, kappa, est, 3, terms};
   }
   // a modulus below the smallest normal number is not rounded
   if (zabs < (std::numeric_limits<T>::min)())
   {
      return {nan_value, kappa, est, 5, terms};
   }
   return {z, kappa, est, 0, terms};
}

// The type of the same kind with Extra decimal digits more, for the guard digits: the sum of Euler-Maclaurin cancels for a negative Re s (the terms grow like
// N^(1 - Re s), and N of about 40 to 60 is needed for 100 digits), and the digits that it loses are recovered by working with more. The library of a real type
// that has such a type specializes this trait (value = true, type = the wider one); this header names no type of Boost.Multiprecision, so that Boost.Math does
// not depend on it. For any other type there is none, and the result is what the type gives.
template <class T, int Extra>
struct hzg_wider
{
   static constexpr bool value = false;
   using type = T;
};

// hzg_zeta<T>, and, if the estimated error is above a hundred unit roundoffs, again with the guard digits: Extra more decimal digits (24, and 64 if that is not enough),
// as the digits that the estimate says are lost, and three more. The result is rounded to T. A larger error than the type's own is the cancellation of the
// terms, not a failure of the method; a result that the wider type cannot give either is returned as it was.
template <class T, int Extra>
bool hzg_try_wider(const hzg_complex_t<T>& s, const hzg_complex_t<T>& a, const hzg_complex_t<T>* eps, double tol, hzg_result<T>& r)
{
   using W = typename hzg_wider<T, Extra>::type;
   using CW = hzg_complex_t<W>;
   const CW sw(W(s.real()), W(s.imag())), aw(W(a.real()), W(a.imag()));
   const CW epsw = eps ? CW(W(eps->real()), W(eps->imag())) : CW();
   const hzg_result<W> rw = hzg_zeta<W>(sw, aw, eps ? &epsw : nullptr, tol);
   if (rw.status != 0)
   {
      return false;
   }
   r.value = hzg_complex_t<T>(static_cast<T>(rw.value.real()), static_cast<T>(rw.value.imag()));
   r.kappa = rw.kappa;
   r.error = rw.error + 0.55 * static_cast<double>(std::numeric_limits<T>::epsilon());
   r.status = 0;
   r.terms = rw.terms;
   return true;
}

template <class T>
hzg_result<T> hzg_zeta_guarded(const hzg_complex_t<T>& s, const hzg_complex_t<T>& a, const hzg_complex_t<T>* eps, double tol)
{
   hzg_result<T> r = hzg_zeta<T>(s, a, eps, tol);
   if constexpr (hzg_wider<T, 24>::value)
   {
      const double unit = static_cast<double>(std::numeric_limits<T>::epsilon());
      if ((r.status == 0 || r.status == 3) && std::isfinite(r.kappa) && std::isfinite(r.error) && r.error > 100 * unit)
      {
         const double digits = std::ceil(std::log10(r.error / unit)) + 3.0;
         if (digits <= 24.0 && hzg_try_wider<T, 24>(s, a, eps, tol, r))
         {
            return r;
         }
         hzg_try_wider<T, 64>(s, a, eps, tol, r);
      }
   }
   return r;
}

template <class RealType, class Policy>
detail::hzg_complex_t<RealType> hzg_finish(const hzg_result<RealType>& r, const char* function, const RealType& s, const Policy& pol)
{
   if (r.status == 0)
   {
      return r.value;
   }
   RealType bad = std::numeric_limits<RealType>::quiet_NaN();
   if (r.status == 1)
   {
      bad = policies::raise_domain_error<RealType>(function, "Requires Re(a) > 0 and abs(s) <= 400, but got Re(s) = %1%.", s, pol);
   }
   else if (r.status == 2)
   {
      bad = policies::raise_pole_error<RealType>(function, "The function has a pole at s = 1, Re(s) = %1%.", s, pol);
   }
   else if (r.status == 4)
   {
      // the value is beyond the range of the type: the overflow error of the policy (an infinity, or an exception)
      bad = policies::raise_overflow_error<RealType>(function, nullptr, pol);
   }
   else if (r.status == 5)
   {
      bad = policies::raise_underflow_error<RealType>(function, nullptr, pol);
   }
   else
   {
      // with a policy that ignores the error, raise_evaluation_error returns the value it is given: give it a NaN
      bad = policies::raise_evaluation_error<RealType>(function, "The series did not converge, the cancellation is too large or the value is out of range, got %1%.", std::numeric_limits<RealType>::quiet_NaN(), pol);
   }
   // an overflow keeps the sign of each part, and a part that is in range
   const auto part = [&](const RealType& v) -> RealType { return r.status != 4 || (BOOST_MATH_NAMESPACE::isnan)(v) ? bad : (BOOST_MATH_NAMESPACE::isfinite)(v) ? v : (BOOST_MATH_NAMESPACE::copysign)(bad, v); };
   return detail::hzg_complex_t<RealType>(part(r.value.real()), part(r.value.imag()));
}

} // namespace detail

// zeta(s, a) with Re a > 0 and abs(s) <= 400, s != 1. T is a real type, or a complex one: std::complex<float>, std::complex<double>,
// std::complex<long double> or a complex type of Boost.Multiprecision. A real multiprecision type needs its complex type as well,
// e.g. <boost/multiprecision/cpp_complex.hpp> for cpp_bin_float.
BOOST_MATH_EXPORT template <class T, class Policy>
T hurwitz_zeta(const T& s, const T& a, const Policy& pol)
{
   constexpr const char* function = "boost::math::hurwitz_zeta<%1%>(%1%, %1%)";
   if constexpr (tools::is_complex_type<T>::value)
   {
      using Real = tools::detail::real_from_complex_t<T>;
      return detail::hzg_finish<Real>(detail::hzg_zeta_guarded<Real>(s, a, nullptr, detail::hzg_default_tolerance<Real>()), function, Real(s.real()), pol);
   }
   else
   {
      using C = detail::hzg_complex_t<T>;
      return detail::hzg_finish<T>(detail::hzg_zeta_guarded<T>(C(s, T(0)), C(a, T(0)), nullptr, detail::hzg_default_tolerance<T>()), function, s, pol).real();
   }
}

BOOST_MATH_EXPORT template <class T>
T hurwitz_zeta(const T& s, const T& a)
{
   return hurwitz_zeta(s, a, policies::policy<>());
}

// zeta(1 + eps, a) for a complex type, with the offset eps from the pole given exactly: 1 + eps is not representable when abs(eps) is
// below the unit roundoff.
BOOST_MATH_EXPORT template <class Complex, class Policy>
Complex hurwitz_zeta_1p(const Complex& eps, const Complex& a, const Policy& pol)
{
   constexpr const char* function = "boost::math::hurwitz_zeta_1p<%1%>(%1%, %1%)";
   using Real = tools::detail::real_from_complex_t<Complex>;
   return detail::hzg_finish<Real>(detail::hzg_zeta_guarded<Real>(Complex(Real(1) + eps), a, &eps, detail::hzg_default_tolerance<Real>()), function, Real(1 + eps.real()), pol);
}

BOOST_MATH_EXPORT template <class Complex>
Complex hurwitz_zeta_1p(const Complex& eps, const Complex& a)
{
   return hurwitz_zeta_1p(eps, a, policies::policy<>());
}

BOOST_MATH_NAMESPACE_END

#endif
