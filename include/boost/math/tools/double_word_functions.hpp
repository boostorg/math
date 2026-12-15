//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The elementary functions of a double-word number (a pair of doubles hi + lo, see compensated_arithmetic.hpp), and a complex
// double-word number with the operations that the special functions need: exp, log, sincos and atan2 of a double-word number,
// and the sum, product, quotient, logarithm and exponential of a complex one.
//
// The arithmetic (two_sum, two_product, the sum, product and quotient of two double-words) is that of compensated_arithmetic.hpp;
// nothing is implemented twice. The types carry no checks. The checks are in the algorithms, and they are these:
//
//   dw_exp    NaN gives NaN; x > ln(DBL_MAX) gives +infinity and x < -745.2 gives 0 (infinities included). For x between -745.2 and
//             -708 the result is a subnormal number: it is finite and has fewer than 32 digits.
//   dw_log    NaN and x < 0 give NaN, 0 gives -infinity, +infinity gives +infinity. Subnormal and very large arguments (below
//             1e-290 or above 1e290) are scaled by a power of two first, so that the result keeps its 31 digits.
//   dw_sincos a NaN or an infinity gives NaN for both; so does abs(x) > 1e15, where the reduction modulo 2 pi has no digit left;
//             below 1e-150 the result is sin x = x and cos x = 1.
//             The absolute error of the reduction grows like abs(x) times 1e-32.
//   dw_atan2  atan2(0, 0) is 0, and when an argument is infinite or NaN the result is the one of std::atan2, in double only.
//   complex   dw_clog of 0 is (-infinity, 0); arguments of modulus above 1e150 or below 1e-150 are scaled by a power of two; the
//             quotient by 0 and the exponential beyond the range are not checked: the caller tests dw_cfinite on the result.
//
// The accuracy, measured against 60 digits at the points of test/test_double_word_functions.cpp (which also tests every case above), on
// gcc and clang with -O0 to -O3, with and without the contraction of a * b + c: dw_exp 7e-30 relative, dw_log 2.2e-30 relative (also
// near 1), dw_sincos 1.6e-29 absolute for abs(x) up to 1000, dw_atan2 1.0e-31 absolute, dw_clog 1e-31 and dw_cexp 1.2e-31 relative
// to the modulus.
//
// The error-free transformations need the IEEE 754 rounding of every operation: do not compile with -ffast-math or /fp:fast.
// Only double is implemented (the constants are double-word values of ln 2 and 2 pi).

#ifndef BOOST_MATH_TOOLS_DOUBLE_WORD_FUNCTIONS_HPP
#define BOOST_MATH_TOOLS_DOUBLE_WORD_FUNCTIONS_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>

#ifdef BOOST_MATH_NO_CXX17_IF_CONSTEXPR
#error "The header <boost/math/tools/double_word_functions.hpp> requires C++17 or later."
#endif

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#endif

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

using dw64 = double_word<double>;

struct dw_complex
{
   dw64 re;
   dw64 im;
};

inline const double_word_arithmetic<double>& dw_arithmetic()
{
   static const double_word_arithmetic<double> arithmetic;
   return arithmetic;
}

inline dw64 dw_two_sum(double a, double b) { return double_word_arithmetic<double>::two_sum(a, b); }
inline dw64 dw_fast_two_sum(double a, double b) { return double_word_arithmetic<double>::fast_two_sum(a, b); }
inline dw64 dw_add(dw64 a, dw64 b) { return double_word_arithmetic<double>::add(a, b); }
inline dw64 dw_neg(dw64 a) { return double_word_arithmetic<double>::negate(a); }
inline dw64 dw_sub(dw64 a, dw64 b) { return dw_add(a, dw_neg(b)); }
inline dw64 dw_mul(dw64 a, dw64 b) { return dw_arithmetic().multiply(a, b); }
inline dw64 dw_mul_d(dw64 a, double b) { return dw_arithmetic().multiply(a, b); }
inline dw64 dw_div(dw64 a, dw64 b) { return dw_arithmetic().divide(a, b); }

inline dw64 dw_nan() { return {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()}; }

// ln 2 and 2 pi as double-word numbers
inline constexpr dw64 dw_ln2 = {0x1.62e42fefa39efp-1, 0x1.abc9e3b39803fp-56};
inline constexpr dw64 dw_two_pi = {0x1.921fb54442d18p+2, 0x1.1a62633145c07p-52};

// exp(x): argument reduction x = k ln 2 + r with abs(r) <= ln 2 / 2, the Taylor series of exp(r / 512) - 1 to the power 9, and
// 9 squarings by (1 + s)^2 - 1 = 2 s + s^2, which keep the small terms.
inline dw64 dw_exp(dw64 x)
{
   if (std::isnan(x.hi))
   {
      return dw_nan();
   }
   if (x.hi > 709.782712893384)
   {
      return {std::numeric_limits<double>::infinity(), 0.0};
   }
   if (x.hi < -745.2)
   {
      return {0.0, 0.0};
   }
   const double k = std::nearbyint(x.hi / dw_ln2.hi);
   const dw64 r = dw_mul_d(dw_sub(x, dw_mul_d(dw_ln2, k)), 1.0 / 512.0);
   dw64 p = dw_mul(r, r);
   dw64 s = dw_add(r, dw_mul_d(p, 0.5));
   p = dw_mul(p, r);
   s = dw_add(s, dw_div(p, dw64{6.0, 0.0}));
   double factorial = 6.0;
   for (int n = 4; n < 10; ++n)
   {
      factorial *= n;
      p = dw_mul(p, r);
      s = dw_add(s, dw_div(p, dw64{factorial, 0.0}));
   }
   for (int i = 0; i < 9; ++i)
   {
      s = dw_add(dw_mul_d(s, 2.0), dw_mul(s, s));
   }
   s = dw_add(s, dw64{1.0, 0.0});
   const int ki = static_cast<int>(k);
   dw64 result = {std::ldexp(s.hi, ki), std::ldexp(s.lo, ki)};
   if (!std::isfinite(result.hi))
   {
      result = {std::numeric_limits<double>::infinity(), 0.0};
   }
   return result;
}

// log(x) for x in [1e-290, 1e290]: one Newton step from the log of the leading word, y + (x exp(-y) - 1); and for x between 0.99 and
// 1.01, where that step would give only an absolute error of 1e-32, the series log(x) = 2 (u + u^3/3 + u^5/5 + ...) with
// u = (x - 1) / (x + 1), whose terms are relative to the result.
inline dw64 dw_log_core(dw64 x)
{
   if (x.hi > 0.99 && x.hi < 1.01)
   {
      const dw64 u = dw_div(dw_sub(x, dw64{1.0, 0.0}), dw_add(x, dw64{1.0, 0.0}));
      const dw64 u2 = dw_mul(u, u);
      dw64 sum = {0.0, 0.0};
      for (int k = 10; k >= 0; --k)
      {
         sum = dw_add(dw_mul(sum, u2), dw_div(dw64{1.0, 0.0}, dw64{static_cast<double>(2 * k + 1), 0.0}));
      }
      return dw_mul_d(dw_mul(u, sum), 2.0);
   }
   const dw64 y = {std::log(x.hi), 0.0};
   const dw64 e = dw_exp(dw_neg(y));
   return dw_add(y, dw_sub(dw_mul(x, e), dw64{1.0, 0.0}));
}

inline dw64 dw_log(dw64 x)
{
   if (std::isnan(x.hi) || x.hi < 0.0)
   {
      return dw_nan();
   }
   if (x.hi == 0.0)
   {
      return {-std::numeric_limits<double>::infinity(), 0.0};
   }
   if (std::isinf(x.hi))
   {
      return {std::numeric_limits<double>::infinity(), 0.0};
   }
   if (x.hi < 1e-290 || x.hi > 1e290)
   {
      int e = 0;
      std::frexp(x.hi, &e);
      const dw64 scaled = {std::ldexp(x.hi, -e), std::ldexp(x.lo, -e)};
      return dw_add(dw_log_core(scaled), dw_mul_d(dw_ln2, static_cast<double>(e)));
   }
   return dw_log_core(x);
}

// sin and cos of x: the reduction modulo 2 pi, the Taylor series of sin and cos of x / 16, and 4 doublings of the angle.
inline void dw_sincos(dw64 x, dw64& sn, dw64& cs)
{
   if (!std::isfinite(x.hi) || std::fabs(x.hi) > 1e15)
   {
      sn = dw_nan();
      cs = dw_nan();
      return;
   }
   if (std::fabs(x.hi) < 1e-150)
   {
      // sin x = x and cos x = 1 to the double-word precision, and x / 16 would underflow for a subnormal x
      sn = x;
      cs = {1.0, 0.0};
      return;
   }
   const double k = std::nearbyint(x.hi / dw_two_pi.hi);
   dw64 r = dw_sub(x, dw_mul_d(dw_two_pi, k));
   r = dw_mul_d(r, 1.0 / 16.0);
   const dw64 r2 = dw_mul(r, r);
   sn = r;
   cs = {1.0, 0.0};
   dw64 term_s = r;
   dw64 term_c = {1.0, 0.0};
   for (int n = 1; n < 16; ++n)
   {
      term_c = dw_neg(dw_div(dw_mul(term_c, r2), dw64{static_cast<double>((2 * n - 1) * (2 * n)), 0.0}));
      term_s = dw_neg(dw_div(dw_mul(term_s, r2), dw64{static_cast<double>((2 * n) * (2 * n + 1)), 0.0}));
      cs = dw_add(cs, term_c);
      sn = dw_add(sn, term_s);
   }
   for (int i = 0; i < 4; ++i)
   {
      const dw64 s2 = dw_mul_d(dw_mul(sn, cs), 2.0);
      const dw64 c2 = dw_sub(dw64{1.0, 0.0}, dw_mul_d(dw_mul(sn, sn), 2.0));
      sn = s2;
      cs = c2;
   }
}

// atan2(y, x): the angle of the leading words and one Newton correction, theta + (y cos - x sin) / (x cos + y sin).
inline dw64 dw_atan2(dw64 y, dw64 x)
{
   const double t0 = std::atan2(y.hi, x.hi);
   if (!std::isfinite(y.hi) || !std::isfinite(x.hi) || (y.hi == 0.0 && x.hi == 0.0) || std::isnan(t0))
   {
      return {t0, 0.0};
   }
   dw64 sn, cs;
   dw_sincos(dw64{t0, 0.0}, sn, cs);
   const dw64 num = dw_sub(dw_mul(y, cs), dw_mul(x, sn));
   const dw64 den = dw_add(dw_mul(x, cs), dw_mul(y, sn));
   return dw_add(dw64{t0, 0.0}, dw_div(num, den));
}

inline dw_complex dw_cadd(dw_complex a, dw_complex b) { return {dw_add(a.re, b.re), dw_add(a.im, b.im)}; }
inline dw_complex dw_csub(dw_complex a, dw_complex b) { return {dw_sub(a.re, b.re), dw_sub(a.im, b.im)}; }
inline dw_complex dw_cneg(dw_complex a) { return {dw_neg(a.re), dw_neg(a.im)}; }
inline dw_complex dw_cmul(dw_complex a, dw_complex b)
{
   return {dw_sub(dw_mul(a.re, b.re), dw_mul(a.im, b.im)), dw_add(dw_mul(a.re, b.im), dw_mul(a.im, b.re))};
}
inline dw_complex dw_creal(dw_complex a, dw64 x) { return {dw_mul(a.re, x), dw_mul(a.im, x)}; }
// a / b. The divisor is scaled by a power of two, exactly, so that its larger part is in [0.5, 1): the square of a divisor below 1e-162
// (or above 1e154) is outside the range of a double, and the quotient is nevertheless representable. The quotient is scaled back at the end.
inline dw64 dw_ldexp(dw64 a, int e) { return {std::ldexp(a.hi, e), std::ldexp(a.lo, e)}; }
inline dw_complex dw_cdiv(dw_complex a, dw_complex b)
{
   const double m = (std::max)(std::fabs(b.re.hi), std::fabs(b.im.hi));
   int e = 0;
   if (m > 0.0 && std::isfinite(m))
   {
      std::frexp(m, &e);
   }
   const dw64 br = dw_ldexp(b.re, -e), bi = dw_ldexp(b.im, -e);
   const dw64 den = dw_add(dw_mul(br, br), dw_mul(bi, bi));
   const dw_complex num = dw_cmul(a, dw_complex{br, dw_neg(bi)});
   return {dw_ldexp(dw_div(num.re, den), -e), dw_ldexp(dw_div(num.im, den), -e)};
}
inline double dw_cabs(dw_complex a) { return std::hypot(a.re.hi, a.im.hi); }
inline dw_complex dw_cfrom(std::complex<double> x) { return {{x.real(), 0.0}, {x.imag(), 0.0}}; }

inline bool dw_cfinite(dw_complex a)
{
   return std::isfinite(a.re.hi) && std::isfinite(a.im.hi) && std::isfinite(a.re.lo) && std::isfinite(a.im.lo);
}

// log(w) = log(abs(w)) + i arg(w), with log(abs(w)) = log(abs(w)^2) / 2; for abs(w) above 1e150 or below 1e-150 (where abs(w)^2 would
// leave the range) w is first scaled by a power of two.
inline dw_complex dw_clog(dw_complex w)
{
   const double big = std::fmax(std::fabs(w.re.hi), std::fabs(w.im.hi));
   dw_complex s = w;
   double shift = 0.0;
   if (big > 1e150 || (big < 1e-150 && big > 0.0))
   {
      int e = 0;
      std::frexp(big, &e);
      s = {{std::ldexp(w.re.hi, -e), std::ldexp(w.re.lo, -e)}, {std::ldexp(w.im.hi, -e), std::ldexp(w.im.lo, -e)}};
      shift = static_cast<double>(e);
   }
   if (big == 0.0)
   {
      return {{-std::numeric_limits<double>::infinity(), 0.0}, dw_atan2(w.im, w.re)};
   }
   const dw64 r2 = dw_add(dw_mul(s.re, s.re), dw_mul(s.im, s.im));
   dw64 re = dw_mul_d(dw_log(r2), 0.5);
   if (shift != 0.0)
   {
      re = dw_add(re, dw_mul_d(dw_ln2, shift));
   }
   return {re, dw_atan2(w.im, w.re)};
}

inline dw_complex dw_cexp(dw_complex z)
{
   const dw64 e = dw_exp(z.re);
   dw64 sn, cs;
   dw_sincos(z.im, sn, cs);
   return {dw_mul(e, cs), dw_mul(e, sn)};
}

} BOOST_MATH_NAMESPACE_END

#endif
