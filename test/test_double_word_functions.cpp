//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <type_traits>
#include <boost/math/tools/double_word_functions.hpp>

using namespace boost::math::detail;

#include "double_word_functions_data.ipp"

namespace {

const double inf = std::numeric_limits<double>::infinity();
const double nan = std::numeric_limits<double>::quiet_NaN();

dw64 make(double hi, double lo) { return dw64{hi, lo}; }

// |a - b| as a double, where a and b are double-word numbers: the difference of the two high words plus the difference of the low words
// is exact enough (the numbers are close).
double diff(dw64 a, dw64 b) { return std::fabs((a.hi - b.hi) + (a.lo - b.lo)); }

double relative(dw64 a, dw64 b) { return diff(a, b) / std::fabs(b.hi); }

// The largest errors that the tables show (relative, except sincos and atan2, which are absolute), written to the output so that the figures of the header can be checked.
double worst_exp = 0, worst_exp_subnormal = 0, worst_log = 0, worst_log_extreme = 0, worst_sincos = 0, worst_atan2 = 0, worst_clog = 0, worst_cexp = 0;

void test_exp()
{
   for (const auto& r : dw_exp_data)
   {
      const dw64 v = dw_exp(make(r[0], r[1]));
      const double e = relative(v, make(r[2], r[3]));
      worst_exp = (std::max)(worst_exp, e);
      CHECK_LE(e, 2.5e-29);
   }
   for (const auto& r : dw_exp_subnormal_data)
   {
      const dw64 v = dw_exp(make(r[0], r[1]));
      const double e = relative(v, make(r[2], r[3]));
      worst_exp_subnormal = (std::max)(worst_exp_subnormal, e);
      CHECK_LE(e, 1e-12 + 4e-324 / std::fabs(r[2]));
   }
}

void test_exp_special_values()
{
   const dw64 one = dw_exp(make(0.0, 0.0));
   CHECK_EQUAL(one.hi, 1.0);
   CHECK_EQUAL(one.lo, 0.0);
   CHECK_NAN(dw_exp(make(nan, 0.0)).hi);
   CHECK_EQUAL(dw_exp(make(inf, 0.0)).hi, inf);
   CHECK_EQUAL(dw_exp(make(-inf, 0.0)).hi, 0.0);
   CHECK_EQUAL(dw_exp(make(710.0, 0.0)).hi, inf);
   CHECK_EQUAL(dw_exp(make(1e300, 0.0)).hi, inf);
   CHECK_EQUAL(dw_exp(make(-746.0, 0.0)).hi, 0.0);
   CHECK_EQUAL(dw_exp(make(-1e300, 0.0)).hi, 0.0);
   // the largest argument whose result is finite, and the smallest whose result is a subnormal number
   const dw64 big = dw_exp(make(709.78, 0.0));
   CHECK_TRUE(std::isfinite(big.hi) && big.hi > 1e308);
   const dw64 tiny = dw_exp(make(-744.0, 0.0));
   CHECK_TRUE(tiny.hi > 0.0 && tiny.hi < DBL_MIN);
   // exp of a small argument is 1 + x, to the double-word precision
   const dw64 s = dw_exp(make(1e-300, 0.0));
   CHECK_EQUAL(s.hi, 1.0);
   CHECK_LE(std::fabs(s.lo - 1e-300), 1e-300 * 1e-15);
}

void test_log()
{
   for (const auto& r : dw_log_data)
   {
      const dw64 v = dw_log(make(r[0], r[1]));
      const double e = diff(v, make(r[2], r[3])) / (std::max)(std::fabs(r[2]), 1e-300);
      worst_log = (std::max)(worst_log, e);
      CHECK_LE(e, 7e-30);
   }
   for (const auto& r : dw_log_extreme_data)
   {
      const dw64 v = dw_log(make(r[0], r[1]));
      const double e = relative(v, make(r[2], r[3]));
      worst_log_extreme = (std::max)(worst_log_extreme, e);
      CHECK_LE(e, 3e-32);
   }
}

void test_log_special_values()
{
   CHECK_NAN(dw_log(make(nan, 0.0)).hi);
   CHECK_NAN(dw_log(make(-1.0, 0.0)).hi);
   CHECK_NAN(dw_log(make(-0.0 - 1e-300, 0.0)).hi);
   CHECK_EQUAL(dw_log(make(0.0, 0.0)).hi, -inf);
   CHECK_EQUAL(dw_log(make(-0.0, 0.0)).hi, -inf);
   CHECK_EQUAL(dw_log(make(inf, 0.0)).hi, inf);
   const dw64 one = dw_log(make(1.0, 0.0));
   CHECK_EQUAL(one.hi, 0.0);
   CHECK_EQUAL(one.lo, 0.0);
   // the smallest subnormal number, the smallest normal one and the largest double
   CHECK_LE(std::fabs(dw_log(make(5e-324, 0.0)).hi + 744.4400719213812), 1e-12);
   CHECK_LE(std::fabs(dw_log(make(DBL_MIN, 0.0)).hi + 708.3964185322641), 1e-12);
   CHECK_LE(std::fabs(dw_log(make(DBL_MAX, 0.0)).hi - 709.782712893384), 1e-12);
}

void test_sincos()
{
   for (const auto& r : dw_sincos_data)
   {
      dw64 sn, cs;
      dw_sincos(make(r[0], r[1]), sn, cs);
      const double e = (std::max)(diff(sn, make(r[2], r[3])), diff(cs, make(r[4], r[5])));
      worst_sincos = (std::max)(worst_sincos, e);
      CHECK_LE(e, 5e-29);
   }
}

void test_sincos_special_values()
{
   dw64 sn, cs;
   dw_sincos(make(0.0, 0.0), sn, cs);
   CHECK_EQUAL(sn.hi, 0.0);
   CHECK_EQUAL(cs.hi, 1.0);
   CHECK_EQUAL(cs.lo, 0.0);
   dw_sincos(make(-0.0, 0.0), sn, cs);
   CHECK_EQUAL(cs.hi, 1.0);
   for (double bad : {nan, inf, -inf, 1e16, -1e300})
   {
      dw_sincos(make(bad, 0.0), sn, cs);
      CHECK_NAN(sn.hi);
      CHECK_NAN(cs.hi);
   }
   // the identity sin^2 + cos^2 = 1 at the largest argument that is reduced
   dw_sincos(make(9.9e14, 0.0), sn, cs);
   const dw64 one = dw_add(dw_mul(sn, sn), dw_mul(cs, cs));
   CHECK_LE(std::fabs(one.hi - 1.0 + one.lo), 1e-27);
   // the smallest subnormal number
   dw_sincos(make(5e-324, 0.0), sn, cs);
   CHECK_EQUAL(sn.hi, 5e-324);
   CHECK_EQUAL(cs.hi, 1.0);
}

void test_atan2()
{
   for (const auto& r : dw_atan2_data)
   {
      const dw64 v = dw_atan2(make(r[0], r[1]), make(r[2], r[3]));
      const double e = diff(v, make(r[4], r[5]));
      worst_atan2 = (std::max)(worst_atan2, e);
      CHECK_LE(e, 3e-31);
   }
}

void test_atan2_special_values()
{
   CHECK_EQUAL(dw_atan2(make(0.0, 0.0), make(0.0, 0.0)).hi, 0.0);
   CHECK_EQUAL(dw_atan2(make(0.0, 0.0), make(1.0, 0.0)).hi, 0.0);
   const dw64 pi = dw_atan2(make(0.0, 0.0), make(-1.0, 0.0));
   CHECK_LE(std::fabs(pi.hi - 3.141592653589793), 1e-15);
   CHECK_LE(std::fabs(pi.lo - 1.2246467991473532e-16), 1e-30);
   const dw64 half_pi = dw_atan2(make(1.0, 0.0), make(0.0, 0.0));
   CHECK_LE(std::fabs(half_pi.hi - 1.5707963267948966), 1e-15);
   CHECK_LE(std::fabs(half_pi.lo - 6.123233995736766e-17), 1e-31);
   CHECK_EQUAL(dw_atan2(make(inf, 0.0), make(1.0, 0.0)).hi, std::atan2(inf, 1.0));
   CHECK_EQUAL(dw_atan2(make(1.0, 0.0), make(-inf, 0.0)).hi, std::atan2(1.0, -inf));
   CHECK_NAN(dw_atan2(make(nan, 0.0), make(1.0, 0.0)).hi);
   CHECK_NAN(dw_atan2(make(1.0, 0.0), make(nan, 0.0)).hi);
   // two subnormal numbers: the angle is the one of their ratio
   const dw64 q = dw_atan2(make(5e-324, 0.0), make(5e-324, 0.0));
   CHECK_LE(std::fabs(q.hi - 0.7853981633974483), 1e-15);
}

dw_complex cmake(double a, double b) { return dw_cfrom(std::complex<double>(a, b)); }

void test_complex()
{
   for (const auto& r : dw_clog_data)
   {
      const dw_complex v = dw_clog(cmake(r[0], r[1]));
      const double e = (std::max)(diff(v.re, make(r[2], r[3])) / (std::max)(std::fabs(r[2]), 1.0), diff(v.im, make(r[4], r[5])));
      worst_clog = (std::max)(worst_clog, e);
      CHECK_LE(e, 3e-31);
   }
   for (const auto& r : dw_cexp_data)
   {
      const dw_complex v = dw_cexp(cmake(r[0], r[1]));
      const double e = (std::max)(diff(v.re, make(r[2], r[3])), diff(v.im, make(r[4], r[5]))) / (std::max)(std::hypot(r[2], r[4]), 1e-300);
      worst_cexp = (std::max)(worst_cexp, e);
      CHECK_LE(e, 4e-31);
   }
}

void test_complex_special_values()
{
   const dw_complex z = dw_clog(cmake(0.0, 0.0));
   CHECK_EQUAL(z.re.hi, -inf);
   CHECK_EQUAL(z.im.hi, 0.0);
   // abs(w) above 1e150 and below 1e-150 are scaled, so that the square does not leave the range
   const dw_complex big = dw_clog(cmake(1e200, 1e200));
   CHECK_LE(std::fabs(big.re.hi - (460.51701859880916 + 0.34657359027997264)), 1e-12);
   const dw_complex small = dw_clog(cmake(1e-200, 0.0));
   CHECK_LE(std::fabs(small.re.hi + 460.51701859880916), 1e-12);
   CHECK_TRUE(dw_cfinite(big) && dw_cfinite(small));
   // not checked: the exponential beyond the range and the quotient by zero are not finite, and dw_cfinite says so
   CHECK_TRUE(!dw_cfinite(dw_cexp(cmake(1000.0, 0.0))));
   CHECK_TRUE(!dw_cfinite(dw_cdiv(cmake(1.0, 0.0), cmake(0.0, 0.0))));
   CHECK_TRUE(!dw_cfinite(dw_clog(cmake(nan, 0.0))));
   const dw_complex product = dw_cmul(cmake(1.0, 2.0), cmake(3.0, -1.0));
   CHECK_EQUAL(product.re.hi, 5.0);
   CHECK_EQUAL(product.im.hi, 5.0);
   const dw_complex quotient = dw_cdiv(product, cmake(3.0, -1.0));
   CHECK_LE(std::fabs(quotient.re.hi - 1.0) + std::fabs(quotient.im.hi - 2.0), 1e-15);
   CHECK_EQUAL(dw_cabs(cmake(3.0, 4.0)), 5.0);
}

// a / b for a divisor whose square is below the smallest normal number or above the largest number, where the quotient is representable:
// the quotient times the divisor has to give the dividend back
void test_complex_division_range()
{
   const dw_complex a = cmake(1.0, 0.0), c = cmake(0.75, -0.5);
   // up to 1e250: for a divisor of 1e300 the quotient of 1 is 1e-300, and its low word is subnormal, with too few digits for the check
   const double bs[] = {1e-100, 1e-161, 1e-170, 1e-200, 1e-300, 1e150, 1e160, 1e200, 1e250};
   for (double b : bs)
   {
      for (const dw_complex& x : {a, c})
      {
         for (const dw_complex& d : {cmake(b, 0.0), cmake(0.0, b), cmake(b, 0.5 * b), cmake(-0.25 * b, b)})
         {
            const dw_complex q = dw_cdiv(x, d);
            CHECK_TRUE(dw_cfinite(q));
            const dw_complex back = dw_cmul(q, d);
            const double scale = std::hypot(x.re.hi, x.im.hi);
            CHECK_LE(std::fabs((back.re.hi - x.re.hi) + (back.re.lo - x.re.lo)) / scale, 1e-30);
            CHECK_LE(std::fabs((back.im.hi - x.im.hi) + (back.im.lo - x.im.lo)) / scale, 1e-30);
         }
      }
   }
}

void test_types_are_plain()
{
   static_assert(std::is_aggregate<dw64>::value, "the double-word number is a plain aggregate");
   static_assert(std::is_aggregate<dw_complex>::value, "the complex double-word number is a plain aggregate");
   static_assert(std::is_trivially_copyable<dw64>::value, "no checks, no state in the type");
}

} // namespace

int main()
{
   test_types_are_plain();
   test_exp();
   test_exp_special_values();
   test_log();
   test_log_special_values();
   test_sincos();
   test_sincos_special_values();
   test_atan2();
   test_atan2_special_values();
   test_complex();
   test_complex_special_values();
   test_complex_division_range();
   std::cout << "WORST exp " << worst_exp << " exp_subnormal " << worst_exp_subnormal << " log " << worst_log << " log_extreme " << worst_log_extreme << " sincos " << worst_sincos
             << " atan2 " << worst_atan2 << " clog " << worst_clog << " cexp " << worst_cexp << "\n";
   return boost::math::test::report_errors();
}
