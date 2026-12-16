//  (C) Copyright Matt Borland 2026.
//  (C) Copyright Ralf Gommers 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <boost/math/distributions/inverse_gaussian.hpp>
#include <boost/math/tools/roots.hpp>
#include "math_unit_test.hpp"

#include <cfenv>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <utility>

#pragma STDC FENV_ACCESS ON

template <class T>
int frexp_exponent(T x)
{
   int exponent = 0;
   std::frexp(x, &exponent);
   return exponent;
}

template <class T>
void test_ratio_exponent()
{
   using boost::math::tools::detail::bracket_root_ratio_exponent;

   const T huge = (std::numeric_limits<T>::max)();
   const int huge_exponent = frexp_exponent(huge);

   // Ordinary ratios stay on the historical frexp(numerator / denominator) result.
   int ordinary = 0;
   std::frexp(T(3) / T(7), &ordinary);
   if (ordinary < 0)
      ordinary = -ordinary;
   CHECK_EQUAL(bracket_root_ratio_exponent(T(3), T(7)), ordinary);
   CHECK_EQUAL(bracket_root_ratio_exponent(T(-3), T(7)), ordinary);
   CHECK_EQUAL(bracket_root_ratio_exponent(T(3), T(-7)), ordinary);
   CHECK_EQUAL(bracket_root_ratio_exponent(T(-3), T(-7)), ordinary);

   // Identical finite endpoints. The ratio is 1, and frexp(1) has exponent 1.
   CHECK_EQUAL(bracket_root_ratio_exponent(huge, huge), frexp_exponent(T(1)));

   // |huge / 0.25| overflows and |0.25 / huge| underflows. 0.25 is 2^-2.
   // frexp's fraction lies in [0.5, 1), so the exponent of a quotient and the
   // exponent of its reciprocal differ by one: huge/0.25 is two above the
   // exponent of huge, and 0.25/huge is one above it.
   CHECK_EQUAL(bracket_root_ratio_exponent(huge, T(0.25)), huge_exponent + 2);
   CHECK_EQUAL(bracket_root_ratio_exponent(T(0.25), huge), huge_exponent + 1);
   CHECK_EQUAL(bracket_root_ratio_exponent(-huge, T(-0.25)), huge_exponent + 2);
   CHECK_EQUAL(bracket_root_ratio_exponent(huge, T(-0.25)), huge_exponent + 2);

   // Powers that stay inside the exponent range must match frexp of the quotient.
   for (int i = -20; i <= 20; ++i)
   {
      for (int j = -20; j <= 20; ++j)
      {
         const T numerator = std::ldexp(T(1.25), i);
         const T denominator = std::ldexp(T(0.75), j);
         int expected = 0;
         std::frexp(numerator / denominator, &expected);
         if (expected < 0)
            expected = -expected;
         CHECK_EQUAL(bracket_root_ratio_exponent(numerator, denominator), expected);
         CHECK_EQUAL(bracket_root_ratio_exponent(-numerator, denominator), expected);
      }
   }

   CHECK_EQUAL(bracket_root_ratio_exponent(T(0), T(1)), 0);
   CHECK_EQUAL(bracket_root_ratio_exponent(T(1), T(0)), 0);
   CHECK_EQUAL(bracket_root_ratio_exponent(T(-0.0), huge), 0);
   if (std::numeric_limits<T>::has_infinity)
   {
      const T inf = std::numeric_limits<T>::infinity();
      CHECK_EQUAL(bracket_root_ratio_exponent(inf, T(1)), 0);
      CHECK_EQUAL(bracket_root_ratio_exponent(T(1), inf), 0);
      CHECK_EQUAL(bracket_root_ratio_exponent(-inf, huge), 0);
   }
   if (std::numeric_limits<T>::has_quiet_NaN)
   {
      const T nan = std::numeric_limits<T>::quiet_NaN();
      CHECK_EQUAL(bracket_root_ratio_exponent(nan, T(1)), 0);
      CHECK_EQUAL(bracket_root_ratio_exponent(huge, nan), 0);
   }
}

void check_no_fp_exceptions()
{
   const int exceptions = std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW | FE_UNDERFLOW);
   CHECK_EQUAL(exceptions, 0);
}

// Brackets the root of f from guess within [min, max], heading towards the
// root. The returned delta must move guess to the midpoint of the refined
// bracket, which a cancelled sum of recursive corrections used to miss.
template <class T, class F>
void check_bracketing(F f, T root, T guess, T min, T max)
{
   using boost::math::tools::detail::bracket_root_towards_max;
   using boost::math::tools::detail::bracket_root_towards_min;

   const T f0 {f(guess).first};
   std::uintmax_t count {100};
   std::feclearexcept(FE_ALL_EXCEPT);
   const T delta {guess < root ? bracket_root_towards_max(f, guess, f0, min, max, count)
                               : bracket_root_towards_min(f, guess, f0, min, max, count)};
   check_no_fp_exceptions();
   CHECK_TRUE(min <= root && root <= max);
   CHECK_TRUE(count > 0);

   const T next {guess - delta};
   CHECK_TRUE(min < next && next < max);
   CHECK_MOLLIFIED_CLOSE(T((min + max) / 2), next, T(4 * std::numeric_limits<T>::epsilon()));
}

template <class T>
void test_bracketing()
{
   const T huge {(std::numeric_limits<T>::max)()};

   // Reflection exercises both directions with positive and negative bounds.
   for (T sign : {T(1), T(-1)})
   {
      const T root {sign * T(0.75)};
      auto f = [root](T x) { return std::make_pair(x - root, T(1)); };

      // A zero lower bound used to divide by zero. On musl, frexp(infinity)
      // then left its exponent uninitialized.
      check_bracketing(f, root, sign, sign > 0 ? T(0) : T(-2), sign > 0 ? T(2) : T(0));

      // Both endpoints that enter the ratio are finite, but max/guess overflows
      // (and guess/min underflows after reflection). Do not form that ratio.
      const T lower {sign > 0 ? T(0) : T(-huge)};
      const T upper {sign > 0 ? huge : T(0)};
      check_bracketing(f, root, T(sign * T(0.25)), lower, upper);

      // A tiny guess far below a huge bound takes a huge first multiplier and
      // then recurses, so the returned delta must come from the final bounds.
      const T tiny {std::ldexp(T(1), std::numeric_limits<T>::min_exponent + 21)};
      check_bracketing(f, root, T(sign * tiny), lower, upper);
   }
}

void test_inverse_gaussian_quantiles()
{
   using namespace boost::math;
   using policy = policies::policy<policies::promote_float<false>, policies::promote_double<false>>;
   const double tol = 100 * (std::numeric_limits<double>::epsilon)();
   for (double mu : {0.5, 0.6, 1.0, 3.0})
   {
      const inverse_gaussian_distribution<double, policy> dist(mu, 1.0);
      for (double p : {0.001, 0.1, 0.5, 0.9, 0.999})
      {
         const double x = quantile(dist, p);
         CHECK_MOLLIFIED_CLOSE(p, cdf(dist, x), tol);
         const double y = quantile(complement(dist, p));
         CHECK_MOLLIFIED_CLOSE(p, cdf(complement(dist, y)), tol);
      }
   }
   // Wald median, independently computed with mpmath at 80 decimal digits.
   const inverse_gaussian_distribution<double, policy> wald(1.0, 1.0);
   CHECK_ULP_CLOSE(0.6758413056952391, quantile(wald, 0.5), 4);
}

int main()
{
   test_ratio_exponent<float>();
   test_ratio_exponent<double>();
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
   test_ratio_exponent<long double>();
#endif
   test_bracketing<float>();
   test_bracketing<double>();
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
   test_bracketing<long double>();
#endif
   test_inverse_gaussian_quantiles();
   return boost::math::test::report_errors();
}
