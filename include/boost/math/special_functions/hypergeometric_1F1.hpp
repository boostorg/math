///////////////////////////////////////////////////////////////////////////////
//  Copyright 2014 Anton Bikineev
//  Copyright 2014 Christopher Kormanyos
//  Copyright 2014 John Maddock
//  Copyright 2014 Paul Bristow
//  Distributed under the Boost
//  Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_HYPERGEOMETRIC_1F1_HPP
#define BOOST_MATH_HYPERGEOMETRIC_1F1_HPP

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/sin_pi.hpp>
#include <boost/math/special_functions/pow1p.hpp>
#include <boost/math/special_functions/detail/hypergeometric_series.hpp>
#include <boost/math/special_functions/detail/hypergeometric_asym.hpp>
#include <boost/math/special_functions/detail/hypergeometric_rational.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_recurrence.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_by_ratios.hpp>
#include <boost/math/special_functions/detail/hypergeometric_pade.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_bessel.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_airy.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_scaled_series.hpp>
#include <boost/math/special_functions/detail/hypergeometric_pFq_checked_series.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_addition_theorems_on_z.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_large_abz.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_small_a_negative_b_by_ratio.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_negative_b_regions.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

   // check when 1F1 series can't decay to polynom
   template <class T>
   inline bool check_hypergeometric_1F1_parameters(const T& a, const T& b)
   {
      BOOST_MATH_STD_USING

         if ((b <= 0) && (b == floor(b)))
         {
            if ((a >= 0) || (a < b) || (a != floor(a)))
               return false;
         }

      return true;
   }

   template <class T, class Policy>
   T hypergeometric_1F1_divergent_fallback(const T& a, const T& b, const T& z, const Policy& pol, long long& log_scaling)
   {
      BOOST_MATH_STD_USING
      const char* function = "hypergeometric_1F1_divergent_fallback<%1%>(%1%,%1%,%1%)";
      //
      // We get here if either:
      // 1) We decide up front that Tricomi's method won't work, or:
      // 2) We've called Tricomi's method and it's failed.
      //
      // For large -a everything below needs at least -a steps, or a series that cancels like exp(2 sqrt(-az)).
      // Nor do the recurrences below reach z - b or -a beyond the iteration limit, where only that series is left.
      // The Airy-type expansion covers both up to the turning point in b at b^2 = -4az, the second only to the
      // accuracy of its truncation: wider types are better off with the series while it works.
      const T limit = static_cast<T>(policies::get_max_series_iterations<Policy>());
      if ((z > 0) && (b * b < -4 * a * z) && (hypergeometric_1F1_is_large_negative_a(a, b, pol) ? (-a * z > 5000)
         : (a < -100) && (fabs(b) < limit) && ((z - b + 100 >= limit) || (100 - a >= limit)) && (policies::digits<T, Policy>() <= 64)))
         return hypergeometric_1F1_large_negative_a(a, b, z, pol, log_scaling);
      if (b > 0)
      {
         // Commented out since recurrence seems to always be better?
#if 0
         if ((z < b) && (a > -50))
            // Might as well use a recurrence in preference to z-recurrence:
            return hypergeometric_1F1_backward_recurrence_for_negative_a(a, b, z, pol, function, log_scaling);
         T z_limit = fabs((2 * a - b) / (sqrt(fabs(a))));
         int k = 1 + itrunc(z - z_limit);
         // If k is too large we destroy all the digits in the result:
         T convergence_at_50 = (b - a + 50) * k / (z * 50);
         if ((k > 0) && (k < 50) && (fabs(convergence_at_50) < 1) && (z > z_limit))
         {
            return BOOST_MATH_NAMESPACE::detail::hypergeometric_1f1_recurrence_on_z_minus_zero(a, b, T(z - k), k, pol, log_scaling);
         }
#endif
         if (z < b)
            return hypergeometric_1F1_backward_recurrence_for_negative_a(a, b, z, pol, function, log_scaling);
         else
            return hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, pol, function, log_scaling);
      }
      else  // b < 0
      {
         if (a < 0)
         {
            if ((b < a) && (z < -b / 4))
               // Defensive programming: it is *almost* certain that we can never get here, proving that is hard though...
               return hypergeometric_1F1_from_function_ratio_negative_ab(a, b, z, pol, log_scaling);  // LCOV_EXCL_LINE
            else
            {
               //
               // Solve (a+n)z/((b+n)n) == 1 for n, the number of iterations till the series starts to converge.
               // If this is well away from the origin then it's probably better to use the series to evaluate this.
               // Note that if sqr is negative then we have no solution, so assign an arbitrarily large value to the
               // number of iterations.
               //
               bool can_use_recursion = (z - b + 100 < BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>()) && (100 - a < BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>());
               T sqr = 4 * a * z + b * b - 2 * b * z + z * z;
               T iterations_to_convergence = sqr > 0 ? T(0.5f * (-sqrt(sqr) - b + z)) : T(-a - b);
               if(can_use_recursion && ((std::max)(a, b) + iterations_to_convergence > -300))
                  return hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, pol, function, log_scaling);
               //
               // When a < b and if we fall through to the series, then we get divergent behaviour when b crosses the origin
               // so ideally we would pick another method.  Otherwise the terms immediately after b crosses the origin may
               // suffer catastrophic cancellation....
               //
               if((a < b) && can_use_recursion)
                  return hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, pol, function, log_scaling);
            }
         }
         else
         {
            //
            // Start by getting the domain of the recurrence relations, we get either:
            //   -1     Backwards recursion is stable and the CF will converge to double precision.
            //   +1     Forwards recursion is stable and the CF will converge to double precision.
            //    0     No man's land, we're not far enough away from the crossover point to get double precision from either CF.
            //
            // At higher than double precision we need to be further away from the crossover location to
            // get full converge, but it's not clear how much further - indeed at quad precision it's
            // basically impossible to ever get forwards iteration to work.  Backwards seems to work
            // OK as long as a > 1 whatever the precision though.
            //
            int domain = hypergeometric_1F1_negative_b_recurrence_region(a, b, z);
            if ((domain < 0) && (a > 1))
               return hypergeometric_1F1_from_function_ratio_negative_b(a, b, z, pol, log_scaling);
            else if (domain > 0)
            {
               if (BOOST_MATH_NAMESPACE::policies::digits<T, Policy>() <= 64)
                  return hypergeometric_1F1_from_function_ratio_negative_b_forwards(a, b, z, pol, log_scaling);
               // LCOV_EXCL_START, what follows is multiprecision only
#ifndef BOOST_MATH_NO_EXCEPTIONS
               try
#endif
               {
                  return hypergeometric_1F1_checked_series_impl(a, b, z, pol, log_scaling);
               }
#ifndef BOOST_MATH_NO_EXCEPTIONS
               catch (const evaluation_error&)
               {
                  //
                  // The series failed, try the recursions instead and hope we get at least double precision:
                  //
                  return hypergeometric_1F1_from_function_ratio_negative_b_forwards(a, b, z, pol, log_scaling);
               }
#endif
               // LCOV_EXCL_STOP
            }
            //
            // We could fall back to Tricomi's approximation if we're in the transition zone
            // between the above two regions.  However, I've been unable to find any examples
            // where this is better than the series, and there are many cases where it leads to
            // quite grievous errors.
            /*
            else if (allow_tricomi)
            {
               T aa = a < 1 ? T(1) : a;
               if (z < fabs((2 * aa - b) / (sqrt(fabs(aa * b)))))
                  return hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, pol, log_scaling);
            }
            */
         }
      }

      // If we get here, then we've run out of methods to try, use the checked series which will
      // raise an error if the result is garbage:
      return hypergeometric_1F1_checked_series_impl(a, b, z, pol, log_scaling);
   }

#if 0
   // Archived, not used, see comments at call site.
   template <class T>
   bool is_convergent_negative_z_series(const T& a, const T& b, const T& z, const T& b_minus_a)
   {
      BOOST_MATH_STD_USING
      //
      // Filter out some cases we don't want first:
      //
      if((b_minus_a > 0) && (b > 0))
      {
         if (a < 0)
            return false;
      }
      //
      // Generic check: we have small initial divergence and are convergent after 10 terms:
      //
      if ((fabs(z * a / b) < 2) && (fabs(z * (a + 10) / ((b + 10) * 10)) < 1))
      {
         // Double check for divergence when we cross the origin on a and b:
         if (a < 0)
         {
            T n = 3 - floor(a);
            if (fabs((a + n) * z / ((b + n) * n)) < 1)
            {
               if (b < 0)
               {
                  T m = 3 - floor(b);
                  if (fabs((a + m) * z / ((b + m) * m)) < 1)
                     return true;
               }
               else
                  return true;
            }
         }
         else if (b < 0)
         {
            T n = 3 - floor(b);
            if (fabs((a + n) * z / ((b + n) * n)) < 1)
               return true;
         }
      }
      if ((b > 0) && (a < 0))
      {
         //
         // For a and z both negative, we're OK with some initial divergence as long as
         // it occurs before we hit the origin, as to start with all the terms have the
         // same sign.
         //
         // https://www.wolframalpha.com/input/?i=solve+(a%2Bn)z+%2F+((b%2Bn)n)+%3D%3D+1+for+n
         //
         T sqr = 4 * a * z + b * b - 2 * b * z + z * z;
         T iterations_to_convergence = sqr > 0 ? T(0.5f * (-sqrt(sqr) - b + z)) : T(-a + b);
         if (iterations_to_convergence < 0)
            iterations_to_convergence = 0.5f * (sqrt(sqr) - b + z);
         if (a + iterations_to_convergence < -50)
         {
            // Need to check for divergence when we cross the origin on a:
            if (a > -1)
               return true;
            T n = 300 - floor(a);
            if(fabs((a + n) * z / ((b + n) * n)) < 1)
               return true;
         }
      }
      return false;
   }
#endif
   template <class T>
   inline T cyl_bessel_i_shrinkage_rate(const T& z)
   {
      // Approximately the ratio I_10.5(z/2) / I_9.5(z/2), this gives us an idea of how quickly
      // the Bessel terms in A&S 13.6.4 are converging:
      if (z < -160)
         return 1;
      if (z < -40)
         return 0.75f;
      if (z < -20)
         return 0.5f;
      if (z < -7)
         return 0.25f;
      if (z < -2)
         return 0.1f;
      return 0.05f;
   }

   template <class T>
   inline bool hypergeometric_1F1_is_13_3_6_region(const T& a, const T& b, const T& z)
   {
      BOOST_MATH_STD_USING
      if(fabs(a) == 0.5)
         return false;
      if ((z < 0) && (fabs(10 * a / b) < 1) && (fabs(a) < 50))
      {
         T shrinkage = cyl_bessel_i_shrinkage_rate(z);
         // We want the first term not too divergent, and convergence by term 10:
         if ((fabs((2 * a - 1) * (2 * a - b) / b) < 2) && (fabs(shrinkage * (2 * a + 9) * (2 * a - b + 10) / (10 * (b + 10))) < 0.75))
            return true;
      }
      return false;
   }

   //
   // For negative integers a >= b, M_n = 1F1(-n, b, z) terminates.  With t = z / b, p = -t / (1 - t) and falling
   // factorials (n)_k,
   //
   //   M_n ~ (1 - t)^n (1 - (n)_2 p^2 / (2b) + ((n)_4 p^4 / 8 + 2 (n)_3 p^3 / 3 + (n)_2 p^2 / 2) / b^2),
   //
   // used where the 1 / b^3 term is below the condition number of M_n, about 2 n |p|.  Otherwise the terms are summed
   // for z > 0, where they are all positive, or (b + n) M_{n+1} = (b + 2n - z) M_n - n M_{n-1} is used: for t < 1/2 on
   // M_n / (1 - t)^n - 1, as rounding 1 - t costs more than the conditioning allows.  Returns false where the
   // recurrence is unstable.
   //
   template <class T, class Policy>
   bool hypergeometric_1F1_negative_integer_b(const T& a, const T& b, const T& z, const Policy& pol, const char* function, long long& log_scaling, T& result)
   {
      BOOST_MATH_STD_USING
      const T n = -a;
      const T t = z / b;
      const T p = -t / (1 - t);
      const T u = n * fabs(p);
      const T third_order = u * u * (T(1) / 2 + u * (2 + u * (T(3) / 2 + u * (T(1) / 3 + u / 48)))) / fabs(b * b * b);
      // (1 - t)^n, from a positive base so that it can be differentiated, and through log_scaling when out of range:
      const auto power = [&]()
      {
         const T x = (t > 1) ? T(t - 2) : T(-t);
         const T sign = ((t > 1) && (fmod(n, T(2)) != 0)) ? -1 : 1;
         const T log_power = (x == -1) ? T(0) : T(n * log1p(x, pol));
         if (fabs(log_power) < tools::log_max_value<T>() - 40)
            return T(sign * pow1p(x, n, pol));
         const long long scale = lltrunc(log_power, pol);
         log_scaling += scale;
         return T(sign * exp(log_power - scale));
      };
      // value * 2^exponent, through log_scaling when out of range:
      long long exponent = 0;
      const auto scaled = [&](const T& value)
      {
         const long long limit = (std::numeric_limits<int>::max)();
         const T direct = ldexp(value, static_cast<int>((std::max)((std::min)(exponent, limit), -limit)));
         if ((exponent == 0) || ((fabs(direct) > tools::min_value<T>()) && (fabs(direct) < tools::max_value<T>())))
            return direct;
         const T log_factor = exponent * constants::ln_two<T>();
         const long long scale = lltrunc(log_factor, pol);
         log_scaling += scale;
         return T(value * exp(log_factor - scale));
      };
      const T big = tools::root_epsilon<T>() * sqrt(tools::max_value<T>());
      const T max_iterations = static_cast<T>(policies::get_max_series_iterations<Policy>());
      if (third_order < tools::epsilon<T>() * (std::max)(T(1), T(2 * u)) / 4)
      {
         const T n2 = n * (n - 1) * p * p;
         const T n3 = n2 * (n - 2) * p;
         const T n4 = n3 * (n - 3) * p;
         result = power() * (1 + (-n2 / (2 * b) + (n4 / 8 + 2 * n3 / 3 + n2 / 2) / (b * b)));
         return true;
      }
      const auto too_many_terms = [&]()
      {
         result = policies::raise_evaluation_error<T>(function, "Too many terms are required for negative integers a and b, got %1%", std::numeric_limits<T>::quiet_NaN(), pol);
         return true;
      };
      if (z > 0)
      {
         // The ratio of successive terms is positive and decreasing:
         T term = 1;
         result = 1;
         for (T k = 0; k < n; k += 1)
         {
            const T ratio = (k - n) * z / ((b + k) * (k + 1));
            term *= ratio;
            result += term;
            if ((ratio < 0.5f) && (term < result * tools::epsilon<T>() / 4))
               break;
            if (k > max_iterations)
               return too_many_terms();
            if (result > big)
            {
               int e;
               result = frexp(result, &e);
               term = ldexp(term, -e);
               exponent += e;
            }
         }
         result = scaled(result);
         return true;
      }
      const bool has_fallback = floor(float_next(b)) != float_next(b);
      if (n > max_iterations)
         return has_fallback ? false : too_many_terms();
      const T turning_point = (z - b) / 2;
      if ((n > turning_point) && (turning_point > 0) && has_fallback)
      {
         // M_n is the larger solution before the turning point and the smaller after it, by (s + d) / (s - d) per step.
         // Rounding errors grow by the smaller of the two products, estimated by the midpoint rule:
         const auto growth = [&](const T& from, const T& to)
         {
            T sum = 0;
            for (int i = 0; i < 8; ++i)
            {
               const T k = from + (2 * i + 1) * (to - from) / 16;
               const T d = fabs(b - z + 2 * k);
               const T s = sqrt(d * d - 4 * (b + k) * k);
               sum += log((s + d) / (s - d));
            }
            return T(sum * (to - from) / 8);
         };
         if (!((std::min)(growth(T(0), turning_point), growth(turning_point, n)) < 2))
            return false;
      }
      if (t < 0.5f)
      {
         const T r = 1 - t;
         T previous = 0, current = 0, unit = 1;  // unit is 2^-exponent
         for (T k = 1; k < n; k += 1)
         {
            if (fabs(current) > big)
            {
               int e;
               current = frexp(current, &e);
               previous = ldexp(previous, -e);
               unit = ldexp(unit, -e);
               exponent += e;
            }
            const T next = current + (k / (b + k)) * ((2 * current - previous / r) / r - current - p * p * unit);
            previous = current;
            current = next;
         }
         int e;
         const T mantissa = frexp(power(), &e);
         exponent += e;
         result = scaled(T(mantissa * (unit + current)));
         return true;
      }
      T previous = 1;
      T current = (b - z) / b;
      for (T k = 1; k < n; k += 1)
      {
         if ((fabs(current) > big) || ((current != 0) && (fabs(current) * big < 1)))
         {
            // Rescale by a power of two, which is exact:
            int e;
            current = frexp(current, &e);
            previous = ldexp(previous, -e);
            exponent += e;
         }
         const T next = ((b + 2 * k - z) * current - k * previous) / (b + k);
         previous = current;
         current = next;
      }
      result = scaled(current);
      return true;
   }

   template <class T>
   inline bool hypergeometric_1F1_need_kummer_reflection(const T& a, const T& b, const T& z)
   {
      BOOST_MATH_STD_USING
      //
      // Check to see if we should apply Kummer's relation or not:
      //
      if (z > 0)
         return false;
      if (z < -1)
         return true;
      //
      // When z is small and negative, things get more complex.
      // More often than not we do not need apply Kummer's relation and the
      // series is convergent as is, but we do need to check:
      //
      if (a > 0)
      {
         if (b > 0)
         {
            return true;  // Also when the 10'th term is still divergent (large a): the methods below fail there
         }
         else
         {
            return true;  // Likely to be divergent as b crosses the origin
         }
      }
      else // a < 0
      {
         if (b > 0)
         {
            return false;  // Terms start off all positive and then by the time a crosses the origin we *must* be convergent.
         }
         else
         {
            return true;  // Likely to be divergent as b crosses the origin, but hard to rationalise about!
         }
      }
   }

   //
   // The series in double-word arithmetic: for b < 0, where its terms cancel as b + n passes zero and the other
   // methods are at their weakest. Fails if it cancels beyond what a double word can lose, or is too long.
   //
   template <class T, class Policy>
   bool hypergeometric_1F1_double_word_series(const double_word<T>& a, const T& b, const T& z, const Policy& pol, T& result, long long& log_scaling)
   {
      BOOST_MATH_STD_USING
      const double_word_arithmetic<T> arithmetic;
      const T eps = policies::get_epsilon<T, Policy>(), small = sqrt(tools::min_value<T>());
      double_word<T> term{ T(1), T(0) }, sum = term;
      T abs_sum = 1;
      const bool polynomial = (a.hi < 0) && (a.lo == 0) && (floor(a.hi) == a.hi);
      long long shift = 0;  // sum and term are the true ones times exp(-shift)
      int scaled = 0;  // the true term is term * small^scaled: negligible while scaled, but it may grow again as b + n passes zero
      for (int n = 0; (n < 50000) && (abs_sum <= tools::max_value<T>()); ++n)
      {
         const double_word<T> numerator = arithmetic.multiply(arithmetic.add(a, T(n)), z);
         const double_word<T> denominator = arithmetic.multiply(arithmetic.two_sum(b, T(n)), T(n + 1));
         term = arithmetic.divide(arithmetic.multiply(term, numerator), denominator);
         if (fabs(term.hi) < small)
         {
            if ((n + 1000 < -b) && !polynomial)
            {
               // A long way to go for terms that rarely come back. For a < b or a > 0 the largest of them is at or just past
               // the last b + k < 0, at this one times the product of the ratios in between:
               const T m = floor(-b);
               if (scaled || !((a.hi < b) || (a.hi > 0)) || (b + m == 0))
                  return false;
               T growth = log(fabs(term.hi)) + (a.hi > 0 ? T(BOOST_MATH_NAMESPACE::lgamma(T(a.hi + m + 1), pol) - BOOST_MATH_NAMESPACE::lgamma(T(a.hi + n + 1), pol))
                     : T(BOOST_MATH_NAMESPACE::lgamma(T(-a.hi - n), pol) - BOOST_MATH_NAMESPACE::lgamma(T(-a.hi - m), pol)))
                  - BOOST_MATH_NAMESPACE::lgamma(T(-b - n), pol) + BOOST_MATH_NAMESPACE::lgamma(T(-b - m), pol)
                  + (m - n) * log(fabs(z)) - BOOST_MATH_NAMESPACE::lgamma(T(m + 2), pol) + BOOST_MATH_NAMESPACE::lgamma(T(n + 2), pol);
               // Past it the ratios are below c |z| / j at b + k in (j - 1, j], so the terms grow by less than exp(c |z|):
               growth += fabs(z) * (std::max)(T(1), T((fabs(a.hi) + m + 1) / (m + 2)));
               if (!((growth < log(fabs(sum.hi) * eps) - 3) && (abs_sum * 64 * (n + 1) * eps <= fabs(sum.hi))))
                  return false;
               result = sum.hi;
               log_scaling += shift;
               return true;
            }
            term = arithmetic.multiply(term, T(1 / small));
            ++scaled;
         }
         else if (scaled && (fabs(term.hi) > 1))
         {
            term = arithmetic.multiply(term, small);
            --scaled;
         }
         // Done at the end of a polynomial, or once the terms are negligible and at least halve from here on:
         // their ratio (a + k) z / ((b + k) (k + 1)) is below max(|a + n|, b + n) |z| / ((b + n) (n + 1)) for all k > n > -b.
         if ((numerator.hi == 0) || ((n > -b) && (2 * (std::max)(T(fabs(numerator.hi)), T(fabs(z) * (b + n))) < denominator.hi) && (scaled || (fabs(term.hi) < fabs(sum.hi) * eps / 4))))
         {
            if (!(abs_sum * 64 * (n + 1) * eps <= fabs(sum.hi)))
               return false;
            result = sum.hi;
            log_scaling += shift;
            return true;
         }
         if (!scaled)
         {
            sum = arithmetic.add(sum, term);
            abs_sum += fabs(term.hi);
            if (fabs(sum.hi) * small > 1)
            {
               const long long e = lltrunc(log(fabs(sum.hi)), pol);
               const T factor = exp(T(-e));
               sum = arithmetic.multiply(sum, factor);
               term = arithmetic.multiply(term, factor);
               abs_sum *= factor;
               shift += e;
            }
         }
      }
      return false;
   }

   //
   // a > 1, z > 0 and b < 0 not an integer. By the connection formula (DLMF 13.2.42)
   //
   //    M(a, b, z) = f(a) - g(a),   f(a) = Gamma(a - b + 1) / Gamma(1 - b) U(a, b, z),
   //    g(a) = pi / sin(pi (b - 1)) z^(1 - b) / (B(a, 1 - b) Gamma(2 - b)) M(a - b + 1, 2 - b, z),
   //
   // where all three satisfy the recurrence on a of M. f is its minimal solution upwards: Miller's algorithm, normalised
   // at a0 in (0, 1] by f = M + g, where the series for M cancels little. g has positive arguments throughout.
   //
   template <class T, class Policy>
   bool hypergeometric_1F1_negative_b_connection(const T& a, const T& b, const T& z, const Policy& pol, T& result, long long& log_scaling)
   {
      BOOST_MATH_STD_USING
      const double_word_arithmetic<T> arithmetic;
      const T steps = ceil(a) - 1, a0 = a - steps, extra = ceil(30 * sqrt(a / z) + 150 / z + 50), large = 1 / sqrt(tools::min_value<T>());
      const auto log_g = [&](const T& x, int& sign) -> T
      {
         long long scale = 0;
         const T m = hypergeometric_1F1_imp(T(x - b + 1), T(2 - b), z, pol, scale), s = -BOOST_MATH_NAMESPACE::sin_pi(b, pol);
         sign = (s < 0 ? -1 : 1) * (m < 0 ? -1 : 1);
         return log(constants::pi<T>() / fabs(s)) + (1 - b) * log(z) - BOOST_MATH_NAMESPACE::lbeta(x, T(1 - b), pol) - BOOST_MATH_NAMESPACE::lgamma(T(2 - b), pol) + log(fabs(m)) + scale;
      };
      // U(a, b, z) < z^-a bounds f. Where g is beyond that, it is all there is:
      int sign_g0, sign_g;
      const T lg = log_g(a, sign_g);
      if (lg - (BOOST_MATH_NAMESPACE::lgamma(T(a - b + 1), pol) - BOOST_MATH_NAMESPACE::lgamma(T(1 - b), pol) - a * log(z)) > 2 - log(policies::get_epsilon<T, Policy>()))
      {
         const long long base = lltrunc(lg, pol);
         result = -sign_g * exp(lg - base);
         log_scaling += base;
         return true;
      }
      T m0;
      long long m0_scale = 0;
      if ((steps + extra > policies::get_max_series_iterations<Policy>()) || !hypergeometric_1F1_double_word_series(double_word<T>{ a0, T(0) }, b, z, pol, m0, m0_scale))
         return false;
      // (b - x) w(x - 1) = x w(x + 1) - (2x - b + z) w(x), down from w(a + extra + 1) = 0, w(a + extra) = 1:
      double_word<T> next{ T(0), T(0) }, current{ T(1), T(0) };
      T log_w_a = 0, shift = 0;
      int sign_w_a = 1;
      for (int k = 0; k < steps + extra; ++k)
      {
         const double_word<T> x = arithmetic.two_sum(a, T(extra - k));
         const double_word<T> previous = arithmetic.divide(arithmetic.add(arithmetic.multiply(x, next),
            arithmetic.negate(arithmetic.multiply(arithmetic.add(arithmetic.add(arithmetic.add(x, x), T(-b)), z), current))), arithmetic.add(arithmetic.negate(x), b));
         next = current;
         current = previous;
         if (fabs(current.hi) > large)
         {
            const T e = floor(log(fabs(current.hi))), factor = exp(-e);
            current = arithmetic.multiply(current, factor);
            next = arithmetic.multiply(next, factor);
            shift += e;
         }
         if (k + 1 == extra)
         {
            log_w_a = log(fabs(current.hi)) + shift;
            sign_w_a = current.hi < 0 ? -1 : 1;
         }
      }
      const T log_g0 = log_g(a0, sign_g0), log_m0 = log(fabs(m0)) + m0_scale, base0 = (std::max)(log_g0, log_m0);
      const T f0 = (m0 < 0 ? -1 : 1) * exp(log_m0 - base0) + sign_g0 * exp(log_g0 - base0);
      const T log_f = log_w_a - (log(fabs(current.hi)) + shift) + log(fabs(f0)) + base0;
      const long long base = lltrunc((std::max)(log_f, lg), pol);
      result = sign_w_a * (current.hi < 0 ? -1 : 1) * (f0 < 0 ? -1 : 1) * exp(log_f - base) - sign_g * exp(lg - base);
      log_scaling += base;
      return true;
   }

   template <class T, class Policy>
   T hypergeometric_1F1_imp(const T& a, const T& b, const T& z, const Policy& pol, long long& log_scaling)
   {
      BOOST_MATH_STD_USING // exp, fabs, sqrt

      static const char* const function = "boost::math::hypergeometric_1F1<%1%,%1%,%1%>(%1%,%1%,%1%)";

      if ((z == 0) || (a == 0))
         return T(1);

      if ((BOOST_MATH_NAMESPACE::isnan)(a) || (BOOST_MATH_NAMESPACE::isnan)(b) || (BOOST_MATH_NAMESPACE::isnan)(z))
         return policies::raise_domain_error<T>(function, "Arguments must not be NaN, got a = %1%.", a, pol);

      // undefined result:
      if (!detail::check_hypergeometric_1F1_parameters(a, b))
         return policies::raise_domain_error<T>(function, "Function is indeterminate for negative integer b = %1%.", b, pol);

      if ((BOOST_MATH_NAMESPACE::isinf)(a))
      {
         // Limits as a -> +-inf, from DLMF 13.8(iii):
         // 1F1(a, b, z) ~ Gamma(b) e^(z/2) (az)^((1-b)/2) I_(b-1)(2 sqrt(az)).
         if ((BOOST_MATH_NAMESPACE::isfinite)(b) && (BOOST_MATH_NAMESPACE::isfinite)(z))
         {
            if ((a < 0) == (z < 0))
            {
               // az > 0: grows like exp(2 sqrt(az)), with the sign of Gamma(b).
               T inf = policies::raise_overflow_error<T>(function, nullptr, pol);
               return hypergeometric_1F1_gamma_sign(b) < 0 ? T(-inf) : inf;
            }
            if (b > 0.5f)
               return T(0);  // az < 0: J_(b-1) oscillation, amplitude |az|^((1-2b)/4) -> 0.
         }
         return policies::raise_domain_error<T>(function, "No limit exists as a -> %1% for these b and z.", a, pol);
      }
      if ((BOOST_MATH_NAMESPACE::isinf)(z))
      {
         // Limits as z -> +-inf, from DLMF 13.2.4 and 13.2.23:
         if (!(BOOST_MATH_NAMESPACE::isfinite)(b))
            return policies::raise_domain_error<T>(function, "No limit exists as z -> %1% for infinite b.", z, pol);
         int sign;
         if ((a < 0) && (floor(a) == a))
         {
            // Polynomial with leading term z^-a / (b)_-a, up to the sign (-1)^a:
            const T negative_factors = b < 0 ? (std::min)(T(-a), T(ceil(-b))) : T(0);
            sign = fmod(z > 0 ? T(negative_factors + a) : negative_factors, T(2)) != 0 ? -1 : 1;
         }
         else if (z > 0)
            sign = hypergeometric_1F1_gamma_sign(a) * hypergeometric_1F1_gamma_sign(b);  // ~ e^z z^(a-b) Gamma(b) / Gamma(a)
         else
            sign = a > 0 ? 0 : hypergeometric_1F1_gamma_sign(b) * hypergeometric_1F1_gamma_sign(T(b - a));  // ~ (-z)^-a Gamma(b) / Gamma(b-a)
         if (sign == 0)
            return T(0);
         T inf = policies::raise_overflow_error<T>(function, nullptr, pol);
         return sign < 0 ? T(-inf) : inf;
      }
      {
         // For a < 0 and b^2 / k < z < 2k, k = b/2 - a (after Kummer's relation when z < 0), 1F1
         // oscillates like cos(2 sqrt(kz)), a phase we can't resolve once it nears 1/epsilon:
         const T k = z < 0 ? T(a - b / 2) : T(b / 2 - a);
         const T kz = k * fabs(z);
         if ((k > b / 2) && (fabs(z) < 2 * k) && (kz > b * b) && (400 * kz * policies::get_epsilon<T, Policy>() > 1 / policies::get_epsilon<T, Policy>()))
            return policies::raise_evaluation_error<T>(function, "1F1 oscillates too quickly in a to evaluate, got a = %1%", std::numeric_limits<T>::quiet_NaN(), pol);
      }

      // other checks:
      if (a == -1)
      {
         T r = 1 - (z / b);
         if (fabs(r) < 0.5)
            r = (b - z) / b;
         return r;
      }

      if ((b < 0) && (floor(b) == b))
      {
         // Negative integer b, so a is a negative integer too:
         T result;
         if (hypergeometric_1F1_negative_integer_b(a, b, z, pol, function, log_scaling, result))
            return result;
         return hypergeometric_1F1_imp(a, float_next(b), z, pol, log_scaling);
      }

      const T b_minus_a = b - a;

      // 0f0 a == b case;
      if (b_minus_a == 0)
      {
         long long scale = lltrunc(z, pol);
         log_scaling += scale;
         return exp(z - scale);
      }
      // Special case for b-a = -1, we don't use for small a as it throws the digits of a away and leads to large errors:
      if ((b_minus_a == -1) && (fabs(a) > 0.5))
      {
         log_scaling = lltrunc(floor(z));
         T local_z = z - log_scaling;
         return (b + z) * exp(local_z) / b;
      }

      if ((a == 1) && (b == 2))
      {
         if ((z > tools::log_max_value<T>() - 1) && (z < static_cast<T>((std::numeric_limits<long long>::max)())))
         {
            // expm1 would overflow, though the logarithm, or the division by z, does not:
            const long long scale = lltrunc(z, pol);
            log_scaling += scale;
            return exp(z - scale) / z;
         }
         return BOOST_MATH_NAMESPACE::expm1(z, pol) / z;
      }

      if ((b - a == b) && (fabs(z / b) < policies::get_epsilon<T, Policy>()))
         return 1;
      {
         //
         // Small z: when every term of the series after the first is at most a quarter of the one before,
         // the only cancellation possible is between 1 and the rest, which is the conditioning of 1F1 itself.
         // The ratio of terms n and n + 1 is (a + n) z / ((b + n) (n + 1)), and |b + n| is smallest at the
         // integer nearest to -b, or at n = 1 for b > -1.
         //
         const T distance = b > -1 ? T(b + 1) : T((std::min)(T(b - floor(b)), T(ceil(b) - b)));
         if (4 * fabs(z) * (std::max)(T((fabs(a) + 1) / 2), T(1)) <= distance)
         {
            T sum = 1, term = fabs(b) < 1 ? T(a * (z / b)) : T(a * z / b);
            for (int n = 1; fabs(term) > fabs(sum) * policies::get_epsilon<T, Policy>(); ++n)
            {
               sum += term;
               term *= (a + n) * z / ((b + n) * (n + 1));
            }
            return sum + term;
         }
      }
      if ((b < 0) && (b > -10000) && (fabs(z) < 10000) && (!std::numeric_limits<T>::is_specialized || (std::numeric_limits<T>::radix == 2)))
      {
         // Double words need a binary type. Kummer's relation, where fewer terms alternate, does not hold at integer b.
         T result;
         if ((z < 0) && (floor(b) != b) && hypergeometric_1F1_double_word_series(double_word_arithmetic<T>::two_sum(b, T(-a)), b, T(-z), pol, result, log_scaling))
         {
            long long scale = lltrunc(z, pol);
            log_scaling += scale;
            return result * exp(z - scale);
         }
         if (hypergeometric_1F1_double_word_series(double_word<T>{ a, T(0) }, b, z, pol, result, log_scaling))
            return result;
      }
      if ((b < 0) && (floor(b) != b) && (!std::numeric_limits<T>::is_specialized || (std::numeric_limits<T>::radix == 2)))
      {
         // a > 0 > b, directly or after Kummer's relation, by the connection formula:
         T result;
         if ((z > 0) && (a > 1) && hypergeometric_1F1_negative_b_connection(a, b, z, pol, result, log_scaling))
            return result;
         if ((z < 0) && (b - a > 1) && hypergeometric_1F1_negative_b_connection(T(b - a), b, T(-z), pol, result, log_scaling))
         {
            long long scale = lltrunc(z, pol);
            log_scaling += scale;
            return result * exp(z - scale);
         }
      }
      //
      // Special case for A&S 13.3.6:
      //
      if (z < 0)
      {
         if (hypergeometric_1F1_is_13_3_6_region(a, b, z))
         {
            // a is tiny compared to b, and z < 0
            // 13.3.6 appears to be the most efficient and often the most accurate method.
            // But for b < -10 the region test misses its divergence as b + n crosses the origin,
            // while here -z is at most about -b, so the series after Kummer's relation is fine:
            T r = b < -10 ? hypergeometric_1F1_checked_series_impl(b_minus_a, b, T(-z), pol, log_scaling) : BOOST_MATH_NAMESPACE::detail::hypergeometric_1F1_AS_13_3_6(b_minus_a, b, T(-z), a, pol, log_scaling);
            long long scale = lltrunc(z, pol);
            log_scaling += scale;
            return r * exp(z - scale);
         }
         if ((b < 0) && (fabs(a) < 1e-2))
         {
            //
            // This is a tricky area, potentially we have no good method at all:
            //
            if (b - ceil(b) == a)
            {
               // Fractional parts of a and b are genuinely equal, we might as well
               // apply Kummer's relation and get a truncated series:
               long long scaling = lltrunc(z);
               T r = exp(z - scaling) * detail::hypergeometric_1F1_imp<T>(b_minus_a, b, -z, pol, log_scaling);
               log_scaling += scaling;
               return r;
            }
            if ((b < -1) && (max_b_for_1F1_small_a_negative_b_by_ratio(z) < b))
               return hypergeometric_1F1_small_a_negative_b_by_ratio(a, b, z, pol, log_scaling);
            if ((b > -1) && (b < -0.5f))
            {
               // Recursion is meta-stable:
               T first = hypergeometric_1F1_imp(a, T(b + 2), z, pol);
               T second = hypergeometric_1F1_imp(a, T(b + 1), z, pol);
               return tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_small_b_coefficients<T>(a, b, z, 1), 1, first, second);
            }
            //
            // We've got nothing left but 13.3.6, even though it may be initially divergent,
            // or for b < -1 the series after Kummer's relation, whose terms change sign at most once:
            //
            T r = b < -1 ? hypergeometric_1F1_checked_series_impl(b_minus_a, b, T(-z), pol, log_scaling) : BOOST_MATH_NAMESPACE::detail::hypergeometric_1F1_AS_13_3_6(b_minus_a, b, T(-z), a, pol, log_scaling);
            long long scale = lltrunc(z, pol);
            log_scaling += scale;
            return r * exp(z - scale);
         }
      }
      //
      // Asymptotic expansion for large z
      // TODO: check region for higher precision types.
      // Use recurrence relations to move to this region when a and b are also large.
      //
      if (detail::hypergeometric_1F1_asym_region(a, b, z, pol))
      {
         long long saved_scale = log_scaling;
         bool failed = false;
#ifndef BOOST_MATH_NO_EXCEPTIONS
         try
#endif
         {
            T r = hypergeometric_1F1_asym_large_z_series(a, b, z, pol, log_scaling, failed);
            if (!failed)
               return r;
         }
#ifndef BOOST_MATH_NO_EXCEPTIONS
         catch (const evaluation_error&)
         {
         }
#endif
         //
         // Very occasionally our convergence criteria don't quite go to full precision
         // and we have to try another method:
         //
         log_scaling = saved_scale;
      }

      if ((fabs(a * z / b) < 3.5) && (fabs(z * 100) < fabs(b)) && ((fabs(a) > 1e-2) || (b < -5)))
         return detail::hypergeometric_1F1_rational(a, b, z, pol);

      if (hypergeometric_1F1_need_kummer_reflection(a, b, z))
      {
         if (a == 1)
            return detail::hypergeometric_1F1_pade(b, z, pol);
#if 0
         //
         // Commented out: is_convergent_negative_z_series is fine so far as it goes
         // but there appear to be no cases that use it, and in extremis, we will
         // fall through to the series evaluation anyway.
         //
         if (is_convergent_negative_z_series(a, b, z, b_minus_a))
         {
            if ((BOOST_MATH_NAMESPACE::sign(b_minus_a) == BOOST_MATH_NAMESPACE::sign(b)) && ((b > 0) || (b < -200)))
            {
               // Series is close enough to convergent that we should be OK,
               // In this domain b - a ~ b and since 1F1[a, a, z] = e^z 1F1[b-a, b, -z]
               // and 1F1[a, a, -z] = e^-z the result must necessarily be somewhere near unity.
               // We have to rule out b small and negative because if b crosses the origin early
               // in the series (before we're pretty much converged) then all bets are off.
               // Note that this can go badly wrong when b and z are both large and negative,
               // in that situation the series goes in waves of large and small values which
               // may or may not cancel out.  Likewise the initial part of the series may or may
               // not converge, and even if it does may or may not give a correct answer!
               // For example 1F1[-small, -1252.5, -1043.7] can loose up to ~800 digits due to
               // cancellation and is basically incalculable via this method.
               return hypergeometric_1F1_checked_series_impl(a, b, z, pol, log_scaling);
            }
         }
#endif
         // Let's otherwise make z positive (almost always)
         // by Kummer's transformation
         // (we also don't transform if z belongs to [-1,0])
         long long scaling = lltrunc(z);
         // For b - a close to b, A&S 13.3.6 is a series in b - (b - a), which is a exactly. At large -z the
         // selection in hypergeometric_1F1_large_abz would take the incomplete gamma series, which loses 4 digits there:
         T r = exp(z - scaling) * ((b > 1) && (b_minus_a > 0) && ((fabs(a) < 3) || ((z < -700) && (2 * fabs(a) < b))) && (a != 0.5f) && (z < -10) && (z > -11356)
            ? detail::hypergeometric_1F1_large_13_3_6_series(b_minus_a, b, T(-z), a, pol, log_scaling)
            : detail::hypergeometric_1F1_imp<T>(b_minus_a, b, -z, pol, log_scaling));
         log_scaling += scaling;
         return r;
      }
      if ((a < 0) && (floor(a) == a) && (b < 0) && (b > a) && (z > 0) && (-a < policies::get_max_series_iterations<Policy>()))
      {
         //
         // A polynomial whose terms pass the poles of 1 / (b)_n: the recurrence on b is stable downwards from b in (1, 2].
         //
         const int steps = itrunc(ceil(-b), pol) + 1;
         const T b0 = b + steps;
         long long second_scaling = 0;
         T first = hypergeometric_1F1_imp(a, b0, z, pol, log_scaling);
         T second = hypergeometric_1F1_imp(a, T(b0 + 1), z, pol, second_scaling);
         second *= exp(T(second_scaling - log_scaling));
         return tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, b0, z), steps, second, first, &log_scaling);
      }
      //
      // Check for initial divergence:
      //
      bool series_is_divergent = (a + 1) * z / (b + 1) < -1;
      if (series_is_divergent && (a < 0) && (b < 0) && (a > -1))
         series_is_divergent = false;   // Best off taking the series in this situation
      //
      // If series starts off non-divergent, and becomes divergent later
      // then it's because both a and b are negative, so check for later
      // divergence as well:
      //
      if (!series_is_divergent && (a < 0) && (b < 0) && (b > a))
      {
         //
         // We need to exclude situations where we're over the initial "hump"
         // in the series terms (ie series has already converged by the time
         // b crosses the origin:
         //
         //T fa = fabs(a);
         //T fb = fabs(b);
         T convergence_point = sqrt((a - 1) * (a - b)) - a;
         if (-b < convergence_point)
         {
            T n = -floor(b);
            series_is_divergent = (a + n) * z / ((b + n) * n) < -1;
         }
      }
      else if (!series_is_divergent && (b < 0) && (a > 0))
      {
         // Series almost always become divergent as b crosses the origin:
         series_is_divergent = true;
      }
      if (series_is_divergent && (b < -1) && (b > -5) && (a > b))
         series_is_divergent = false;  // don't bother with divergence, series will be OK

      //
      // Test for alternating series due to negative a,
      // in particular, see if the series is initially divergent
      // If so use the recurrence relation on a:
      //
      if (series_is_divergent)
      {
         if((a < 0) && (floor(a) == a) && (-a < policies::get_max_series_iterations<Policy>()))
            // This works amazingly well for negative integer a:
            return hypergeometric_1F1_backward_recurrence_for_negative_a(a, b, z, pol, function, log_scaling);
         if ((z > 0) && (b * b < -4 * a * z) && (b > -500) && (-a < policies::get_max_series_iterations<Policy>()) && (policies::digits<T, Policy>() <= 64))
         {
            //
            // The Airy-type expansion, once its truncation error is below the rounding of its phase,
            // and while the recurrence on b that follows it is short:
            //
            const T nu = 2 * b - 4 * a, truncation = (1 + 7 / (8 * (std::min)(T(z / nu), T(1)))) / (nu * nu);
            if (4 * truncation * truncation < sqrt(nu * (std::min)(z, nu)) * policies::get_epsilon<T, Policy>())
               return detail::hypergeometric_1F1_large_negative_a(a, b, z, pol, log_scaling);
         }
         if ((b > 0) && (z > 0) && (b * b > -8 * a * z) && (!std::numeric_limits<T>::is_specialized || (std::numeric_limits<T>::radix == 2)))
         {
            //
            // Well beyond the turning point in b, 1F1 is the minimal solution of the recurrence on b upwards:
            // sum the series at b + N, where it cancels little, and recur down.
            // For small -a the recurrence on a is shorter and more accurate.
            //
            const T steps = (std::max)(T(ceil(-a * z / 8 - b)), T(0)), b0 = b + steps;
            T first, second = 0;
            long long first_scale = 0, second_scale = 0;
            if ((steps <= -20 * a) && (steps < 100000) && hypergeometric_1F1_double_word_series(double_word<T>{ a, T(0) }, b0, z, pol, first, first_scale)
               && ((steps == 0) || hypergeometric_1F1_double_word_series(double_word<T>{ a, T(0) }, T(b0 + 1), z, pol, second, second_scale)))
            {
               second *= exp(T(second_scale - first_scale));
               log_scaling += first_scale;
               // b (b - 1) M(b - 1) = b (b + z - 1) M(b) - z (b - a) M(b + 1), in double-word arithmetic: each step would cost an epsilon.
               const double_word_arithmetic<T> arithmetic;
               double_word<T> next{ second, T(0) }, current{ first, T(0) };
               for (int k = 0; k < steps; ++k)
               {
                  const double_word<T> bk = arithmetic.two_sum(b0, T(-k)), bk_minus_1 = arithmetic.add(bk, T(-1));
                  const double_word<T> numerator = arithmetic.add(arithmetic.multiply(arithmetic.multiply(bk, arithmetic.add(bk_minus_1, z)), current),
                     arithmetic.negate(arithmetic.multiply(arithmetic.multiply(arithmetic.add(bk, T(-a)), z), next)));
                  next = current;
                  current = arithmetic.divide(numerator, arithmetic.multiply(bk, bk_minus_1));
                  if (fabs(current.hi) < tools::root_epsilon<T>() * tools::root_epsilon<T>() * sqrt(tools::min_value<T>()) / tools::epsilon<T>())
                  {
                     const long long scale = lltrunc(log(fabs(current.hi)), pol);
                     const T factor = exp(T(-scale));
                     current = arithmetic.multiply(current, factor);
                     next = arithmetic.multiply(next, factor);
                     log_scaling += scale;
                  }
               }
               return current.hi;
            }
         }
         //
         // Tricomi's Bessel series cancels like exp(z^(3/2) / (12 sqrt(-a))), on top of the x epsilon lost to its
         // phase x = 2 sqrt(-az). Once that is worse than the truncation error of the Airy-type expansion, use that:
         //
         if (hypergeometric_1F1_is_large_negative_a(a, b, pol) && (z > 0))
         {
            const T x_eps = 2 * sqrt(-a * z) * policies::get_epsilon<T, Policy>();
            const T truncation = (1 / (32 * z) - 1 / (80 * a)) / -a;
            if (exp(z * sqrt(-z / a) / 12) * x_eps < 3 * x_eps + 4 * truncation * truncation)
               return detail::hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, pol, log_scaling);
            return detail::hypergeometric_1F1_large_negative_a(a, b, z, pol, log_scaling);
         }
         //
         // In what follows we have to set limits on how large z can be otherwise
         // the Bessel series become large and divergent and all the digits cancel out.
         // The criteria are distinctly empiracle rather than based on a firm analysis
         // of the terms in the series.
         //
         if ((b > 0.25f) && (b < 1))
         {
            //
            // Tricomi's series needs Bessel functions of negative order b - 1 + n, which cancel unless b is small:
            // take one step down from b + 1.
            //
            long long second_scaling = 0;
            T first = hypergeometric_1F1_imp(a, T(b + 1), z, pol, log_scaling);
            T second = hypergeometric_1F1_imp(a, T(b + 2), z, pol, second_scaling);
            second *= exp(T(second_scaling - log_scaling));
            return tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, T(b + 1), z), 1, second, first, &log_scaling);
         }
         if (b > 0)
         {
            T z_limit = fabs((2 * a - b) / (sqrt(fabs(a))));
            if ((z < z_limit) && hypergeometric_1F1_is_tricomi_viable_positive_b(a, b, z))
               return detail::hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, pol, log_scaling);
         }
         else  // b < 0
         {
            if (a < 0)
            {
               T z_limit = fabs((2 * a - b) / (sqrt(fabs(a))));
               //
               // I hate these hard limits, but they're about the best we can do to try and avoid
               // Bessel function internal failures: these will be caught and handled
               // but up the expense of this function call:
               //
               if (((z < z_limit) || (a > -500)) && ((b > -500) || (b - 2 * a > 0)) && (z < -a))
               {
                  //
                  // Outside this domain we will probably get better accuracy from the recursive methods.
                  //
                  if (z <= z_limit)
                     return detail::hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, pol, log_scaling);
                  //
                  // When b and z are both very small, we get large errors from the recurrence methods
                  // in the fallbacks.  Tricomi seems to work well here, as does direct series evaluation
                  // at least some of the time.  Picking the right method is not easy, and sometimes this
                  // is much worse than the fallback.  Overall though, it's a reasonable choice that keeps
                  // the very worst errors under control.
                  //
                  if((b > -1) && (z < 4 * z_limit))
                     return detail::hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, pol, log_scaling);
               }
            }
            //
            // We previously used Tricomi here, but it appears to be worse than
            // the recurrence-based algorithms in hypergeometric_1F1_divergent_fallback.
            /*
            else
            {
               T aa = a < 1 ? T(1) : a;
               if (z < fabs((2 * aa - b) / (sqrt(fabs(aa * b)))))
                  return detail::hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, pol, log_scaling);
            }*/
         }

         return hypergeometric_1F1_divergent_fallback(a, b, z, pol, log_scaling);
      }

      if (hypergeometric_1F1_is_13_3_6_region(b_minus_a, b, T(-z)))
      {
         // b_minus_a is tiny compared to b, and -z < 0
         // 13.3.6 appears to be the most efficient and often the most accurate method.
         return BOOST_MATH_NAMESPACE::detail::hypergeometric_1F1_AS_13_3_6(a, b, z, b_minus_a, pol, log_scaling);
      }
#if 0
      if ((a > 0) && (b > 0) && (a * z / b > 2))
      {
         //
         // Series is initially divergent and slow to converge, see if applying
         // Kummer's relation can improve things:
         //
         if (is_convergent_negative_z_series(b_minus_a, b, T(-z), b_minus_a))
         {
            long long scaling = lltrunc(z);
            T r = exp(z - scaling) * detail::hypergeometric_1F1_checked_series_impl(b_minus_a, b, T(-z), pol, log_scaling);
            log_scaling += scaling;
            return r;
         }

      }
#endif
      if ((a > 0) && (b > 0) && (a * z > 50))
         return detail::hypergeometric_1F1_large_abz(a, b, z, pol, log_scaling);

      if (b < 0)
         return detail::hypergeometric_1F1_checked_series_impl(a, b, z, pol, log_scaling);
      
      return detail::hypergeometric_1F1_generic_series(a, b, z, pol, log_scaling, function);
   }

   template <class T, class Policy>
   inline T hypergeometric_1F1_imp(const T& a, const T& b, const T& z, const Policy& pol)
   {
      BOOST_MATH_STD_USING // exp, fabs, sqrt
      if ((a == b) && (b > 0) && (BOOST_MATH_NAMESPACE::isfinite)(b) && (BOOST_MATH_NAMESPACE::isfinite)(z))
         return exp(z);
      long long log_scaling = 0;
      T result = hypergeometric_1F1_imp(a, b, z, pol, log_scaling);
      //
      // Actual result will be result * e^log_scaling.
      //
      static const thread_local long long max_scaling = lltrunc(BOOST_MATH_NAMESPACE::tools::log_max_value<T>()) - 2;
      static const thread_local T max_scale_factor = exp(T(max_scaling));

      if ((BOOST_MATH_NAMESPACE::isnan)(result))
         return result;
      while (!(BOOST_MATH_NAMESPACE::isinf)(result) && (log_scaling > max_scaling))
      {
         result *= max_scale_factor;
         log_scaling -= max_scaling;
      }
      while ((log_scaling < -max_scaling) && (result != 0))
      {
         result /= max_scale_factor;
         log_scaling += max_scaling;
      }
      if (log_scaling)
         result *= exp(T(log_scaling));
      return result;
   }

   template <class T, class Policy>
   inline T log_hypergeometric_1F1_imp(const T& a, const T& b, const T& z, int* sign, const Policy& pol)
   {
      BOOST_MATH_STD_USING // exp, fabs, sqrt
      long long log_scaling = 0;
      T result = hypergeometric_1F1_imp(a, b, z, pol, log_scaling);
      if (sign)
      *sign = result < 0 ? -1 : 1;
     result = log(fabs(result)) + log_scaling;
      return result;
   }

   template <class T, class Policy>
   inline T hypergeometric_1F1_regularized_imp(const T& a, const T& b, const T& z, const Policy& pol)
   {
      BOOST_MATH_STD_USING // exp, fabs, sqrt
      long long log_scaling = 0;
      T result = hypergeometric_1F1_imp(a, b, z, pol, log_scaling);
      //
      // Actual result will be result * e^log_scaling / tgamma(b).
      //
      int result_sign = 1;
      T scale = log_scaling - BOOST_MATH_NAMESPACE::lgamma(b, &result_sign, pol);
      if (!(BOOST_MATH_NAMESPACE::isfinite)(result))
         return result * result_sign;

      static const thread_local T max_scaling = BOOST_MATH_NAMESPACE::tools::log_max_value<T>() - 2;
      static const thread_local T max_scale_factor = exp(max_scaling);

      while (scale > max_scaling)
      {
         if((fabs(result) > 1) && (fabs(tools::max_value<T>()) / result <= max_scale_factor))
            return policies::raise_overflow_error<T>("hypergeometric_1F1_regularized", nullptr, pol);
         // This is *probably* unreachable:
         // LCOV_EXCL_START
         result *= max_scale_factor;
         scale -= max_scaling;
         // LCOV_EXCL_STOP
      }
      while ((scale < -max_scaling) && (result != 0))
      {
         result /= max_scale_factor;
         scale += max_scaling;
      }
      if (scale != 0)
      {
         scale = exp(scale);
         if ((scale > 1) && (fabs(result) > 1) && (fabs(tools::max_value<T>() / result) <= scale))
            return policies::raise_overflow_error<T>("hypergeometric_1F1_regularized", nullptr, pol);
         result *= scale;
      }
      return result * result_sign;
   }

} // namespace detail

BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
inline typename tools::promote_args<T1, T2, T3>::type hypergeometric_1F1(T1 a, T2 b, T3 z, const Policy& /* pol */)
{
   BOOST_FPU_EXCEPTION_GUARD
      typedef typename tools::promote_args<T1, T2, T3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;
   return policies::checked_narrowing_cast<result_type, Policy>(
      detail::hypergeometric_1F1_imp<value_type>(
         static_cast<value_type>(a),
         static_cast<value_type>(b),
         static_cast<value_type>(z),
         forwarding_policy()),
      "boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3>
inline typename tools::promote_args<T1, T2, T3>::type hypergeometric_1F1(T1 a, T2 b, T3 z)
{
   return hypergeometric_1F1(a, b, z, policies::policy<>());
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
inline typename tools::promote_args<T1, T2, T3>::type hypergeometric_1F1_regularized(T1 a, T2 b, T3 z, const Policy& /* pol */)
{
   BOOST_FPU_EXCEPTION_GUARD
      typedef typename tools::promote_args<T1, T2, T3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;
   return policies::checked_narrowing_cast<result_type, Policy>(
      detail::hypergeometric_1F1_regularized_imp<value_type>(
         static_cast<value_type>(a),
         static_cast<value_type>(b),
         static_cast<value_type>(z),
         forwarding_policy()),
      "boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3>
inline typename tools::promote_args<T1, T2, T3>::type hypergeometric_1F1_regularized(T1 a, T2 b, T3 z)
{
   return hypergeometric_1F1_regularized(a, b, z, policies::policy<>());
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
inline typename tools::promote_args<T1, T2, T3>::type log_hypergeometric_1F1(T1 a, T2 b, T3 z, const Policy& /* pol */)
{
  BOOST_FPU_EXCEPTION_GUARD
    typedef typename tools::promote_args<T1, T2, T3>::type result_type;
  typedef typename policies::evaluation<result_type, Policy>::type value_type;
  typedef typename policies::normalise<
    Policy,
    policies::promote_float<false>,
    policies::promote_double<false>,
    policies::discrete_quantile<>,
    policies::assert_undefined<> >::type forwarding_policy;
  return policies::checked_narrowing_cast<result_type, Policy>(
    detail::log_hypergeometric_1F1_imp<value_type>(
      static_cast<value_type>(a),
      static_cast<value_type>(b),
      static_cast<value_type>(z),
      0,
      forwarding_policy()),
    "boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3>
inline typename tools::promote_args<T1, T2, T3>::type log_hypergeometric_1F1(T1 a, T2 b, T3 z)
{
  return log_hypergeometric_1F1(a, b, z, policies::policy<>());
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
inline typename tools::promote_args<T1, T2, T3>::type log_hypergeometric_1F1(T1 a, T2 b, T3 z, int* sign, const Policy& /* pol */)
{
  BOOST_FPU_EXCEPTION_GUARD
    typedef typename tools::promote_args<T1, T2, T3>::type result_type;
  typedef typename policies::evaluation<result_type, Policy>::type value_type;
  typedef typename policies::normalise<
    Policy,
    policies::promote_float<false>,
    policies::promote_double<false>,
    policies::discrete_quantile<>,
    policies::assert_undefined<> >::type forwarding_policy;
  return policies::checked_narrowing_cast<result_type, Policy>(
    detail::log_hypergeometric_1F1_imp<value_type>(
      static_cast<value_type>(a),
      static_cast<value_type>(b),
      static_cast<value_type>(z),
      sign,
      forwarding_policy()),
    "boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class T1, class T2, class T3>
inline typename tools::promote_args<T1, T2, T3>::type log_hypergeometric_1F1(T1 a, T2 b, T3 z, int* sign)
{
  return log_hypergeometric_1F1(a, b, z, sign, policies::policy<>());
}


  BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_HYPERGEOMETRIC_HPP
