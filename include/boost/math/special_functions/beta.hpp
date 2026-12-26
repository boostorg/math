//  (C) Copyright John Maddock 2006.
//  (C) Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_SPECIAL_BETA_HPP
#define BOOST_MATH_SPECIAL_BETA_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/type_traits.hpp>
#include <boost/math/tools/assert.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/numeric_limits.hpp>
#include <boost/math/tools/cstdint.hpp>
#include <boost/math/tools/tuple.hpp>
#include <boost/math/tools/promotion.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/erf.hpp>
#include <boost/math/special_functions/log1p.hpp>
#include <boost/math/special_functions/expm1.hpp>
#include <boost/math/special_functions/trunc.hpp>
#include <boost/math/special_functions/lanczos.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/math_fwd.hpp>
#include <boost/math/special_functions/binomial.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/tools/roots.hpp>

BOOST_MATH_NAMESPACE_BEGIN

namespace detail{

//
// Implementation of Beta(a,b) using the Lanczos approximation:
//
template <class T, class Lanczos, class Policy>
BOOST_MATH_GPU_ENABLED T beta_imp(T a, T b, const Lanczos&, const Policy& pol)
{
   BOOST_MATH_STD_USING  // for ADL of std names

   if(a <= 0)
      return policies::raise_domain_error<T>("boost::math::beta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got a=%1%).", a, pol);
   if(b <= 0)
      return policies::raise_domain_error<T>("boost::math::beta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got b=%1%).", b, pol);

   T result;  // LCOV_EXCL_LINE

   T prefix = 1;
   T c = a + b;

   // Special cases:
   if((c == a) && (b < tools::epsilon<T>()))
      return 1 / b;
   else if((c == b) && (a < tools::epsilon<T>()))
      return 1 / a;
   if(!tools::has_derivative<T>::value && ((a == 1) || (b == 1)))
      return 1 / (a * b);
   else if(c < tools::epsilon<T>())
   {
      result = c / a;
      result /= b;
      return result;
   }

   /*
   //
   // This code appears to be no longer necessary: it was
   // used to offset errors introduced from the Lanczos
   // approximation, but the current Lanczos approximations
   // are sufficiently accurate for all z that we can ditch
   // this.  It remains in the file for future reference...
   //
   // If a or b are less than 1, shift to greater than 1:
   if(a < 1)
   {
      prefix *= c / a;
      c += 1;
      a += 1;
   }
   if(b < 1)
   {
      prefix *= c / b;
      c += 1;
      b += 1;
   }
   */

   if(a < b)
   {
      BOOST_MATH_GPU_SAFE_SWAP(a, b);
   }

   // Lanczos calculation:
   T agh = static_cast<T>(a + Lanczos::g() - 0.5f);
   T bgh = static_cast<T>(b + Lanczos::g() - 0.5f);
   T cgh = static_cast<T>(c + Lanczos::g() - 0.5f);
   result = Lanczos::lanczos_sum_expG_scaled(a) * (Lanczos::lanczos_sum_expG_scaled(b) / Lanczos::lanczos_sum_expG_scaled(c));
   // pow(agh / cgh, a - 0.5 - b), but the exponent would amplify the rounding error of the quotient:
   result *= exp((a - T(0.5) - b) * BOOST_MATH_NAMESPACE::log1p(-b / cgh, pol));
   if(cgh > 1e10f)
      // this avoids possible overflow, but appears to be marginally less accurate:
      result *= pow((agh / cgh) * (bgh / cgh), b);
   else
      result *= pow((agh * bgh) / (cgh * cgh), b);
   result *= sqrt(BOOST_MATH_NAMESPACE::constants::e<T>() / bgh);

   // If a and b were originally less than 1 we need to scale the result:
   result *= prefix;

   return result;
} // template <class T, class Lanczos> beta_imp(T a, T b, const Lanczos&)

//
// Generic implementation of Beta(a,b) without Lanczos approximation support
// (Caution this is slow!!!):
//
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T beta_imp(T a, T b, const lanczos::undefined_lanczos& l, const Policy& pol)
{
   BOOST_MATH_STD_USING

   if(a <= 0)
      return policies::raise_domain_error<T>("boost::math::beta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got a=%1%).", a, pol);
   if(b <= 0)
      return policies::raise_domain_error<T>("boost::math::beta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got b=%1%).", b, pol);

   const T c = a + b;

   // Special cases:
   if ((c == a) && (b < tools::epsilon<T>()))
      return 1 / b;
   else if ((c == b) && (a < tools::epsilon<T>()))
      return 1 / a;
   if(!tools::has_derivative<T>::value && ((a == 1) || (b == 1)))
      return 1 / (a * b);
   else if (c < tools::epsilon<T>())
   {
      T result = c / a;
      result /= b;
      return result;
   }

   // Regular cases start here:
   const T min_sterling = minimum_argument_for_bernoulli_recursion<T>();

   long shift_a = 0;
   long shift_b = 0;

   if(a < min_sterling)
      shift_a = 1 + ltrunc(min_sterling - a);
   if(b < min_sterling)
      shift_b = 1 + ltrunc(min_sterling - b);
   long shift_c = shift_a + shift_b;

   if ((shift_a == 0) && (shift_b == 0))
   {
      return pow(a / c, a) * pow(b / c, b) * scaled_tgamma_no_lanczos(a, pol) * scaled_tgamma_no_lanczos(b, pol) / scaled_tgamma_no_lanczos(c, pol);
   }
   else if ((a < 1) && (b < 1))
   {
      return BOOST_MATH_NAMESPACE::tgamma(a, pol) * (BOOST_MATH_NAMESPACE::tgamma(b, pol) / BOOST_MATH_NAMESPACE::tgamma(c));
   }
   else if(a < 1)
      return BOOST_MATH_NAMESPACE::tgamma(a, pol) * BOOST_MATH_NAMESPACE::tgamma_delta_ratio(b, a, pol);
   else if(b < 1)
      return BOOST_MATH_NAMESPACE::tgamma(b, pol) * BOOST_MATH_NAMESPACE::tgamma_delta_ratio(a, b, pol);
   else if(c < ::BOOST_MATH_NAMESPACE::max_factorial<T>::value)
   {
      // The recursion below rounds ~2 (shift_a + shift_b) times and raises a / c and b / c to powers
      // above min_sterling, which costs ~30 eps at 113 bits; tgamma is good to about 1 eps and can't overflow here:
      return BOOST_MATH_NAMESPACE::tgamma(a, pol) * (BOOST_MATH_NAMESPACE::tgamma(b, pol) / BOOST_MATH_NAMESPACE::tgamma(c, pol));
   }
   else
   {
      T result = beta_imp(T(a + shift_a), T(b + shift_b), l, pol);
      //
      // Recursion:
      //
      for (long i = 0; i < shift_c; ++i)
      {
         result *= c + i;
         if (i < shift_a)
            result /= a + i;
         if (i < shift_b)
            result /= b + i;
      }
      return result;
   }

} // template <class T>T beta_imp(T a, T b, const lanczos::undefined_lanczos& l)
#endif

//
// Logarithm of Beta(a,b), from the same Lanczos approximation as beta_imp.
// With a >= b, c = a + b and xgh = x + g - 0.5, the log of beta_imp's product is
//
//    log(S(a) S(b) / S(c)) + (a - 0.5) log1p(-b / cgh) + b log(bgh / cgh) + (1 - log(bgh)) / 2,
//
// where S is the scaled Lanczos sum, using agh = cgh - b to merge beta_imp's two powers.
// No large terms cancel, unlike lgamma(a) + lgamma(b) - lgamma(a + b) when one argument is large,
// and nothing underflows, unlike log(beta(a, b)) when both are.
//
template <class T, class Lanczos, class Policy>
BOOST_MATH_GPU_ENABLED T lbeta_imp(T a, T b, const Lanczos&, const Policy& pol)
{
   BOOST_MATH_STD_USING  // for ADL of std names

   // Reject NaN before any comparison sends it down a branch meant for ordered arguments:
   if((BOOST_MATH_NAMESPACE::isnan)(a) || (BOOST_MATH_NAMESPACE::isnan)(b))
      return policies::raise_domain_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", "The arguments to the beta function must not be NaN (got %1%).", (BOOST_MATH_NAMESPACE::isnan)(a) ? a : b, pol);
   if(a <= 0)
      return policies::raise_domain_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got a=%1%).", a, pol);
   if(b <= 0)
      return policies::raise_domain_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got b=%1%).", b, pol);
   // log(beta(a, b)) tends to -infinity when either argument does:
   if((BOOST_MATH_NAMESPACE::isinf)(a) || (BOOST_MATH_NAMESPACE::isinf)(b))
      return -policies::raise_overflow_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", nullptr, pol);

   T c = a + b;

   // Special cases, as in beta_imp. For tiny b, log(beta) = -log(b) - b digamma(a) + O(b); unlike in
   // beta_imp, the b term is not negligible next to -log(b) when a is huge, and log(a) is close enough to
   // digamma(a) wherever c == a:
   if((c == a) && (b < tools::epsilon<T>()))
      return -log(b) - b * log(a);
   else if((c == b) && (a < tools::epsilon<T>()))
      return -log(a) - a * log(b);
   if(!tools::has_derivative<T>::value && ((a == 1) || (b == 1)))
      return -log(a * b);
   else if(c < tools::epsilon<T>())
      return log(c) - log(a) - log(b);

   if(a < b)
   {
      BOOST_MATH_GPU_SAFE_SWAP(a, b);
   }

   T bgh = static_cast<T>(b + Lanczos::g() - 0.5f);
   T cgh = static_cast<T>(c + Lanczos::g() - 0.5f);
   T result = log(Lanczos::lanczos_sum_expG_scaled(a) * (Lanczos::lanczos_sum_expG_scaled(b) / Lanczos::lanczos_sum_expG_scaled(c)));
   result += (a - T(0.5)) * BOOST_MATH_NAMESPACE::log1p(-b / cgh, pol);
   result += b * log(bgh / cgh);
   result += (1 - log(bgh)) / 2;
   return result;
} // template <class T, class Lanczos> lbeta_imp(T a, T b, const Lanczos&)

//
// Logarithm of the generic Beta(a,b) without Lanczos approximation support:
//
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T lbeta_imp(T a, T b, const lanczos::undefined_lanczos& l, const Policy& pol)
{
   BOOST_MATH_STD_USING

   // Reject NaN before any comparison sends it down a branch meant for ordered arguments:
   if((BOOST_MATH_NAMESPACE::isnan)(a) || (BOOST_MATH_NAMESPACE::isnan)(b))
      return policies::raise_domain_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", "The arguments to the beta function must not be NaN (got %1%).", (BOOST_MATH_NAMESPACE::isnan)(a) ? a : b, pol);
   if(a <= 0)
      return policies::raise_domain_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got a=%1%).", a, pol);
   if(b <= 0)
      return policies::raise_domain_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", "The arguments to the beta function must be greater than zero (got b=%1%).", b, pol);
   // log(beta(a, b)) tends to -infinity when either argument does:
   if((BOOST_MATH_NAMESPACE::isinf)(a) || (BOOST_MATH_NAMESPACE::isinf)(b))
      return -policies::raise_overflow_error<T>("boost::math::lbeta<%1%>(%1%,%1%)", nullptr, pol);

   // Fix the argument order so that lbeta(a, b) == lbeta(b, a) exactly:
   if (a < b)
   {
      BOOST_MATH_GPU_SAFE_SWAP(a, b);
   }
   const T c = a + b;

   // Special cases, as in the Lanczos version:
   if ((c == a) && (b < tools::epsilon<T>()))
      return -log(b) - b * log(a);
   else if ((c == b) && (a < tools::epsilon<T>()))
      return -log(a) - a * log(b);
   if(!tools::has_derivative<T>::value && ((a == 1) || (b == 1)))
      return -log(a * b);
   else if (c < tools::epsilon<T>())
      return log(c) - log(a) - log(b);

   // Regular cases start here:
   const T min_sterling = minimum_argument_for_bernoulli_recursion<T>();

   long shift_a = 0;
   long shift_b = 0;

   if(a < min_sterling)
      shift_a = 1 + ltrunc(min_sterling - a);
   if(b < min_sterling)
      shift_b = 1 + ltrunc(min_sterling - b);
   long shift_c = shift_a + shift_b;

   if ((shift_a == 0) && (shift_b == 0))
   {
      // log of pow(a / c, a) * pow(b / c, b), with log1p for the larger argument, whose ratio is near one:
      T power_terms = a < b ? a * log(a / c) + b * BOOST_MATH_NAMESPACE::log1p(-a / c, pol) : a * BOOST_MATH_NAMESPACE::log1p(-b / c, pol) + b * log(b / c);
      return power_terms + log(scaled_tgamma_no_lanczos(a, pol) * (scaled_tgamma_no_lanczos(b, pol) / scaled_tgamma_no_lanczos(c, pol)));
   }
   else if ((a < 1) && (b < 1))
   {
      return BOOST_MATH_NAMESPACE::lgamma(a, pol) + (BOOST_MATH_NAMESPACE::lgamma(b, pol) - BOOST_MATH_NAMESPACE::lgamma(c, pol));
   }
   else if((a < 1) || (b < 1) || (shift_a == 0) || (shift_b == 0))
   {
      // One argument, say a, is small: log(gamma(a) gamma(b) / gamma(a + b)) directly, since shifting
      // a up and back would cancel terms of size shift_a * log(c) when b is large. The ratio of gammas
      // is about b^-a, which only a narrow exponent range can underflow; then fall back to recursion.
      T small_arg = a < b ? a : b;
      T large_arg = a < b ? b : a;
      T ratio = BOOST_MATH_NAMESPACE::tgamma_delta_ratio(large_arg, small_arg, pol);
      if ((ratio >= tools::min_value<T>()) || (small_arg < 1))
         return BOOST_MATH_NAMESPACE::lgamma(small_arg, pol) + log(ratio);
   }
   else
   {
      // Both arguments lie in [1, min_sterling), so beta itself can neither overflow nor underflow,
      // and its recursion multiplies rather than cancels: taking the log only reduces its relative error.
      return log(beta_imp(a, b, l, pol));
   }
   {
      // Only reached when one argument is huge and the gamma ratio above underflows.
      T result = lbeta_imp(T(a + shift_a), T(b + shift_b), l, pol);
      //
      // Recursion, summed as logs: as a product it overflows when one argument is huge:
      //
      for (long i = 0; i < shift_c; ++i)
      {
         T ratio = c + i;
         if (i < shift_a)
            ratio /= a + i;
         if (i < shift_b)
            ratio /= b + i;
         result += log(ratio);
      }
      return result;
   }

} // template <class T>T lbeta_imp(T a, T b, const lanczos::undefined_lanczos& l)
#endif

//
// The bases of the power terms minus one, l1 = x cgh / agh - 1 and l2 = y cgh / bgh - 1, where
// agh = a + gh, bgh = b + gh and cgh = a + b + gh (gh = 0 for no shift).
// The larger of x and y = 1 - x has been rounded, and near the mode x b and y a nearly
// cancel, so ((x b - y a) - y gh) / agh has an absolute error of about
// eps max(a, b) min(x, y) / agh, which the exponent a multiplies. Instead use only the
// smaller of x and y, carry the rounding errors of a + gh and a + b + gh, and form the
// products with fma:
//
template <class T>
BOOST_MATH_GPU_ENABLED inline void ibeta_power_bases(T a, T b, T x, T y, T gh, T agh, T bgh, T cgh, T& l1, T& l2)
{
   #ifndef BOOST_MATH_HAS_GPU_SUPPORT
   using std::fma;
   #endif
   T c = a + b;
   T agh_err = two_sum_error(a, gh, agh);
   T bgh_err = two_sum_error(b, gh, bgh);
   T cgh_err = two_sum_error(c, gh, cgh) + two_sum_error(a, b, c);
   if(x <= y)
   {
      l1 = (fma(x, cgh, -agh) + (x * cgh_err - agh_err)) / agh;
      // y cgh - bgh = a - x cgh:
      l2 = -(fma(x, cgh, -a) + x * cgh_err) / bgh;
   }
   else
   {
      // x cgh - agh = b - y cgh:
      l1 = -(fma(y, cgh, -b) + y * cgh_err) / agh;
      l2 = (fma(y, cgh, -bgh) + (y * cgh_err - bgh_err)) / bgh;
   }
}

//
// a log1p(l1) + b log1p(l2) for bases from ibeta_power_bases with max(|l1|, |l2|) < 0.5,
// returned as l + l_err:
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T ibeta_power_log_near_mean(T a, T b, T l1, T l2, T gh, T bgh, const Policy& pol, T& l_err)
{
   #ifndef BOOST_MATH_HAS_GPU_SUPPORT
   using std::fma;
   #endif
   T bgh_err = two_sum_error(b, gh, bgh);
   //
   // Both bases are near 1, and when a and b are large the two terms of the exponent
   // a log1p(l1) + b log1p(l2) nearly cancel. Since agh (1 + l1) + bgh (1 + l2) = cgh,
   // a l1 + b l2 = gh (l1 (a - b) - b) / bgh, which leaves terms that don't cancel:
   //
   //    a log1p(l1) + b log1p(l2) = gh (l1 (a - b) - b) / bgh + a log1pmx(l1) + b log1pmx(l2)
   //
   // The first term is about -gh, so rounding it costs as much as eps gh / 2 of relative error in
   // the result. Carry it as a sum of two doubles: gh (l1 (a - b) - b) / bgh, with every operation's
   // rounding error found with fma, is lh + ll, and the rounding of lh + the rest is added back below.
   //
   T ab = a - b;
   T ab_err = two_sum_error(a, T(-b), ab);
   T ph = fma(l1, ab, T(0));  // fma(x, y, 0) so that the product is not contracted into a later sum
   T pl = fma(l1, ab, -ph) + l1 * ab_err;
   T nh = ph - b;
   T nl = pl + two_sum_error(ph, T(-b), nh);
   T wh = nh / bgh;
   T wl = (fma(-wh, bgh, nh) + (nl - wh * bgh_err)) / bgh;
   T lh = fma(gh, wh, T(0));
   T ll = fma(gh, wh, -lh) + gh * wl;
   T rest = ll
      + a * BOOST_MATH_NAMESPACE::log1pmx(l1, pol)
      + b * BOOST_MATH_NAMESPACE::log1pmx(l2, pol);
   T l = lh + rest;
   l_err = two_sum_error(lh, rest, l);
   return l;
}

//
// x^a y^b, where x + y = 1 but the larger of the two was rounded.  Its rounding error, which the power
// multiplies by a or b, is exactly (1 - larger) - smaller:
//
template <class T>
BOOST_MATH_GPU_ENABLED T ibeta_unnormalised_power_terms(T a, T b, T x, T y)
{
   BOOST_MATH_STD_USING
   const T result = pow(x, a) * pow(y, b);
   const T correction = x < y ? T(b * (((1 - y) - x) / y)) : T(a * (((1 - x) - y) / x));
   return (result == 0) || (correction == 0) ? result : T(result * exp(correction));
}

//
// Compute the leading power terms in the incomplete Beta:
//
// (x^a)(y^b)/Beta(a,b) when normalised, and
// (x^a)(y^b) otherwise.
//
// Almost all of the error in the incomplete beta comes from this
// function: particularly when a and b are large. Computing large
// powers are *hard* though, and using logarithms just leads to
// horrendous cancellation errors.
//
template <class T, class Lanczos, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_power_terms(T a,
                        T b,
                        T x,
                        T y,
                        const Lanczos&,
                        bool normalised,
                        const Policy& pol,
                        T prefix = 1,
                        const char* function = "boost::math::ibeta<%1%>(%1%, %1%, %1%)")
{
   BOOST_MATH_STD_USING

   if(!normalised)
   {
      return ibeta_unnormalised_power_terms(a, b, x, y);
   }

   T result;  // LCOV_EXCL_LINE

   T c = a + b;

   // combine power terms with Lanczos approximation:
   T gh = Lanczos::g() - 0.5f;
   T agh = static_cast<T>(a + gh);
   T bgh = static_cast<T>(b + gh);
   T cgh = static_cast<T>(c + gh);
   if ((a < tools::min_value<T>()) || (b < tools::min_value<T>()))
      result = 0;  // denominator overflows in this case
   else
      result = Lanczos::lanczos_sum_expG_scaled(c) / (Lanczos::lanczos_sum_expG_scaled(a) * Lanczos::lanczos_sum_expG_scaled(b));
   BOOST_MATH_INSTRUMENT_VARIABLE(result);
   result *= prefix;
   BOOST_MATH_INSTRUMENT_VARIABLE(result);
   // combine with the leftover terms from the Lanczos approximation:
   result *= sqrt(bgh / BOOST_MATH_NAMESPACE::constants::e<T>());
   result *= sqrt(agh / cgh);
   BOOST_MATH_INSTRUMENT_VARIABLE(result);

   // l1 and l2 are the bases of the exponents minus one:
   #ifndef BOOST_MATH_HAS_GPU_SUPPORT
   using std::fma;
   #endif
   T l1, l2;
   ibeta_power_bases(a, b, x, y, gh, agh, bgh, cgh, l1, l2);
   BOOST_MATH_INSTRUMENT_VARIABLE(l1);
   BOOST_MATH_INSTRUMENT_VARIABLE(l2);
   const T subnormal_limit {tools::min_value<T>() / -tools::log_min_value<T>()};
   if(BOOST_MATH_GPU_SAFE_MAX(fabs(l1), fabs(l2)) < 0.5)
   {
      T l_err;
      T l = ibeta_power_log_near_mean(a, b, l1, l2, gh, bgh, pol, l_err);
      if((l <= tools::log_min_value<T>()) || (l >= tools::log_max_value<T>()))
      {
         l += l_err;
         l += log(result);
         if(l >= tools::log_max_value<T>())
            return policies::raise_overflow_error<T>(function, nullptr, pol);  // LCOV_EXCL_LINE we can probably never get here, probably!
         result = exp(l);
      }
      else
      {
         result *= exp(l);
         result = fma(result, l_err, result);
      }
      BOOST_MATH_INSTRUMENT_VARIABLE(result);
   }
   else if((BOOST_MATH_GPU_SAFE_MIN(fabs(l1), fabs(l2)) < 0.2))
   {
      // when the base of the exponent is very near 1 we get really
      // gross errors unless extra care is taken:
      if((l1 * l2 > 0) || (BOOST_MATH_GPU_SAFE_MIN(a, b) < 1))
      {
         //
         // This first branch handles the simple cases where either:
         //
         // * The two power terms both go in the same direction
         // (towards zero or towards infinity).  In this case if either
         // term overflows or underflows, then the product of the two must
         // do so also.
         // *Alternatively if one exponent is less than one, then we
         // can't productively use it to eliminate overflow or underflow
         // from the other term.  Problems with spurious overflow/underflow
         // can't be ruled out in this case, but it is *very* unlikely
         // since one of the power terms will evaluate to a number close to 1.
         //
         if(fabs(l1) < 0.1)
         {
            result *= exp(a * BOOST_MATH_NAMESPACE::log1p(l1, pol));
            BOOST_MATH_INSTRUMENT_VARIABLE(result);
         }
         else
         {
            T p1 {pow((x * cgh) / agh, a)};
            if ((p1 < subnormal_limit) && (result > 1))
            {
               result = exp(log(result) + a * log((x * cgh) / agh));
            }
            else
            {
               result *= p1;
            }
            BOOST_MATH_INSTRUMENT_VARIABLE(result);
         }
         if(fabs(l2) < 0.1)
         {
            result *= exp(b * BOOST_MATH_NAMESPACE::log1p(l2, pol));
            BOOST_MATH_INSTRUMENT_VARIABLE(result);
         }
         else
         {
            T p2 {pow((y * cgh) / bgh, b)};
            if ((p2 < subnormal_limit) && (result > 1))
            {
               result = exp(log(result) + b * log((y * cgh) / bgh));
            }
            else
            {
               result *= p2;
            }
            BOOST_MATH_INSTRUMENT_VARIABLE(result);
         }
      }
      else if(fabs(l1) < fabs(l2))
      {
         // First base near 1 only:
         T l = a * BOOST_MATH_NAMESPACE::log1p(l1, pol)
            + b * log((y * cgh) / bgh);
         if((l <= tools::log_min_value<T>()) || (l >= tools::log_max_value<T>()))
         {
            l += log(result);
            if(l >= tools::log_max_value<T>())
               return policies::raise_overflow_error<T>(function, nullptr, pol);  // LCOV_EXCL_LINE we can probably never get here, probably!
            result = exp(l);
         }
         else
            result *= exp(l);
         BOOST_MATH_INSTRUMENT_VARIABLE(result);
      }
      else
      {
         // Second base near 1 only:
         T l = b * BOOST_MATH_NAMESPACE::log1p(l2, pol)
            + a * log((x * cgh) / agh);
         if((l <= tools::log_min_value<T>()) || (l >= tools::log_max_value<T>()))
         {
            l += log(result);
            if(l >= tools::log_max_value<T>())
               return policies::raise_overflow_error<T>(function, nullptr, pol);  // LCOV_EXCL_LINE we can probably never get here, probably!
            result = exp(l);
         }
         else
            result *= exp(l);
         BOOST_MATH_INSTRUMENT_VARIABLE(result);
      }
   }
   else
   {
      // general case:
      T b1 = (x * cgh) / agh;
      T b2 = (y * cgh) / bgh;
      l1 = a * log(b1);
      l2 = b * log(b2);
      BOOST_MATH_INSTRUMENT_VARIABLE(b1);
      BOOST_MATH_INSTRUMENT_VARIABLE(b2);
      BOOST_MATH_INSTRUMENT_VARIABLE(l1);
      BOOST_MATH_INSTRUMENT_VARIABLE(l2);
      if((l1 >= tools::log_max_value<T>())
         || (l1 <= tools::log_min_value<T>())
         || (l2 >= tools::log_max_value<T>())
         || (l2 <= tools::log_min_value<T>())
         )
      {
         // Oops, under/overflow, sidestep if we can:
         if(a < b)
         {
            T p1 = pow(b2, b / a);
            // A p1 far enough into the subnormals has lost more precision than the logs below:
            T l3 = (b1 != 0) && (p1 >= subnormal_limit) ? (a * (log(b1) + log(p1))) : tools::max_value<T>(); // arbitrary large value if the logs would fail!
            if((l3 < tools::log_max_value<T>())
               && (l3 > tools::log_min_value<T>()))
            {
               result *= pow(p1 * b1, a);
            }
            else
            {
               l2 += l1 + log(result);
               if(l2 >= tools::log_max_value<T>())
                  return policies::raise_overflow_error<T>(function, nullptr, pol);  // LCOV_EXCL_LINE we can probably never get here, probably!
               result = exp(l2);
            }
         }
         else
         {
            // This protects against spurious overflow in a/b:
            T p1 = (b1 < 1) && (b < 1) && (tools::max_value<T>() * b < a) ? static_cast<T>(0) : static_cast<T>(pow(b1, a / b));
            // A p1 far enough into the subnormals has lost more precision than the logs below:
            T l3 = (p1 >= subnormal_limit) && (b2 != 0) ? (log(p1) + log(b2)) * b : tools::max_value<T>();  // arbitrary large value if the logs would fail!
            if((l3 < tools::log_max_value<T>())
               && (l3 > tools::log_min_value<T>()))
            {
               result *= pow(p1 * b2, b);
            }
            else if(result != 0)  // we can elude the calculation below if we're already going to be zero
            {
               l2 += l1 + log(result);
               if(l2 >= tools::log_max_value<T>())
                  return policies::raise_overflow_error<T>(function, nullptr, pol);  // LCOV_EXCL_LINE we can probably never get here, probably!
               result = exp(l2);
            }
         }
         BOOST_MATH_INSTRUMENT_VARIABLE(result);
      }
      else
      {
         // finally the normal case:
         result *= pow(b1, a) * pow(b2, b);
         BOOST_MATH_INSTRUMENT_VARIABLE(result);
      }
   }

   BOOST_MATH_INSTRUMENT_VARIABLE(result);

   if (0 == result)
   {
      if ((a > 1) && (x == 0))
         return result;  // true zero LCOV_EXCL_LINE we can probably never get here
      if ((b > 1) && (y == 0))
         return result; // true zero LCOV_EXCL_LINE we can probably never get here
      return BOOST_MATH_NAMESPACE::policies::raise_underflow_error<T>(function, nullptr, pol);
   }

   return result;
}
//
// Compute the leading power terms in the incomplete Beta:
//
// (x^a)(y^b)/Beta(a,b) when normalised, and
// (x^a)(y^b) otherwise.
//
// Almost all of the error in the incomplete beta comes from this
// function: particularly when a and b are large. Computing large
// powers are *hard* though, and using logarithms just leads to
// horrendous cancellation errors.
//
// This version is generic, slow, and does not use the Lanczos approximation.
//
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_power_terms(T a,
                        T b,
                        T x,
                        T y,
                        const BOOST_MATH_NAMESPACE::lanczos::undefined_lanczos& l,
                        bool normalised,
                        const Policy& pol,
                        T prefix = 1,
                        const char* = "boost::math::ibeta<%1%>(%1%, %1%, %1%)")
{
   BOOST_MATH_STD_USING
   if(!normalised)
   {
      return prefix * ibeta_unnormalised_power_terms(a, b, x, y);
   }

   T c = a + b;

   const T min_sterling = minimum_argument_for_bernoulli_recursion<T>();

   long shift_a = 0;
   long shift_b = 0;

   if (a < min_sterling)
      shift_a = 1 + ltrunc(min_sterling - a);
   if (b < min_sterling)
      shift_b = 1 + ltrunc(min_sterling - b);

   if ((shift_a == 0) && (shift_b == 0))
   {
      T scale = prefix * scaled_tgamma_no_lanczos(c, pol) / (scaled_tgamma_no_lanczos(a, pol) * scaled_tgamma_no_lanczos(b, pol));
      //
      // Near the mean the bases x c / a and y c / b are close to 1, and pow of them rounds to a relative
      // error of about eps max(a, b), O(1) once a, b ~ 1 / eps.  With d = x c - a = b - y c, found exactly
      // from the smaller of x and y and the rounding error of c, the bases are 1 + d / a and 1 - d / b,
      // and the d terms of the exponent cancel exactly, leaving a log1pmx(d / a) + b log1pmx(-d / b):
      //
      T c_err = two_sum_error(a, b, c);
      T ph, pl;
      two_product<T> product;
      product(x <= y ? x : y, c, ph, pl);  // ph is fma(x, c, 0), which contraction can't fuse into ph - a
      T d = x <= y ? T((ph - a) + (pl + x * c_err)) : T(-((ph - b) + (pl + y * c_err)));
      T u1 = d / a;
      T u2 = -d / b;
      if (BOOST_MATH_GPU_SAFE_MAX(fabs(u1), fabs(u2)) < 0.5)
      {
         T log_term = a * BOOST_MATH_NAMESPACE::log1pmx(u1, pol) + b * BOOST_MATH_NAMESPACE::log1pmx(u2, pol);
         return log_term > tools::log_min_value<T>() ? T(exp(log_term) * scale) : T(exp(log_term + log(scale)));
      }
      T power1, power2;
      bool need_logs = false;
      if (a < b)
      {
         BOOST_MATH_IF_CONSTEXPR(BOOST_MATH_NAMESPACE::numeric_limits<T>::has_infinity)
         {
            power1 = pow((x * y * c * c) / (a * b), a);
            power2 = pow((y * c) / b, b - a);
         }
         else
         {
            // We calculate these logs purely so we can check for overflow in the power functions
            T l1 = log((x * y * c * c) / (a * b));
            T l2 = log((y * c) / b);
            if ((l1 * a > tools::log_min_value<T>()) && (l1 * a < tools::log_max_value<T>()) && (l2 * (b - a) < tools::log_max_value<T>()) && (l2 * (b - a) > tools::log_min_value<T>()))
            {
               power1 = pow((x * y * c * c) / (a * b), a);
               power2 = pow((y * c) / b, b - a);
            }
            else
            {
               need_logs = true;
            }
         }
      }
      else
      {
         BOOST_MATH_IF_CONSTEXPR(BOOST_MATH_NAMESPACE::numeric_limits<T>::has_infinity)
         {
            power1 = pow((x * y * c * c) / (a * b), b);
            power2 = pow((x * c) / a, a - b);
         }
         else
         {
            // We calculate these logs purely so we can check for overflow in the power functions
            T l1 = log((x * y * c * c) / (a * b)) * b;
            T l2 = log((x * c) / a) * (a - b);
            if ((l1 * a > tools::log_min_value<T>()) && (l1 * a < tools::log_max_value<T>()) && (l2 * (b - a) < tools::log_max_value<T>()) && (l2 * (b - a) > tools::log_min_value<T>()))
            {
               power1 = pow((x * y * c * c) / (a * b), b);
               power2 = pow((x * c) / a, a - b);
            }
            else
               need_logs = true;
         }
      }
      BOOST_MATH_IF_CONSTEXPR(BOOST_MATH_NAMESPACE::numeric_limits<T>::has_infinity)
      {
         if (!(BOOST_MATH_NAMESPACE::isnormal)(power1) || !(BOOST_MATH_NAMESPACE::isnormal)(power2))
         {
            need_logs = true;
         }
      }
      if (need_logs)
      {
         // Away from the mean (handled above) there is no logarithmic cancellation to avoid:
         power1 = exp(log(x * c / a) * a + log(y * c / b) * b);
         power2 = 1;
      }
      return power1 * power2 * scale;
   }

   T power1 = pow(x, a);
   T power2 = pow(y, b);
   T bet = beta_imp(a, b, l, pol);

   if(!(BOOST_MATH_NAMESPACE::isnormal)(power1) || !(BOOST_MATH_NAMESPACE::isnormal)(power2) || !(BOOST_MATH_NAMESPACE::isnormal)(bet))
   {
      int shift_c = shift_a + shift_b;
      T result = ibeta_power_terms(T(a + shift_a), T(b + shift_b), x, y, l, normalised, pol, prefix);
      if ((BOOST_MATH_NAMESPACE::isnormal)(result))
      {
         for (int i = 0; i < shift_c; ++i)
         {
            result /= c + i;
               if (i < shift_a)
               {
                  result *= a + i;
                     result /= x;
               }
            if (i < shift_b)
            {
               result *= b + i;
               result /= y;
            }
         }
         return result;  // the prefix went into the call above
      }
      else
      {
         T log_result = log(x) * a + log(y) * b + log(prefix);
         if ((BOOST_MATH_NAMESPACE::isnormal)(bet))
            log_result -= log(bet);
         else
            log_result += BOOST_MATH_NAMESPACE::lgamma(c, pol) - BOOST_MATH_NAMESPACE::lgamma(a, pol) - BOOST_MATH_NAMESPACE::lgamma(b, pol);
         return exp(log_result);
      }
   }
   return prefix * power1 * (power2 / bet);
}

#endif
//
// Series approximation to the incomplete beta:
//
template <class T>
struct ibeta_series_t
{
   typedef T result_type;
   BOOST_MATH_GPU_ENABLED ibeta_series_t(T a_, T b_, T x_, T mult) : result(mult), x(x_), apn(a_), poch(1-b_), n(1) {}
   BOOST_MATH_GPU_ENABLED T operator()()
   {
      T r = result / apn;
      apn += 1;
      result *= poch * x / n;
      ++n;
      poch += 1;
      return r;
   }
private:
   T result, x, apn, poch;
   int n;
};

//
// Sum the series s0 + s() + s() + ...  with Neumaier compensated summation.
// The series is often started from s0 = -1 (to evaluate the complement), where the running sum
// sits on a coarse grid (|sum| >= 1/2) and plain accumulation loses several eps to rounding.
// The compensation term keeps the error of the whole sum to about one rounding.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_series_sum(ibeta_series_t<T>& s, T s0, BOOST_MATH_NAMESPACE::uintmax_t& max_iter, const Policy&)
{
   BOOST_MATH_STD_USING
   const T factor = BOOST_MATH_NAMESPACE::policies::get_epsilon<T, Policy>();
   BOOST_MATH_NAMESPACE::uintmax_t counter = max_iter;
   compensated_sum<T> sum(s0);
   T term;
   do
   {
      term = s();
      sum.add(term);
   }
   while ((abs(factor * sum.sum) < abs(term)) && --counter);
   max_iter = max_iter - counter;
   return sum.value();
}

template <class T, class Lanczos, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_series(T a, T b, T x, T s0, const Lanczos&, bool normalised, T* p_derivative, T y, const Policy& pol)
{
   BOOST_MATH_STD_USING

   T result;

   BOOST_MATH_ASSERT((p_derivative == 0) || normalised);

   if(normalised)
   {
      T c = a + b;

      // incomplete beta power term, combined with the Lanczos approximation:
      T agh = static_cast<T>(a + Lanczos::g() - 0.5f);
      T bgh = static_cast<T>(b + Lanczos::g() - 0.5f);
      T cgh = static_cast<T>(c + Lanczos::g() - 0.5f);
      if ((a < tools::min_value<T>()) || (b < tools::min_value<T>()))
         result = 0;  // denorms cause overflow in the Lanzos series, result will be zero anyway
      else
      {
         T l1 = Lanczos::lanczos_sum_expG_scaled(c);
         T l2 = Lanczos::lanczos_sum_expG_scaled(a);
         T l3 = Lanczos::lanczos_sum_expG_scaled(b);
         if ((l2 > 1) && (l3 > 1) && (tools::max_value<T>() / l2 < l3))
            result = (l1 / l2) / l3;
         else
         result = l1 / (l2 * l3);
      }

      if (!(BOOST_MATH_NAMESPACE::isfinite)(result))
         result = 0;  // LCOV_EXCL_LINE we can probably never get here, covered already above?

      T l1 = log(cgh / bgh) * (b - 0.5f);
      T l2 = log(x * cgh / agh) * a;
      //
      // Check for over/underflow in the power terms:
      //
      if((l1 > tools::log_min_value<T>())
         && (l1 < tools::log_max_value<T>())
         && (l2 > tools::log_min_value<T>())
         && (l2 < tools::log_max_value<T>()))
      {
         if(a * b < bgh * 10)
            result *= exp((b - 0.5f) * BOOST_MATH_NAMESPACE::log1p(a / bgh, pol));
         else
            result *= pow(cgh / bgh, T(b - T(0.5)));
         result *= pow(x * cgh / agh, a);
         result *= sqrt(agh / BOOST_MATH_NAMESPACE::constants::e<T>());

         if(p_derivative)
         {
            *p_derivative = result * pow(y, b);
            BOOST_MATH_ASSERT(*p_derivative >= 0);
         }
      }
      else
      {
         //
         // Oh dear, we need logs, and this *will* cancel:
         //
         if (result != 0)  // elude calculation when result will be zero.
         {
            result = log(result) + l1 + l2 + (log(agh) - 1) / 2;
            if (p_derivative)
               *p_derivative = exp(result + b * log(y));
            result = exp(result);
         }
      }
   }
   else
   {
      // Non-normalised, just compute the power:
      result = pow(x, a);
   }
   if(result < tools::min_value<T>())
      return s0; // Safeguard: series can't cope with denorms.
   ibeta_series_t<T> s(a, b, x, result);
   BOOST_MATH_NAMESPACE::uintmax_t max_iter = policies::get_max_series_iterations<Policy>();
   result = ibeta_series_sum(s, s0, max_iter, pol);
   policies::check_series_iterations<T>("boost::math::ibeta<%1%>(%1%, %1%, %1%) in ibeta_series (with lanczos)", max_iter, pol);
   return result;
}
//
// Incomplete Beta series again, this time without Lanczos support:
//
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_series(T a, T b, T x, T s0, const BOOST_MATH_NAMESPACE::lanczos::undefined_lanczos& l, bool normalised, T* p_derivative, T y, const Policy& pol)
{
   BOOST_MATH_STD_USING

   T result;
   BOOST_MATH_ASSERT((p_derivative == 0) || normalised);

   if(normalised)
   {
      const T min_sterling = minimum_argument_for_bernoulli_recursion<T>();

      long shift_a = 0;
      long shift_b = 0;

      if (a < min_sterling)
         shift_a = 1 + ltrunc(min_sterling - a);
      if (b < min_sterling)
         shift_b = 1 + ltrunc(min_sterling - b);

      T c = a + b;

      if ((shift_a == 0) && (shift_b == 0))
      {
         result = pow(x * c / a, a) * pow(c / b, b) * scaled_tgamma_no_lanczos(c, pol) / (scaled_tgamma_no_lanczos(a, pol) * scaled_tgamma_no_lanczos(b, pol));
      }
      else if ((a < 1) && (b > 1))
         result = pow(x, a) / (BOOST_MATH_NAMESPACE::tgamma(a, pol) * BOOST_MATH_NAMESPACE::tgamma_delta_ratio(b, a, pol));
      else
      {
         T power = pow(x, a);
         T bet = beta_imp(a, b, l, pol);
         if (!(BOOST_MATH_NAMESPACE::isnormal)(power) || !(BOOST_MATH_NAMESPACE::isnormal)(bet))
         {
            result = exp(a * log(x) + BOOST_MATH_NAMESPACE::lgamma(c, pol) - BOOST_MATH_NAMESPACE::lgamma(a, pol) - BOOST_MATH_NAMESPACE::lgamma(b, pol));
         }
         else
            result = power / bet;
      }
      if(p_derivative)
      {
         *p_derivative = result * pow(y, b);
         BOOST_MATH_ASSERT(*p_derivative >= 0);
      }
   }
   else
   {
      // Non-normalised, just compute the power:
      result = pow(x, a);
   }
   if(result < tools::min_value<T>())
      return s0; // Safeguard: series can't cope with denorms.
   ibeta_series_t<T> s(a, b, x, result);
   BOOST_MATH_NAMESPACE::uintmax_t max_iter = policies::get_max_series_iterations<Policy>();
   result = ibeta_series_sum(s, s0, max_iter, pol);
   policies::check_series_iterations<T>("boost::math::ibeta<%1%>(%1%, %1%, %1%) in ibeta_series (without lanczos)", max_iter, pol);
   return result;
}
#endif
//
// Continued fraction for the incomplete beta:
//
template <class T>
struct ibeta_fraction2_t
{
   typedef BOOST_MATH_NAMESPACE::pair<T, T> result_type;

   BOOST_MATH_GPU_ENABLED ibeta_fraction2_t(T a_, T b_, T x_, T y_) : a(a_), b(b_), x(x_), y(y_), m(0) {}

   BOOST_MATH_GPU_ENABLED result_type operator()()
   {
      return term(m++);
   }

   // The n'th numerator and denominator of the fraction:
   BOOST_MATH_GPU_ENABLED result_type term(int n) const
   {
      T denom = (a + 2 * n - 1);
      T aN = (n * (a + n - 1) / denom) * ((a + b + n - 1) / denom) * (b - n) * x * x;

      T bN = static_cast<T>(n);
      bN += (n * (b - n) * x) / (a + 2*n - 1);
      bN += ((a + n) * (a * y - b * x + 1 + n *(2 - x))) / (a + 2*n + 1);

      return BOOST_MATH_NAMESPACE::make_pair(aN, bN);
   }

private:
   T a, b, x, y;
   int m;
};
//
// Value of the continued fraction, and the number of terms used in max_terms.  The forward (Lentz)
// evaluation multiplies together one factor per term and their rounding errors add up to several eps, and
// it stops as soon as one factor is within eps of one, which can leave a tail of several eps when the
// fraction converges slowly.  So once we know how many terms are needed, evaluate again from the tail,
// from twice as many terms, which damps the rounding errors.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T ibeta_fraction2_value(T a, T b, T x, T y, BOOST_MATH_NAMESPACE::uintmax_t& max_terms, const Policy&)
{
   ibeta_fraction2_t<T> f(a, b, x, y);
   BOOST_MATH_NAMESPACE::uintmax_t limit = max_terms;
   T fract = BOOST_MATH_NAMESPACE::tools::continued_fraction_b(f, BOOST_MATH_NAMESPACE::policies::get_epsilon<T, Policy>(), max_terms);
   if(max_terms < limit / 2)
   {
      BOOST_MATH_NAMESPACE::uintmax_t terms = 2 * max_terms;
      T tail = 0;
      for(BOOST_MATH_NAMESPACE::uintmax_t m = terms; m > 0; --m)
      {
         BOOST_MATH_NAMESPACE::pair<T, T> t = f.term(static_cast<int>(m));
         tail = t.first / (t.second + tail);
      }
      T refined = f.term(0).second + tail;
      if((BOOST_MATH_NAMESPACE::isfinite)(refined))
         fract = refined;
   }
   return fract;
}
//
// Evaluate the incomplete beta via the continued fraction representation:
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T ibeta_fraction2(T a, T b, T x, T y, const Policy& pol, bool normalised, T* p_derivative)
{
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;
   BOOST_MATH_STD_USING
   T result = ibeta_power_terms(a, b, x, y, lanczos_type(), normalised, pol);
   if(p_derivative)
   {
      *p_derivative = result;
      BOOST_MATH_ASSERT(*p_derivative >= 0);
   }
   if(result == 0)
      return result;

   BOOST_MATH_NAMESPACE::uintmax_t max_terms = BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>();
   T fract = ibeta_fraction2_value(a, b, x, y, max_terms, pol);
   BOOST_MATH_NAMESPACE::policies::check_series_iterations<T>("boost::math::ibeta", max_terms, pol);
   BOOST_MATH_INSTRUMENT_VARIABLE(fract);
   BOOST_MATH_INSTRUMENT_VARIABLE(result);
   return result / fract;
}
//
// The complement of ibeta_series: (normalised ? 1 : beta(a, b)) - ibeta_series(a, b, x).  The series has
// the rounding error of its prefix, a few eps, which the subtraction multiplies by S / (1 - S).  So when
// S > 1/2 and x is not small, compute the complement itself, from the continued fraction for the same
// function with a and b (and x and y) exchanged.  Its rounding errors grow like 1 / sqrt(x) as that
// fraction becomes degenerate at y = 1 - x near 1, which is why it is only used for x >= 0.02, where
// it takes about 60 terms.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_series_complement(T a, T b, T x, bool normalised, T* p_derivative, T y, const Policy& pol)
{
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;
   T s = ibeta_series(a, b, x, T(0), lanczos_type(), normalised, p_derivative, y, pol);
   if(normalised && (s > 0.5f) && (x >= 0.02f))
      return ibeta_fraction2(b, a, y, x, pol, true, static_cast<T*>(nullptr));
   return (normalised ? T(1) : BOOST_MATH_NAMESPACE::beta(a, b, pol)) - s;
}
//
// Computes the difference between ibeta(a,b,x) and ibeta(a+k,b,x):
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_a_step(T a, T b, T x, T y, int k, const Policy& pol, bool normalised, T* p_derivative)
{
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;

   BOOST_MATH_INSTRUMENT_VARIABLE(k);

   T prefix = ibeta_power_terms(a, b, x, y, lanczos_type(), normalised, pol);
   if(p_derivative)
   {
      *p_derivative = prefix;
      BOOST_MATH_ASSERT(*p_derivative >= 0);
   }
   prefix /= a;
   if(prefix == 0)
      return prefix;
   T sum = 1;
   T term = 1;
   // series summation from 0 to k-1:
   for(int i = 0; i < k-1; ++i)
   {
      term *= (a+b+i) * x / (a+i+1);
      sum += term;
   }
   prefix *= sum;

   return prefix;
}

//
// This function is only needed for the non-regular incomplete beta,
// it computes the delta in:
// beta(a,b,x) = prefix + delta * beta(a+k,b,x)
// it is currently only called for small k.
//
template <class T>
BOOST_MATH_GPU_ENABLED inline T rising_factorial_ratio(T a, T b, int k)
{
   // calculate:
   // (a)(a+1)(a+2)...(a+k-1)
   // _______________________
   // (b)(b+1)(b+2)...(b+k-1)

   // This is only called with small k, for large k
   // it is grossly inefficient, do not use outside it's
   // intended purpose!!!
   BOOST_MATH_INSTRUMENT_VARIABLE(k);
   BOOST_MATH_ASSERT(k > 0);

   T result = 1;
   for(int i = 0; i < k; ++i)
      result *= (a+i) / (b+i);
   return result;
}
//
// Routine for a > 15, b < 1
//
// Begin by figuring out how large our table of Pn's should be,
// quoted accuracies are "guesstimates" based on empirical observation.
// Note that the table size should never exceed the size of our
// tables of factorials.
//
template <class T>
struct Pn_size
{
   // This is likely to be enough for ~35-50 digit accuracy
   // but it's hard to quantify exactly:
   #ifndef BOOST_MATH_HAS_NVRTC
   static constexpr unsigned value =
      ::BOOST_MATH_NAMESPACE::max_factorial<T>::value >= 100 ? 50
   : ::BOOST_MATH_NAMESPACE::max_factorial<T>::value >= ::BOOST_MATH_NAMESPACE::max_factorial<double>::value ? 30
   : ::BOOST_MATH_NAMESPACE::max_factorial<T>::value >= ::BOOST_MATH_NAMESPACE::max_factorial<float>::value ? 15 : 1;
   static_assert(::BOOST_MATH_NAMESPACE::max_factorial<T>::value >= ::BOOST_MATH_NAMESPACE::max_factorial<float>::value, "Type does not provide for 35-50 digits of accuracy.");
   #else
   static constexpr unsigned value = 0; // Will never be called
   #endif
};
template <>
struct Pn_size<float>
{
   static constexpr unsigned value = 15; // ~8-15 digit accuracy
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
   static_assert(::BOOST_MATH_NAMESPACE::max_factorial<float>::value >= 30, "Type does not provide for 8-15 digits of accuracy.");
#endif
};
template <>
struct Pn_size<double>
{
   static constexpr unsigned value = 30; // 16-20 digit accuracy
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
   static_assert(::BOOST_MATH_NAMESPACE::max_factorial<double>::value >= 60, "Type does not provide for 16-20 digits of accuracy.");
#endif
};
template <>
struct Pn_size<long double>
{
   static constexpr unsigned value = 50; // ~35-50 digit accuracy
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
   static_assert(::BOOST_MATH_NAMESPACE::max_factorial<long double>::value >= 100, "Type does not provide for ~35-50 digits of accuracy");
#endif
};

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T beta_small_b_large_a_series(T a, T b, T x, T y, T s0, T mult, const Policy& pol, bool normalised)
{
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;
   BOOST_MATH_STD_USING
   //
   // This is DiDonato and Morris's BGRAT routine, see Eq's 9 through 9.6.
   //
   // Some values we'll need later, these are Eq 9.1:
   //
   T bm1 = b - 1;
   T t = a + bm1 / 2;
   T lx, u;  // LCOV_EXCL_LINE
   if(y < 0.35)
      lx = BOOST_MATH_NAMESPACE::log1p(-y, pol);
   else
      lx = log(x);
   u = -t * lx;
   // and from from 9.2:
   T prefix;  // LCOV_EXCL_LINE
   T h = regularised_gamma_prefix(b, u, pol, lanczos_type());
   if(h <= tools::min_value<T>())
      return s0;
   if(normalised)
   {
      prefix = h / BOOST_MATH_NAMESPACE::tgamma_delta_ratio(a, b, pol);
      prefix /= pow(t, b);
   }
   else
   {
      prefix = full_igamma_prefix(b, u, pol) / pow(t, b);
   }
   prefix *= mult;
   //
   // now we need the quantity Pn, unfortunately this is computed
   // recursively, and requires a full history of all the previous values
   // so no choice but to declare a big table and hope it's big enough...
   //
   T p[ ::BOOST_MATH_NAMESPACE::detail::Pn_size<T>::value ] = { 1 };  // see 9.3.
   //
   // Now an initial value for J, see 9.6:
   //
   T j = BOOST_MATH_NAMESPACE::gamma_q(b, u, pol) / h;
   //
   // Now we can start to pull things together and evaluate the sum in Eq 9:
   //
   // The sum is often started from s0 = -1, when the first term is of order one and each later term
   // is rounded onto a coarse grid, so keep their rounding errors in comp (Neumaier summation):
   compensated_sum<T> sum(s0);
   sum.add(prefix * j);  // Value at N = 0
   // some variables we'll need:
   unsigned tnp1 = 1; // 2*N+1
   T lx2 = lx / 2;
   lx2 *= lx2;
   T lxp = 1;
   T t4 = 4 * t * t;
   T b2n = b;

   for(unsigned n = 1; n < sizeof(p)/sizeof(p[0]); ++n)
   {
      /*
      // debugging code, enable this if you want to determine whether
      // the table of Pn's is large enough...
      //
      static int max_count = 2;
      if(n > max_count)
      {
         max_count = n;
         std::cerr << "Max iterations in BGRAT was " << n << std::endl;
      }
      */
      //
      // begin by evaluating the next Pn from Eq 9.4:
      //
      tnp1 += 2;
      p[n] = 0;
      T mbn = b - n;
      unsigned tmp1 = 3;
      for(unsigned m = 1; m < n; ++m)
      {
         mbn = m * b - n;
         p[n] += mbn * p[n-m] / BOOST_MATH_NAMESPACE::unchecked_factorial<T>(tmp1);
         tmp1 += 2;
      }
      p[n] /= n;
      p[n] += bm1 / BOOST_MATH_NAMESPACE::unchecked_factorial<T>(tnp1);
      //
      // Now we want Jn from Jn-1 using Eq 9.6:
      //
      j = (b2n * (b2n + 1) * j + (u + b2n + 1) * lxp) / t4;
      lxp *= lx2;
      b2n += 2;
      //
      // pull it together with Eq 9:
      //
      T r = prefix * p[n] * j;
      sum.add(r);
      // r is always small:
      BOOST_MATH_ASSERT(tools::max_value<T>() * tools::epsilon<T>() > fabs(r));
      if(fabs(r / tools::epsilon<T>()) < fabs(sum.sum))
         break;
   }
   return sum.value();
} // template <class T, class Lanczos>T beta_small_b_large_a_series(T a, T b, T x, T y, T s0, T mult, const Lanczos& l, bool normalised)

//
// For integer arguments we can relate the incomplete beta to the
// complement of the binomial distribution cdf and use this finite sum.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T binomial_ccdf(T n, T k, T x, T y, const Policy& pol)
{
   BOOST_MATH_STD_USING // ADL of std names

   //
   // When x is close to 1 it is y = 1 - x that is known accurately, and
   // pow(x, n) would amplify the rounding error in x by a factor of n:
   //
   T result = (y < T(0.5)) ? T(exp(n * BOOST_MATH_NAMESPACE::log1p(-y, pol))) : T(pow(x, n));

   if(result > tools::min_value<T>())
   {
      T term = result;
      for(unsigned i = itrunc(T(n - 1)); i > k; --i)
      {
         term *= ((i + 1) * y) / ((n - i) * x);
         result += term;
      }
   }
   else
   {
      // First term underflows so we need to start at the mode of the
      // distribution and work outwards:
      int start = itrunc(n * x);
      if(start <= k + 1)
         start = itrunc(k + 2);
      //
      // The term x^i y^(n-i) C(n, i).  The binomial coefficient is large and the power of y is not very
      // small (n - i < b), but x^i can underflow, or be denormal and have lost most of its digits, while
      // the term is still a normal number.  So split x^i in two, and multiply the coefficient in between:
      //
      auto binomial_term = [&](unsigned i)
      {
         return static_cast<T>(pow(x, T(i / 2)) * (pow(y, n - T(i)) * BOOST_MATH_NAMESPACE::binomial_coefficient<T>(itrunc(n), i, pol)) * pow(x, T(i - i / 2)));
      };
      result = binomial_term(start);
      if(result == 0)
      {
         // OK, starting slightly above the mode didn't work,
         // we'll have to sum all the terms the old fashioned way.
         // Very hard to get here, possibly only when exponent
         // range is very limited (as with type float):
         // LCOV_EXCL_START
         for(unsigned i = itrunc(n); i > k; --i)
         {
            result += binomial_term(i);
         }
         // LCOV_EXCL_STOP
      }
      else
      {
         T term = result;
         T start_term = result;
         for(unsigned i = start - 1; i > k; --i)
         {
            term *= ((i + 1) * y) / ((n - i) * x);
            result += term;
         }
         term = start_term;
         for(unsigned i = start + 1; i <= n; ++i)
         {
            term *= (n - i + 1) * x / (i * y);
            result += term;
         }
      }
   }

   return result;
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_large_ab(T a, T b, T x, T y, bool invert, bool normalised, const Policy& pol)
{
   //
   // Large arguments, symetric case, see https://dlmf.nist.gov/8.18
   //
   BOOST_MATH_STD_USING

   T x0 = a / (a + b);
   T y0 = b / (a + b);

   // Expand nu about x0
   T nu = 0;
   for (int i=2; i<5; i++)
   {
      nu += pow(x-x0, i) / i * (pow(x0, -(i-1)) - pow(x0-1, -(i-1))) * pow(-1, i+1);
   }
   // Calculate the next term in the series
   T remainder = pow(x-x0, 5) / 5 * (pow(x0, -4) - pow(x0-1, 4));

   // If the remainder is large, then fall back to using the log formula
   if (remainder >= tools::forth_root_epsilon<T>()){
      nu = x0 * log(x / x0) + y0 * log(y / y0);
   }
   //
   // Above compution is unstable, force nu to zero if
   // something went wrong:
   //
   if ((nu > 0) || (x == x0) || (y == y0))
      nu = 0;
   nu = sqrt(-2 * nu);
   //
   // As per https://dlmf.nist.gov/8.18#E10 we need to make sure we have the correct root:
   //
   if ((nu != 0) && (nu / (x - x0) < 0))
      nu = -nu;
   //
   // The correction term in https://dlmf.nist.gov/8.18#E9 is badly unstable, and often
   // makes the compution worse not better, we exclude it for now:
   /*
   T c0 = 0;

   if (nu != 0)
   {
      c0 = 1 / nu;
      T lim = fabs(10 * tools::epsilon<T>() * c0);
      c0 -= sqrt(x0 * y0) / (x - x0);
      if(fabs(c0) < lim)
         c0 = (1 - 2 * x0) / (3 * sqrt(x0 * y0));
      else
         c0 *= exp(a * log(x / x0) + b * log(y / y0));
      c0 /= sqrt(constants::two_pi<T>() * (a + b));
   }
   else
   {
      c0 = (1 - 2 * x0) / (3 * sqrt(x0 * y0));
      c0 /= sqrt(constants::two_pi<T>() * (a + b));
   }
   */
   T mul = 1;
   if (!normalised)
      mul = BOOST_MATH_NAMESPACE::beta(a, b, pol);
   // T log_erf_remainder = -0.5 * log(2 * constants::pi<T>() * (a+b)) + a * log(x / x0) + b * log((1-x) / (1-x0)) + log(abs(1/nu - sqrt(x0 * (1-x0)) / (x-x0)));
   return mul * ((invert ? T((1 + BOOST_MATH_NAMESPACE::erf(-nu * sqrt((a + b) / 2), pol)) / 2) : T(BOOST_MATH_NAMESPACE::erfc(-nu * sqrt((a + b) / 2), pol) / 2)));
}



//
// The incomplete beta function implementation:
// This is just a big bunch of spaghetti code to divide up the
// input range and select the right implementation method for
// each domain:
//

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_imp(T a, T b, T x, const Policy& pol, bool inv, bool normalised, T* p_derivative)
{
   constexpr auto function = "boost::math::ibeta<%1%>(%1%, %1%, %1%)";
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;
   BOOST_MATH_STD_USING // for ADL of std math functions.

   BOOST_MATH_INSTRUMENT_VARIABLE(a);
   BOOST_MATH_INSTRUMENT_VARIABLE(b);
   BOOST_MATH_INSTRUMENT_VARIABLE(x);
   BOOST_MATH_INSTRUMENT_VARIABLE(inv);
   BOOST_MATH_INSTRUMENT_VARIABLE(normalised);

   bool invert = inv;
   T fract;
   T y = 1 - x;

   BOOST_MATH_ASSERT((p_derivative == 0) || normalised);

   if(!(BOOST_MATH_NAMESPACE::isfinite)(a))
      return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be finite (got a=%1%).", a, pol);
   if(!(BOOST_MATH_NAMESPACE::isfinite)(b))
      return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be finite (got b=%1%).", b, pol);
   if (!(0 <= x && x <= 1))
      return policies::raise_domain_error<T>(function, "The argument x to the incomplete beta function must be in [0,1] (got x=%1%).", x, pol);

   if(p_derivative)
      *p_derivative = -1; // value not set.

   if(normalised)
   {
      if(a < 0)
         return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be >= zero (got a=%1%).", a, pol);
      if(b < 0)
         return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be >= zero (got b=%1%).", b, pol);
      // extend to a few very special cases:
      if(a == 0)
      {
         if(b == 0)
            return policies::raise_domain_error<T>(function, "The arguments a and b to the incomplete beta function cannot both be zero, with x=%1%.", x, pol);
         if(b > 0)
            return static_cast<T>(inv ? 0 : 1);
      }
      else if(b == 0)
      {
         if(a > 0)
            return static_cast<T>(inv ? 1 : 0);
      }
   }
   else
   {
      if(a <= 0)
         return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be greater than zero (got a=%1%).", a, pol);
      if(b <= 0)
         return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be greater than zero (got b=%1%).", b, pol);
   }

   if(x == 0)
   {
      if(p_derivative)
      {
         *p_derivative = (a == 1) ? (T)1 : (a < 1) ? T(tools::max_value<T>() / 2) : T(tools::min_value<T>() * 2);
      }
      return (invert ? (normalised ? T(1) : BOOST_MATH_NAMESPACE::beta(a, b, pol)) : T(0));
   }
   if(x == 1)
   {
      if(p_derivative)
      {
         *p_derivative = (b == 1) ? T(1) : (b < 1) ? T(tools::max_value<T>() / 2) : T(tools::min_value<T>() * 2);
      }
      return (invert == 0 ? (normalised ? 1 : BOOST_MATH_NAMESPACE::beta(a, b, pol)) : 0);
   }
   if((a == 0.5f) && (b == 0.5f))
   {
      // We have an arcsine distribution:
      if(p_derivative)
      {
         *p_derivative = 1 / (constants::pi<T>() * sqrt(y * x));
      }
      T p;  // LCOV_EXCL_LINE
      if (invert)
      {
          p = (y < 0.75) ? T(asin(sqrt(y)) / constants::half_pi<T>()) : T(1 - asin(sqrt(x)) / constants::half_pi<T>());
      }
      else
      {
          p = (x > 0.75) ? T(1 - asin(sqrt(y)) / constants::half_pi<T>()) : T(asin(sqrt(x)) / constants::half_pi<T>());
      }
      if(!normalised)
         p *= constants::pi<T>();
      return p;
   }
   if(a == 1)
   {
      BOOST_MATH_GPU_SAFE_SWAP(a, b);
      BOOST_MATH_GPU_SAFE_SWAP(x, y);
      invert = !invert;
   }
   if(b == 1)
   {
      //
      // Special case see: http://functions.wolfram.com/GammaBetaErf/BetaRegularized/03/01/01/
      //
      if(a == 1)
      {
         if(p_derivative)
            *p_derivative = 1;
         return invert ? y : x;
      }

      if(p_derivative)
      {
         // As for p below: x may be 1 - y with y too small to survive the rounding.
         *p_derivative = y < 0.5 ? T(a * exp((a - 1) * BOOST_MATH_NAMESPACE::log1p(-y, pol))) : T(a * pow(x, a - 1));
      }
      T p;  // LCOV_EXCL_LINE
      if(y < 0.5)
         p = invert ? T(-BOOST_MATH_NAMESPACE::expm1(a * BOOST_MATH_NAMESPACE::log1p(-y, pol), pol)) : T(exp(a * BOOST_MATH_NAMESPACE::log1p(-y, pol)));
      else
         p = invert ? T(-BOOST_MATH_NAMESPACE::powm1(x, a, pol)) : T(pow(x, a));
      if(!normalised)
         p /= a;
      return p;
   }

   if(BOOST_MATH_GPU_SAFE_MIN(a, b) <= 1)
   {
      if(x > 0.5)
      {
         BOOST_MATH_GPU_SAFE_SWAP(a, b);
         BOOST_MATH_GPU_SAFE_SWAP(x, y);
         invert = !invert;
         BOOST_MATH_INSTRUMENT_VARIABLE(invert);
      }
      if(BOOST_MATH_GPU_SAFE_MAX(a, b) <= 1)
      {
         // Both a,b < 1:
         if((a >= BOOST_MATH_GPU_SAFE_MIN(T(0.2), b)) || (pow(x, a) <= 0.9))
         {
            if(!invert)
            {
               fract = ibeta_series(a, b, x, T(0), lanczos_type(), normalised, p_derivative, y, pol);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
            }
            else
            {
               invert = false;
               fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y, pol);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
            }
         }
         else
         {
            BOOST_MATH_GPU_SAFE_SWAP(a, b);
            BOOST_MATH_GPU_SAFE_SWAP(x, y);
            invert = !invert;
            if(y >= 0.3)
            {
               if(!invert)
               {
                  fract = ibeta_series(a, b, x, T(0), lanczos_type(), normalised, p_derivative, y, pol);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
               else
               {
                  invert = false;
                  fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y, pol);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
            }
            else
            {
               // Sidestep on a, and then use the series representation:
               T prefix;  // LCOV_EXCL_LINE
               if(!normalised)
               {
                  prefix = rising_factorial_ratio(T(a+b), a, 20);
               }
               else
               {
                  prefix = 1;
               }
               fract = ibeta_a_step(a, b, x, y, 20, pol, normalised, p_derivative);
               if(!invert)
               {
                  fract = beta_small_b_large_a_series(T(a + 20), b, x, y, fract, prefix, pol, normalised);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
               else
               {
                  fract -= (normalised ? 1 : BOOST_MATH_NAMESPACE::beta(a, b, pol));
                  invert = false;
                  fract = -beta_small_b_large_a_series(T(a + 20), b, x, y, fract, prefix, pol, normalised);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
            }
         }
      }
      else
      {
         // One of a, b < 1 only:
         if((b <= 1) || ((x < 0.1) && (pow(b * x, a) <= 0.7)))
         {
            if(!invert)
            {
               fract = ibeta_series(a, b, x, T(0), lanczos_type(), normalised, p_derivative, y, pol);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
            }
            else
            {
               invert = false;
               fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y, pol);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
            }
         }
         else
         {
            BOOST_MATH_GPU_SAFE_SWAP(a, b);
            BOOST_MATH_GPU_SAFE_SWAP(x, y);
            invert = !invert;

            if(y >= 0.3)
            {
               if(!invert)
               {
                  fract = ibeta_series(a, b, x, T(0), lanczos_type(), normalised, p_derivative, y, pol);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
               else
               {
                  invert = false;
                  fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y, pol);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
            }
            else if(a >= 15)
            {
               if(!invert)
               {
                  fract = beta_small_b_large_a_series(a, b, x, y, T(0), T(1), pol, normalised);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
               else
               {
                  fract = -(normalised ? 1 : BOOST_MATH_NAMESPACE::beta(a, b, pol));
                  invert = false;
                  fract = -beta_small_b_large_a_series(a, b, x, y, fract, T(1), pol, normalised);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
            }
            else
            {
               // Sidestep to improve errors:
               T prefix;  // LCOV_EXCL_LINE
               if(!normalised)
               {
                  prefix = rising_factorial_ratio(T(a+b), a, 20);
               }
               else
               {
                  prefix = 1;
               }
               fract = ibeta_a_step(a, b, x, y, 20, pol, normalised, p_derivative);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               if(!invert)
               {
                  fract = beta_small_b_large_a_series(T(a + 20), b, x, y, fract, prefix, pol, normalised);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
               else
               {
                  fract -= (normalised ? 1 : BOOST_MATH_NAMESPACE::beta(a, b, pol));
                  invert = false;
                  fract = -beta_small_b_large_a_series(T(a + 20), b, x, y, fract, prefix, pol, normalised);
                  BOOST_MATH_INSTRUMENT_VARIABLE(fract);
               }
            }
         }
      }
   }
   else
   {
      // Both a,b >= 1:
      T lambda;  // LCOV_EXCL_LINE
      if(a < b)
      {
         lambda = a - (a + b) * x;
      }
      else
      {
         lambda = (a + b) * y - b;
      }
      if(lambda < 0)
      {
         BOOST_MATH_GPU_SAFE_SWAP(a, b);
         BOOST_MATH_GPU_SAFE_SWAP(x, y);
         invert = !invert;
         BOOST_MATH_INSTRUMENT_VARIABLE(invert);
      }

      if(b < 40)
      {
         if((floor(a) == a) && (floor(b) == b) && (a < static_cast<T>((BOOST_MATH_NAMESPACE::numeric_limits<int>::max)() - 100)) && (y != 1))
         {
            // relate to the binomial distribution and use a finite sum:
            T k = a - 1;
            T n = b + k;
            fract = binomial_ccdf(n, k, x, y, pol);
            if(!normalised)
               fract *= BOOST_MATH_NAMESPACE::beta(a, b, pol);
            BOOST_MATH_INSTRUMENT_VARIABLE(fract);
         }
         else if(b * x <= 0.7)
         {
            if(!invert)
            {
               fract = ibeta_series(a, b, x, T(0), lanczos_type(), normalised, p_derivative, y, pol);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
            }
            else
            {
               fract = -(normalised ? 1 : BOOST_MATH_NAMESPACE::beta(a, b, pol));
               invert = false;
               fract = -ibeta_series(a, b, x, fract, lanczos_type(), normalised, p_derivative, y, pol);
               BOOST_MATH_INSTRUMENT_VARIABLE(fract);
            }
         }
         else if((a <= 15) && normalised && (lanczos_type::value > 53) && (lanczos_type::value < lanczos::undefined_lanczos::value))
         {
            // With a Lanczos approximation above double precision, the continued fraction's prefix
            // (ibeta_power_terms) carries the rounding of three Lanczos sums, ~10 eps at 113 bits, and with
            // a <= 15 that is no better than sidestepping to the series, and 2x worse well below the mean,
            // so keep the sidestep there.  The formula for the non-normalised case requires two pochhammer
            // calculations rather than one, so the sidestep is only used in the normalised case:
            int n = itrunc(T(floor(b)), pol);
            T bbar = b - n;
            if(bbar <= 0)
            {
               --n;
               bbar += 1;
            }
            fract = ibeta_a_step(bbar, a, y, x, n, pol, normalised, static_cast<T*>(nullptr));
            fract += ibeta_a_step(a, bbar, x, y, 20, pol, normalised, static_cast<T*>(nullptr));
            if(invert)
               fract -= 1;  // Note this line would need changing if we ever enable this branch in non-normalized case
            fract = beta_small_b_large_a_series(T(a+20),  bbar, x, y, fract, T(1), pol, normalised);
            if(invert)
            {
               fract = -fract;
               invert = false;
            }
            BOOST_MATH_INSTRUMENT_VARIABLE(fract);
         }
         else
         {
            // The continued fraction is accurate to within the error of its prefix and, evaluated from the
            // tail, its own rounding errors.  Sidestepping to the series with ibeta_a_step and
            // beta_small_b_large_a_series lost up to 250 eps near the mean for a > 15, and 10-90 eps for
            // 3 <= b < 40.  Since x <= a / (a + b) the fraction converges quickly (at most ~80 terms in
            // double), and compared with that sidestep, measured against 50 digits near the mean, it has
            // the same or smaller maximum error for every b >= 1 (b ~ 1: 4.6 vs 7.1 eps for a >= 15,
            // 12.6 vs 14.5 for a < 15) and takes 0.6-0.8 times as long:
            fract = ibeta_fraction2(a, b, x, y, pol, normalised, p_derivative);
            BOOST_MATH_INSTRUMENT_VARIABLE(fract);
         }
      }
      else
      {
         // a and b both large:
         T ma = BOOST_MATH_GPU_SAFE_MAX(a, b);
         T saddle = ma / (a + b);
         // If ma large and x is close to saddle, use `erf` approximation in `ibeta_large_ab`. 
         // In this case we don't need to invert
         if ((ma > 1e-5f / tools::epsilon<T>()) && (fabs(saddle - x) < 1e-12) && (1 - saddle > 0.125))
         {
            fract = ibeta_large_ab(a, b, x, y, invert, normalised, pol);
            invert = false;
         }
         else
         {
            // This is the same logic that is in `ibeta_fraction2`. We have repeated 
            // the implementation here because when x is close to saddle, the continued
            // fraction will not converge. If this occurs, we fall back to the `erf`
            // approximation. Simply using `ibeta_fraction2` will cause an evaluation 
            // error to be thrown and we won't be able to use the `erf` approximation.
            T local_result = ibeta_power_terms(a, b, x, y, lanczos_type(), normalised, pol);
            if (p_derivative)
            {
               *p_derivative = local_result;
               BOOST_MATH_ASSERT(*p_derivative >= 0);
            }
            if (local_result != 0)
            {
               BOOST_MATH_NAMESPACE::uintmax_t max_terms = BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>();
               T local_fract = ibeta_fraction2_value(a, b, x, y, max_terms, pol);
               if (max_terms >= BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>())
               {
                  // Continued fraction failed, fall back to asymptotic expansion:
                  fract = ibeta_large_ab(a, b, x, y, invert, normalised, pol);
                  invert = false;
               }
               else{
                  fract = local_result / local_fract;
               }
            }
            else
               fract = 0;
         }
      }
   }
   if(p_derivative)
   {
      if(*p_derivative < 0)
      {
         *p_derivative = ibeta_power_terms(a, b, x, y, lanczos_type(), true, pol);
      }
      T div = y * x;

      if(*p_derivative != 0)
      {
         if((tools::max_value<T>() * div < *p_derivative))
         {
            // overflow, return an arbitrarily large value:
            *p_derivative = tools::max_value<T>() / 2;   // LCOV_EXCL_LINE  Probably can only get here with denormalized x.
         }
         else
         {
            *p_derivative /= div;
         }
      }
   }
   return invert ? (normalised ? 1 : BOOST_MATH_NAMESPACE::beta(a, b, pol)) - fract : fract;
} // template <class T, class Lanczos>T ibeta_imp(T a, T b, T x, const Lanczos& l, bool inv, bool normalised)

//
// Logarithm of the normalised power terms (x^a)(y^b)/Beta(a,b), for when they underflow.
// This follows ibeta_power_terms branch for branch, but never exponentiates, so it has no
// need of that function's overflow and underflow sidesteps.  It is only used where the
// result is large and negative, so the remaining cancellation between the terms is mild.
//
template <class T, class Lanczos, class Policy>
BOOST_MATH_GPU_ENABLED T log_ibeta_power_terms(T a, T b, T x, T y, const Lanczos&, const Policy& pol)
{
   BOOST_MATH_STD_USING

   T c = a + b;
   T gh = Lanczos::g() - 0.5f;
   T agh = static_cast<T>(a + gh);
   T bgh = static_cast<T>(b + gh);
   T cgh = static_cast<T>(c + gh);
   T result = log(Lanczos::lanczos_sum_expG_scaled(c) / (Lanczos::lanczos_sum_expG_scaled(a) * Lanczos::lanczos_sum_expG_scaled(b)));
   result += (log(bgh) - 1 + log(agh / cgh)) / 2;

   // l1 and l2 are the bases of the powers minus one, as in ibeta_power_terms, which near the mean also
   // needs its exponent's cancellation removed:
   T l1, l2;
   ibeta_power_bases(a, b, x, y, gh, agh, bgh, cgh, l1, l2);
   if(BOOST_MATH_GPU_SAFE_MAX(fabs(l1), fabs(l2)) < 0.5)
   {
      T l_err;
      T l = ibeta_power_log_near_mean(a, b, l1, l2, gh, bgh, pol, l_err);
      result += l + l_err;
   }
   else if((BOOST_MATH_GPU_SAFE_MIN(fabs(l1), fabs(l2)) < 0.2))
   {
      if((l1 * l2 > 0) || (BOOST_MATH_GPU_SAFE_MIN(a, b) < 1))
      {
         result += fabs(l1) < 0.1 ? T(a * BOOST_MATH_NAMESPACE::log1p(l1, pol)) : T(a * log((x * cgh) / agh));
         result += fabs(l2) < 0.1 ? T(b * BOOST_MATH_NAMESPACE::log1p(l2, pol)) : T(b * log((y * cgh) / bgh));
      }
      else if(fabs(l1) < fabs(l2))
         result += a * BOOST_MATH_NAMESPACE::log1p(l1, pol) + b * log((y * cgh) / bgh);
      else
         result += b * BOOST_MATH_NAMESPACE::log1p(l2, pol) + a * log((x * cgh) / agh);
   }
   else
      result += a * log((x * cgh) / agh) + b * log((y * cgh) / bgh);
   return result;
}

#ifndef BOOST_MATH_HAS_GPU_SUPPORT
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T log_ibeta_power_terms(T a, T b, T x, T y, const BOOST_MATH_NAMESPACE::lanczos::undefined_lanczos& l, const Policy& pol)
{
   BOOST_MATH_STD_USING
   // Only reached when the power terms underflow, which types without a Lanczos approximation, having
   // wide exponent ranges, rarely do; then the terms are large and negative and barely cancel:
   return a * log(x) + b * log(y) - lbeta_imp(a, b, l, pol);
}
#endif

//
// Logarithm of the regularised incomplete beta, or of its complement when invert is true.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T libeta_imp(T a, T b, T x, const Policy& pol, bool invert)
{
   BOOST_MATH_STD_USING
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;
   const char* function = invert ? "boost::math::libetac<%1%>(%1%, %1%, %1%)" : "boost::math::libeta<%1%>(%1%, %1%, %1%)";

   // These checks also reject NaN arguments:
   if(!(BOOST_MATH_NAMESPACE::isfinite)(a))
      return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be finite (got a=%1%).", a, pol);
   if(!(BOOST_MATH_NAMESPACE::isfinite)(b))
      return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be finite (got b=%1%).", b, pol);
   if(!(0 <= x && x <= 1))
      return policies::raise_domain_error<T>(function, "The argument x to the incomplete beta function must be in [0,1] (got x=%1%).", x, pol);
   if(a < 0)
      return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be >= zero (got a=%1%).", a, pol);
   if(b < 0)
      return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be >= zero (got b=%1%).", b, pol);
   if((a == 0) && (b == 0))
      return policies::raise_domain_error<T>(function, "The arguments a and b to the incomplete beta function cannot both be zero, with x=%1%.", x, pol);

   // Where the target is exactly zero, its log is -infinity. As in ibeta, a == 0 makes P = 1
   // and b == 0 makes P = 0 whatever x is:
   bool p_is_zero = (b == 0) || ((a != 0) && (x == 0));
   bool q_is_zero = (a == 0) || ((b != 0) && (x == 1));
   bool target_is_zero = invert ? q_is_zero : p_is_zero;
   if(target_is_zero)
   {
      // -infinity is exact here; as for every other exact infinity, the overflow policy decides:
      return -policies::raise_overflow_error<T>(function, nullptr, pol);
   }

   // The underflow is ours to handle, so stop ibeta_imp from reporting it:
   typedef typename policies::normalise<Policy, policies::underflow_error<policies::ignore_error> >::type quiet_policy;

   // The target, P = ibeta or Q = ibetac, is accurate in relative terms, so log(target) is fine unless the
   // target is near one, when log1p(-other) is better, or underflows. Start with whichever is likely smaller:
   // the mean a / (a + b) separates them roughly evenly.
   bool target_likely_small = (x * (a + b) <= a) != invert;
   if(!target_likely_small)
   {
      T other = ibeta_imp(a, b, x, quiet_policy(), !invert, true, static_cast<T*>(nullptr));
      if(other <= 0.5f)
         return BOOST_MATH_NAMESPACE::log1p(-other, pol);
   }
   T target = ibeta_imp(a, b, x, quiet_policy(), invert, true, static_cast<T*>(nullptr));
   if(target > 0.5f)
      return BOOST_MATH_NAMESPACE::log1p(-ibeta_imp(a, b, x, quiet_policy(), !invert, true, static_cast<T*>(nullptr)), pol);
   if(target >= tools::min_value<T>())
      return log(target);

   // The target underflows, so we are far out in its tail, where the continued fraction converges:
   // target = power_terms / fraction. The complement is the target with roles swapped.
   T y = 1 - x;
   if(invert)
   {
      BOOST_MATH_GPU_SAFE_SWAP(a, b);
      BOOST_MATH_GPU_SAFE_SWAP(x, y);
   }
   if(a == 1)
   {
      // The fraction's first term is 0/0 here, but P = -expm1(b log1p(-x)) exactly, and since P underflows,
      // the argument of expm1 is far below epsilon, so log(P) = log(b) + log(-log1p(-x)) to full precision:
      return log(b) + log(-BOOST_MATH_NAMESPACE::log1p(-x, pol));
   }
   BOOST_MATH_NAMESPACE::uintmax_t max_terms = policies::get_max_series_iterations<Policy>();
   T fract = ibeta_fraction2_value(a, b, x, y, max_terms, pol);
   policies::check_series_iterations<T>(function, max_terms, pol);
   return log_ibeta_power_terms(a, b, x, y, lanczos_type(), pol) - log(fract);
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T ibeta_imp(T a, T b, T x, const Policy& pol, bool inv, bool normalised)
{
   return ibeta_imp(a, b, x, pol, inv, normalised, static_cast<T*>(nullptr));
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T ibeta_derivative_imp(T a, T b, T x, const Policy& pol)
{
   BOOST_MATH_STD_USING
   constexpr auto function = "ibeta_derivative<%1%>(%1%,%1%,%1%)";
   //
   // start with the usual error checks:
   //
   if (!(BOOST_MATH_NAMESPACE::isfinite)(a))
      return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be finite (got a=%1%).", a, pol);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(b))
      return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be finite (got b=%1%).", b, pol);
   if (!(0 <= x && x <= 1))
      return policies::raise_domain_error<T>(function, "The argument x to the incomplete beta function must be in [0,1] (got x=%1%).", x, pol);

   if(a <= 0)
      return policies::raise_domain_error<T>(function, "The argument a to the incomplete beta function must be greater than zero (got a=%1%).", a, pol);
   if(b <= 0)
      return policies::raise_domain_error<T>(function, "The argument b to the incomplete beta function must be greater than zero (got b=%1%).", b, pol);
   //
   // Now the corner cases:
   //
   if(x == 0)
   {
      return (a > 1) ? 0 :
         (a == 1) ? 1 / BOOST_MATH_NAMESPACE::beta(a, b, pol) : policies::raise_overflow_error<T>(function, nullptr, pol);
   }
   else if(x == 1)
   {
      return (b > 1) ? 0 :
         (b == 1) ? 1 / BOOST_MATH_NAMESPACE::beta(a, b, pol) : policies::raise_overflow_error<T>(function, nullptr, pol);
   }
   //
   // Now the regular cases:
   //
   typedef typename lanczos::lanczos<T, Policy>::type lanczos_type;
   T y = (1 - x) * x;
   T l {};
   // Range check 1 / y without forming it: y <= 1/4, so the product can't overflow.
   if (y * tools::max_value<T>() > 1)
   {
      // The prefix 1 / y goes in before the small power terms, so for tiny x it can overflow them
      // spuriously (issue #1681). Let it, and recompute in logs if it does, or if the result underflows:
      typedef typename policies::normalise<Policy, policies::overflow_error<policies::ignore_error>, policies::underflow_error<policies::ignore_error> >::type quiet_policy;
      T f1 {ibeta_power_terms<T>(a, b, x, 1 - x, lanczos_type(), true, quiet_policy(), 1 / y, function)};
      if ((f1 > 0) && (f1 < tools::max_value<T>()))
      {
         return f1;
      }
      l = log_ibeta_power_terms(a, b, x, T(1 - x), lanczos_type(), pol) - log(y);
   }
   else
   {
      // x is so small that 1 / y overflows, and 1 - x == 1
      l = (a - 1) * log(x) + (b - 1) * BOOST_MATH_NAMESPACE::log1p(-x, pol) - lbeta_imp(a, b, lanczos_type(), pol);
   }

   T result {exp(l)};
   if (!(result <= tools::max_value<T>()))
   {
      return policies::raise_overflow_error<T>(function, nullptr, pol);
   }
   if (result == 0)
   {
      return policies::raise_underflow_error<T>(function, nullptr, pol);
   }
   return result;
}
//
// Some forwarding functions that disambiguate the third argument type:
//
template <class RT1, class RT2, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2>::type
   beta(RT1 a, RT2 b, const Policy&, const BOOST_MATH_NAMESPACE::true_type*)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename lanczos::lanczos<value_type, Policy>::type evaluation_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::beta_imp(static_cast<value_type>(a), static_cast<value_type>(b), evaluation_type(), forwarding_policy()), "boost::math::beta<%1%>(%1%,%1%)");
}
template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   beta(RT1 a, RT2 b, RT3 x, const BOOST_MATH_NAMESPACE::false_type*)
{
   return BOOST_MATH_NAMESPACE::beta(a, b, x, policies::policy<>());
}
} // namespace detail

//
// The actual function entry-points now follow, these just figure out
// which Lanczos approximation to use
// and forward to the implementation functions:
//
BOOST_MATH_EXPORT template <class RT1, class RT2, class A>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, A>::type
   beta(RT1 a, RT2 b, A arg)
{
   using tag = typename policies::is_policy<A>::type;
   using ReturnType = tools::promote_args_t<RT1, RT2, A>;
   return static_cast<ReturnType>(BOOST_MATH_NAMESPACE::detail::beta(a, b, arg, static_cast<tag*>(nullptr)));
}

BOOST_MATH_EXPORT template <class RT1, class RT2>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2>::type
   beta(RT1 a, RT2 b)
{
   return BOOST_MATH_NAMESPACE::beta(a, b, policies::policy<>());
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2>::type
   lbeta(RT1 a, RT2 b, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename lanczos::lanczos<value_type, Policy>::type evaluation_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::lbeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), evaluation_type(), forwarding_policy()), "boost::math::lbeta<%1%>(%1%,%1%)");
}

BOOST_MATH_EXPORT template <class RT1, class RT2>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2>::type
   lbeta(RT1 a, RT2 b)
{
   return BOOST_MATH_NAMESPACE::lbeta(a, b, policies::policy<>());
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   beta(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::ibeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy(), false, false), "boost::math::beta<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   betac(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::ibeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy(), true, false), "boost::math::betac<%1%>(%1%,%1%,%1%)");
}
BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   betac(RT1 a, RT2 b, RT3 x)
{
   return BOOST_MATH_NAMESPACE::betac(a, b, x, policies::policy<>());
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   ibeta(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::ibeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy(), false, true), "boost::math::ibeta<%1%>(%1%,%1%,%1%)");
}
BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   ibeta(RT1 a, RT2 b, RT3 x)
{
   return BOOST_MATH_NAMESPACE::ibeta(a, b, x, policies::policy<>());
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   ibetac(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::ibeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy(), true, true), "boost::math::ibetac<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline tools::promote_args_t<RT1, RT2, RT3>
   libeta(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   value_type result = detail::libeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy(), false);
   return policies::checked_narrowing_cast<result_type, forwarding_policy>(result, "boost::math::libeta<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline tools::promote_args_t<RT1, RT2, RT3>
   libeta(RT1 a, RT2 b, RT3 x)
{
   return BOOST_MATH_NAMESPACE::libeta(a, b, x, policies::policy<>());
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline tools::promote_args_t<RT1, RT2, RT3>
   libetac(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   value_type result = detail::libeta_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy(), true);
   return policies::checked_narrowing_cast<result_type, forwarding_policy>(result, "boost::math::libetac<%1%>(%1%,%1%,%1%)");
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline tools::promote_args_t<RT1, RT2, RT3>
   libetac(RT1 a, RT2 b, RT3 x)
{
   return BOOST_MATH_NAMESPACE::libetac(a, b, x, policies::policy<>());
}
BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   ibetac(RT1 a, RT2 b, RT3 x)
{
   return BOOST_MATH_NAMESPACE::ibetac(a, b, x, policies::policy<>());
}

BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   ibeta_derivative(RT1 a, RT2 b, RT3 x, const Policy&)
{
   BOOST_FPU_EXCEPTION_GUARD
   typedef typename tools::promote_args<RT1, RT2, RT3>::type result_type;
   typedef typename policies::evaluation<result_type, Policy>::type value_type;
   typedef typename policies::normalise<
      Policy,
      policies::promote_float<false>,
      policies::promote_double<false>,
      policies::discrete_quantile<>,
      policies::assert_undefined<> >::type forwarding_policy;

   return policies::checked_narrowing_cast<result_type, forwarding_policy>(detail::ibeta_derivative_imp(static_cast<value_type>(a), static_cast<value_type>(b), static_cast<value_type>(x), forwarding_policy()), "boost::math::ibeta_derivative<%1%>(%1%,%1%,%1%)");
}
BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, RT3>::type
   ibeta_derivative(RT1 a, RT2 b, RT3 x)
{
   return BOOST_MATH_NAMESPACE::ibeta_derivative(a, b, x, policies::policy<>());
}

BOOST_MATH_NAMESPACE_END

#include <boost/math/special_functions/detail/ibeta_inverse.hpp>
#include <boost/math/special_functions/detail/ibeta_inv_ab.hpp>

#endif // BOOST_MATH_SPECIAL_BETA_HPP
