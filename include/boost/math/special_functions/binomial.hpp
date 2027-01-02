//  Copyright John Maddock 2006.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_SF_BINOMIAL_HPP
#define BOOST_MATH_SF_BINOMIAL_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/bit.hpp>
#include <boost/math/tools/cstdint.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/type_traits.hpp>
#include <boost/math/special_functions/math_fwd.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/trunc.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/policies/error_handling.hpp>

BOOST_MATH_NAMESPACE_BEGIN

namespace detail {

//
// C(n, m) modulo 2^64, m <= n - m, from the product of (n - m + i) / i over i = 1, ..., m, without a division: the odd
// parts of the factors, the power of 2 that they leave, and the inverse of the odd denominator modulo 2^64.
//
BOOST_MATH_GPU_ENABLED inline uint64_t binomial_residue(unsigned n, unsigned m)
{
   uint64_t numerator{1};
   uint64_t denominator{1};
   int twos{0};
   for(unsigned i = 1; i <= m; ++i)
   {
      uint64_t t{n - m + i};
      uint64_t d{i};
      int zt = tools::countr_zero(t);
      int zd = tools::countr_zero(d);
      numerator *= t >> zt;
      denominator *= d >> zd;
      twos += zt - zd;
   }
   // Newton's iteration x (2 - d x) for 1 / d modulo 2^64: x = d is right to 3 bits, as d d = 1 modulo 8 for odd d,
   // and each step doubles them. twos, the power of 2 in C(n, m), counts the carries in adding m to n - m in binary
   // (Kummer), so it is less than 32.
   uint64_t inverse{denominator};
   for(int j = 0; j < 5; ++j)
      inverse *= 2 - denominator * inverse;
   return (numerator * inverse) << twos;
}

//
// The integer whose residue modulo 2^64 is r, given a within 2^61 and within 2^(digits - 2) of it: the correction to
// the integer nearest a is then exact in T, so the result rounds once.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T binomial_reconstruct(const T& a, uint64_t r, const Policy& pol)
{
   BOOST_MATH_STD_USING
   T whole{floor(a + 0.5f)};
   // Its residue modulo 2^64, in halves that convert exactly:
   const T half_word{ldexp(T(1), 32)};
   T low{fmod(whole, T(half_word * half_word))};
   T high{floor(low / half_word)};
   uint64_t residue{(static_cast<uint64_t>(lltrunc(high, pol)) << 32)
      + static_cast<uint64_t>(lltrunc(T(low - high * half_word), pol))};
   uint64_t difference{r - residue}; // modulo 2^64, so a negative correction wraps
   T correction = (difference >> 63) != 0 ? T(-T(~difference + 1)) : T(difference);
   return T(whole + correction);
}

//
// The product of (n - m + i) / i over i = 1, ..., m, in blocks of length factors whose numerators and denominators are
// integers below 2^64. Each block rounds at most four times: converting each to T, dividing and multiplying. The
// partial products C(n - m + i, i) rise with i, so the first that would overflow shows that C(n, m) does.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T binomial_product(unsigned n, unsigned m, unsigned length, const char* function,
                                         const Policy& pol)
{
   T result{1};
   for(unsigned i = 1; i <= m; )
   {
      uint64_t numerator{1};
      uint64_t denominator{1};
      for(unsigned j = 0; (j < length) && (i <= m); ++j, ++i)
      {
         numerator *= n - m + i;
         denominator *= i;
      }
      T quotient{T(numerator) / T(denominator)};
      if(result > tools::max_value<T>() / quotient)
         return policies::raise_overflow_error<T>(function, nullptr, pol);
      result *= quotient;
   }
   return result;
}

} // namespace detail

BOOST_MATH_EXPORT template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T binomial_coefficient(unsigned n, unsigned k, const Policy& pol)
{
   static_assert(!BOOST_MATH_NAMESPACE::is_integral<T>::value, "Type T must not be an integral type");
   BOOST_MATH_STD_USING
   constexpr auto function = "boost::math::binomial_coefficient<%1%>(unsigned, unsigned)";
   if(k > n)
      return policies::raise_domain_error<T>(function, "The binomial coefficient is undefined for k > n, but got k = %1%.", static_cast<T>(k), pol);
   T result;  // LCOV_EXCL_LINE
   if((k == 0) || (k == n))
      return static_cast<T>(1);
   if((k == 1) || (k == n-1))
      return static_cast<T>(n);

   // C(n, k) = C(n, m):
   const unsigned m = BOOST_MATH_GPU_SAFE_MIN(k, n - k);
   const int digits = tools::digits<T>();
   const T u = ldexp(T(1), -digits); // the unit roundoff
   T error;  // a bound on |result - C(n, m)|
   if(n <= max_factorial<T>::value)
   {
      // Use fast table lookup:
      result = unchecked_factorial<T>(n);
      result /= unchecked_factorial<T>(n-m);
      result /= unchecked_factorial<T>(m);
      // The factorials in the table are within u, so the quotient is within 5 u, and terms of second order.
      error = 6 * u * result;
   }
   else if(m <= 10000)
   {
      // The product, in blocks of as many factors as T and 64 bits hold exactly:
      const unsigned bits = 64 - tools::countl_zero(n);
      const unsigned significand = digits < 64 ? digits : 64;
      const unsigned length = significand > bits ? significand / bits : 1;
      const unsigned blocks = (m + length - 1) / length;
      result = detail::binomial_product<T>(n, m, length, function, pol);
      // Four roundings a block, so within 4 blocks u, and terms of second order:
      error = 5 * blocks * u * result;
   }
   else
   {
      // A product this long is slow, and only types with a wide exponent range hold the result. Use the beta function:
      result = static_cast<T>(m * BOOST_MATH_NAMESPACE::beta(static_cast<T>(m), static_cast<T>(n-m+1), pol));
      if(result == 0)
         return policies::raise_overflow_error<T>(function, nullptr, pol);
      result = 1 / result;
      // A subnormal product isn't zero, but its reciprocal can overflow:
      if(result > tools::max_value<T>())
         return policies::raise_overflow_error<T>(function, nullptr, pol);
      return result;
   }
   // Within a half, the nearest integer is C(n, m), and result - 0.5f is exact:
   if(error < 0.5f)
      return ceil(result - 0.5f);
   // Below 2^64, C(n, m) is its residue modulo 2^64:
   if(result + 2 * error < ldexp(T(1), 64))
      return static_cast<T>(detail::binomial_residue(n, m));
   // The residue and result determine C(n, m) while the correction is exact in T:
   if(error < ldexp(T(1), BOOST_MATH_GPU_SAFE_MIN(61, digits - 2)))
      return detail::binomial_reconstruct(result, detail::binomial_residue(n, m), pol);
   return result;
}
//
// Type float can only store the first 35 factorials, in order to
// increase the chance that we can use a table driven implementation
// we'll promote to double:
//
template <>
BOOST_MATH_GPU_ENABLED inline float binomial_coefficient<float, policies::policy<> >(unsigned n, unsigned k, const policies::policy<>&)
{
   typedef policies::normalise<
       policies::policy<>,
       policies::promote_float<true>,
       policies::promote_double<false>,
       policies::discrete_quantile<>,
       policies::assert_undefined<> >::type forwarding_policy;
   return policies::checked_narrowing_cast<float, forwarding_policy>(binomial_coefficient<double>(n, k, forwarding_policy()), "boost::math::binomial_coefficient<%1%>(unsigned,unsigned)");
}

BOOST_MATH_EXPORT template <class T>
BOOST_MATH_GPU_ENABLED inline T binomial_coefficient(unsigned n, unsigned k)
{
   return binomial_coefficient<T>(n, k, policies::policy<>());
}

BOOST_MATH_NAMESPACE_END


#endif // BOOST_MATH_SF_BINOMIAL_HPP



