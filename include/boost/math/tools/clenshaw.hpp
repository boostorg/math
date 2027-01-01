//  Copyright Salvatore Pennacchio 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_TOOLS_CLENSHAW_HPP
#define BOOST_MATH_TOOLS_CLENSHAW_HPP

#include <boost/math/tools/config.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/trunc.hpp>
#include <boost/math/tools/precision.hpp>

#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <cstddef>
#include <limits>
#include <tuple>
#include <utility>
#endif

//
// Clenshaw's backward recurrence for S = sum_{k = 0}^{n} c[k] p_k, where p_(k+1) = alpha_k p_k + beta_k p_(k-1):
//
//    b_k = c[k] + alpha_k b_(k+1) + beta_(k+1) b_(k+2),   S = c[0] p_0 + b_1 p_1 + beta_1 b_2 p_0.
//
// The b_k can be far outside the range of T while S is not, for example when p_0 is tiny, so they are kept near one and
// their common power of two in an integer, applied once to the final sum.
//
BOOST_MATH_NAMESPACE_BEGIN namespace tools { namespace detail {

template <class T>
struct clenshaw_state
{
   T b1, b2, c0, beta1;   // b_1, b_2 and c[0] divided by 2^exponent
   long long exponent;
};

template <class T>
inline long long clenshaw_exponent(const T& x)
{
   BOOST_MATH_STD_USING
   int e = 0;
   frexp(x, &e);
   return e;
}

template <class T>
inline T clenshaw_ldexp(const T& x, long long e)
{
   BOOST_MATH_STD_USING
   const long long limit = (std::numeric_limits<int>::max)();
   return ldexp(x, static_cast<int>(e > limit ? limit : (e < -limit ? -limit : e)));
}

template <class T, class Container, class Recurrence>
clenshaw_state<T> clenshaw_backward(const Container& c, Recurrence& recurrence)
{
   BOOST_MATH_STD_USING
   T b1(0), b2(0), beta_next(0);
   long long exponent = 0;

   const auto shift_state = [&](long long e)
   {
      b1 = clenshaw_ldexp(b1, -e);
      b2 = clenshaw_ldexp(b2, -e);
      exponent += e;
   };
   // x / 2^exponent: a coefficient much larger than the state raises the exponent first
   const auto scaled = [&](const T& x) -> T
   {
      if (!(BOOST_MATH_NAMESPACE::isfinite)(x) || (x == 0))
         return x;
      const long long e = clenshaw_exponent(x);
      if ((b1 == 0) && (b2 == 0))
         exponent = e;
      else if (e - exponent > 16)
         shift_state(e - exponent);
      return clenshaw_ldexp(x, -exponent);
   };

   for (std::size_t k = c.size() - 1; k >= 1; --k)
   {
      using std::get;
      const auto r = recurrence(static_cast<int>(k));
      const T alpha = static_cast<T>(get<0>(r));
      const T ck = scaled(static_cast<T>(c[k]));
      const T b0 = ck + alpha * b1 + beta_next * b2;
      beta_next = static_cast<T>(get<1>(r));
      b2 = b1;
      b1 = b0;
      const T m1 = fabs(b1), m2 = fabs(b2);
      const T m = m1 > m2 ? m1 : m2;
      if ((BOOST_MATH_NAMESPACE::isfinite)(m) && (m != 0) && ((m > 65536) || (m * 65536 < 1)))
         shift_state(clenshaw_exponent(m));
   }
   const T c0 = scaled(static_cast<T>(c[0]));
   return { b1, b2, c0, beta_next, exponent };
}

// Where the backward recurrence of a minimal solution has to start: the recurrence is run forward from n until the
// dominant solution has grown by more than the precision of T. Returns 0 if it does not within max_steps.
template <class T, class Recurrence>
std::uintmax_t clenshaw_minimal_start(std::size_t n, Recurrence& recurrence, std::uintmax_t max_steps)
{
   BOOST_MATH_STD_USING
   using std::get;
   const long long needed = tools::digits<T>() + 8;
   T y0(0), y1(1);
   long long exponent = 0;
   for (std::uintmax_t i = 1; i <= max_steps; ++i)
   {
      const std::uintmax_t k = n + i;
      const auto r = recurrence(static_cast<int>(k));
      const T y2 = static_cast<T>(get<0>(r)) * y1 + static_cast<T>(get<1>(r)) * y0;
      y0 = y1;
      y1 = y2;
      if (!(BOOST_MATH_NAMESPACE::isfinite)(y1))
         return k + 1;
      if (y1 != 0)
      {
         const long long e = clenshaw_exponent(y1);
         y0 = clenshaw_ldexp(y0, -e);
         y1 = clenshaw_ldexp(y1, -e);
         exponent += e;
      }
      if (exponent > needed)
         return k + 1;
   }
   return 0;
}

} // namespace detail

BOOST_MATH_EXPORT template <class Container, class Recurrence, class T, class Policy>
T clenshaw_recurrence(const Container& c, Recurrence recurrence, const T& p0, const T& p1, const Policy& pol)
{
   BOOST_MATH_STD_USING
   static const char* function = "boost::math::tools::clenshaw_recurrence<%1%>";
   if (c.size() == 0)
      return T(0);
   const detail::clenshaw_state<T> s = detail::clenshaw_backward<T>(c, recurrence);
   // the starting values are brought near one too, so that no product overflows before the exponent is applied
   const T a0 = fabs(p0), a1 = fabs(p1);
   const T m = a0 > a1 ? a0 : a1;
   const long long e = ((BOOST_MATH_NAMESPACE::isfinite)(m) && (m != 0)) ? detail::clenshaw_exponent(m) : 0;
   const T q0 = detail::clenshaw_ldexp(p0, -e), q1 = detail::clenshaw_ldexp(p1, -e);
   const T sum = s.c0 * q0 + s.b1 * q1 + s.beta1 * s.b2 * q0;
   const T result = detail::clenshaw_ldexp(sum, s.exponent + e);
   if ((BOOST_MATH_NAMESPACE::isinf)(result) && (BOOST_MATH_NAMESPACE::isfinite)(sum))
      return (sum < 0 ? -1 : 1) * policies::raise_overflow_error<T>(function, nullptr, pol);
   return result;
}

BOOST_MATH_EXPORT template <class Container, class Recurrence, class T>
inline T clenshaw_recurrence(const Container& c, Recurrence recurrence, const T& p0, const T& p1)
{
   return clenshaw_recurrence(c, recurrence, p0, p1, policies::policy<>());
}

// The same sum from p_0 = sign0 * exp(log_p0) and p_1 = sign1 * exp(log_p1), for starting values outside the range of T.
// log_p1 is -infinity when p_1 = 0.
BOOST_MATH_EXPORT template <class Container, class Recurrence, class T, class Policy>
T clenshaw_recurrence_log(const Container& c, Recurrence recurrence, const T& log_p0, const T& log_p1, int sign0, int sign1, const Policy& pol)
{
   BOOST_MATH_STD_USING
   static const char* function = "boost::math::tools::clenshaw_recurrence_log<%1%>";
   if (c.size() == 0)
      return T(0);
   T u, v(0);
   long long exponent = 0;
   if (c.size() == 1)
   {
      u = static_cast<T>(c[0]);
   }
   else
   {
      const detail::clenshaw_state<T> s = detail::clenshaw_backward<T>(c, recurrence);
      u = s.c0 + s.beta1 * s.b2;
      v = s.b1;
      exponent = s.exponent;
   }
   const T top = log_p0 > log_p1 ? log_p0 : log_p1;
   if ((BOOST_MATH_NAMESPACE::isinf)(top) && (top < 0))
      return T(0);
   const T inner = sign0 * u * exp(log_p0 - top) + sign1 * v * exp(log_p1 - top);
   if ((inner == 0) || !(BOOST_MATH_NAMESPACE::isfinite)(inner))
      return inner;
   // inner * 2^exponent * exp(top): the two large logarithms are added before the exponential
   const T ln_two = constants::ln_two<T>();
   const T t = top + static_cast<T>(exponent) * ln_two;
   const T j = floor(t / ln_two);
   if (j > static_cast<T>((std::numeric_limits<int>::max)() / 2))
      return (inner < 0 ? -1 : 1) * policies::raise_overflow_error<T>(function, nullptr, pol);
   if (j < -static_cast<T>((std::numeric_limits<int>::max)() / 2))
      return T(0);
   const T mantissa = inner * exp(t - j * ln_two);
   const T result = detail::clenshaw_ldexp(mantissa, static_cast<long long>(lltrunc(j)));
   if ((BOOST_MATH_NAMESPACE::isinf)(result))
      return (inner < 0 ? -1 : 1) * policies::raise_overflow_error<T>(function, nullptr, pol);
   return result;
}

BOOST_MATH_EXPORT template <class Container, class Recurrence, class T, class Policy>
inline T clenshaw_recurrence_log(const Container& c, Recurrence recurrence, const T& log_p0, const T& log_p1, const Policy& pol)
{
   return clenshaw_recurrence_log(c, recurrence, log_p0, log_p1, 1, 1, pol);
}

BOOST_MATH_EXPORT template <class Container, class Recurrence, class T>
inline T clenshaw_recurrence_log(const Container& c, Recurrence recurrence, const T& log_p0, const T& log_p1, int sign0 = 1, int sign1 = 1)
{
   return clenshaw_recurrence_log(c, recurrence, log_p0, log_p1, sign0, sign1, policies::policy<>());
}

// The same sum for a minimal solution, one that decays while another solution of the recurrence grows, such as the
// Bessel functions J_k(x) for k > x. Miller's backward recurrence builds a sequence proportional to p_k and the sum in
// one pass, and the result is normalised by p0 or p1, whichever is larger, so that a zero of one of them does no harm.
BOOST_MATH_EXPORT template <class Container, class Recurrence, class T, class Policy>
T clenshaw_recurrence_minimal(const Container& c, Recurrence recurrence, const T& p0, const T& p1, const Policy& pol)
{
   BOOST_MATH_STD_USING
   using std::get;
   static const char* function = "boost::math::tools::clenshaw_recurrence_minimal<%1%>";
   if (c.size() == 0)
      return T(0);
   if (c.size() == 1)
      return clenshaw_recurrence(c, recurrence, p0, p1, pol);
   if ((p0 == 0) && (p1 == 0))
      return T(0);
   const std::size_t n = c.size() - 1;
   const std::uintmax_t start = detail::clenshaw_minimal_start<T>(n, recurrence, policies::get_max_series_iterations<Policy>());
   if (start == 0)
      return policies::raise_evaluation_error<T>(function, "The recurrence has no dominant solution growing fast enough to start from, p1 = %1%", p1, pol);

   // q_k * 2^exponent is proportional to p_k, and sum * 2^sum_exponent is the sum of c[k] q_k * 2^exponent
   T q0(1), q1(0), q2(0), sum(0);
   long long exponent = 0, sum_exponent = 0;
   const auto add = [&](const T& ck)
   {
      if ((ck == 0) || (q0 == 0))
         return;
      const long long ec = (BOOST_MATH_NAMESPACE::isfinite)(ck) ? detail::clenshaw_exponent(ck) : 0;
      const T term = detail::clenshaw_ldexp(ck, -ec) * q0;
      const long long e = ec + exponent;
      if ((sum == 0) || (e - sum_exponent > 16))
      {
         sum = detail::clenshaw_ldexp(sum, sum_exponent - e);
         sum_exponent = e;
      }
      sum += detail::clenshaw_ldexp(term, e - sum_exponent);
   };
   if (start <= n)
      add(static_cast<T>(c[static_cast<std::size_t>(start)]));
   for (std::uintmax_t k = start; k-- > 0;)
   {
      const auto r = recurrence(static_cast<int>(k + 1));
      const T alpha = static_cast<T>(get<0>(r));
      const T beta = static_cast<T>(get<1>(r));
      if (beta == 0)
         return policies::raise_domain_error<T>(function, "The recurrence can not be run backward: beta is %1%", beta, pol);
      q2 = q1;
      q1 = q0;
      q0 = (q2 - alpha * q1) / beta;
      if ((q0 != 0) && (BOOST_MATH_NAMESPACE::isfinite)(q0))
      {
         const long long e = detail::clenshaw_exponent(q0);
         q0 = detail::clenshaw_ldexp(q0, -e);
         q1 = detail::clenshaw_ldexp(q1, -e);
         exponent += e;
      }
      if (k <= n)
         add(static_cast<T>(c[static_cast<std::size_t>(k)]));
   }

   const bool use_p1 = fabs(p1) > fabs(p0);
   const T p = use_p1 ? p1 : p0;
   const T q = use_p1 ? q1 : q0;
   const long long ep = (BOOST_MATH_NAMESPACE::isfinite)(p) ? detail::clenshaw_exponent(p) : 0;
   const T ratio = sum * (detail::clenshaw_ldexp(p, -ep) / q);
   const T result = detail::clenshaw_ldexp(ratio, sum_exponent - exponent + ep);
   if ((BOOST_MATH_NAMESPACE::isinf)(result) && (BOOST_MATH_NAMESPACE::isfinite)(ratio))
      return (ratio < 0 ? -1 : 1) * policies::raise_overflow_error<T>(function, nullptr, pol);
   return result;
}

BOOST_MATH_EXPORT template <class Container, class Recurrence, class T>
inline T clenshaw_recurrence_minimal(const Container& c, Recurrence recurrence, const T& p0, const T& p1)
{
   return clenshaw_recurrence_minimal(c, recurrence, p0, p1, policies::policy<>());
}

} // namespace tools
BOOST_MATH_NAMESPACE_END

#endif
