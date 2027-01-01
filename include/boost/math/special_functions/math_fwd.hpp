// math_fwd.hpp

// TODO revise completely for new distribution classes.

// Copyright Paul A. Bristow 2006.
// Copyright John Maddock 2006.
// Copyright Matt Borland 2024

// Use, modification and distribution are subject to the
// Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt
// or copy at http://www.boost.org/LICENSE_1_0.txt)

// Omnibus list of forward declarations of math special functions.

// IT = Integer type.
// RT = Real type (built-in floating-point types, float, double, long double) & User Defined Types
// AT = Integer or Real type

#ifndef BOOST_MATH_SPECIAL_MATH_FWD_HPP
#define BOOST_MATH_SPECIAL_MATH_FWD_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/promotion.hpp> // for argument promotion.
#include <boost/math/tools/type_traits.hpp>
#include <boost/math/tools/complex.hpp>
#include <boost/math/policies/policy.hpp>

#ifdef BOOST_MATH_HAS_NVRTC

BOOST_MATH_NAMESPACE_BEGIN

BOOST_MATH_EXPORT template <class RT1, class RT2, class A>
BOOST_MATH_GPU_ENABLED inline typename tools::promote_args<RT1, RT2, A>::type
beta(RT1 a, RT2 b, A arg);

namespace detail{

   template <class T, class U, class V>
   struct ellint_3_result
   {
      using type = typename BOOST_MATH_NAMESPACE::conditional<
         policies::is_policy<V>::value,
         tools::promote_args_t<T, U>,
         tools::promote_args_t<T, U, V>
      >::type;
   };

   template <class T, class U>
   struct expint_result
   {
      using type = typename BOOST_MATH_NAMESPACE::conditional<
         policies::is_policy<U>::value,
         tools::promote_args_t<T>,
         typename tools::promote_args<U>::type
      >::type;
   };

   typedef BOOST_MATH_NAMESPACE::integral_constant<int, 0> bessel_no_int_tag;      // No integer optimisation possible.
   typedef BOOST_MATH_NAMESPACE::integral_constant<int, 1> bessel_maybe_int_tag;   // Maybe integer optimisation.
   typedef BOOST_MATH_NAMESPACE::integral_constant<int, 2> bessel_int_tag;         // Definite integer optimisation.

   template <class T1, class T2, class Policy>
   struct bessel_traits
   {
      using result_type = typename BOOST_MATH_NAMESPACE::conditional<
         BOOST_MATH_NAMESPACE::is_integral<T1>::value,
         typename tools::promote_args<T2>::type,
         tools::promote_args_t<T1, T2>
      >::type;

      typedef typename policies::precision<result_type, Policy>::type precision_type;

      using optimisation_tag = typename BOOST_MATH_NAMESPACE::conditional<
         (precision_type::value <= 0 || precision_type::value > 64),
         bessel_no_int_tag,
         typename BOOST_MATH_NAMESPACE::conditional<
            BOOST_MATH_NAMESPACE::is_integral<T1>::value,
            bessel_int_tag,
            bessel_maybe_int_tag
         >::type
      >::type;

      using optimisation_tag128 = typename BOOST_MATH_NAMESPACE::conditional<
         (precision_type::value <= 0 || precision_type::value > 113),
         bessel_no_int_tag,
         typename BOOST_MATH_NAMESPACE::conditional<
            BOOST_MATH_NAMESPACE::is_integral<T1>::value,
            bessel_int_tag,
            bessel_maybe_int_tag
         >::type
      >::type;
   };

} // namespace detail

BOOST_MATH_NAMESPACE_END

#else

#ifndef BOOST_MATH_BUILD_MODULE
#include <vector>
#include <complex>
#include <type_traits>
#endif
#include <boost/math/special_functions/detail/round_fwd.hpp>
#include <boost/math/tools/type_traits.hpp>
#include <boost/math/policies/policy.hpp>

#define BOOST_NO_MACRO_EXPAND /**/

BOOST_MATH_NAMESPACE_BEGIN // Math functions (in roughly alphabetic order).

   // Beta functions.
   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2>
         beta(RT1 a, RT2 b); // Beta function (2 arguments).

   BOOST_MATH_EXPORT template <class RT1, class RT2, class A>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, A>
         beta(RT1 a, RT2 b, A x); // Beta function (3 arguments).

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         beta(RT1 a, RT2 b, RT3 x, const Policy& pol); // Beta function (3 arguments).

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2>
         lbeta(RT1 a, RT2 b); // Log of the beta function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2>
         lbeta(RT1 a, RT2 b, const Policy& pol); // Log of the beta function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         betac(RT1 a, RT2 b, RT3 x);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         betac(RT1 a, RT2 b, RT3 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta(RT1 a, RT2 b, RT3 x); // Incomplete beta function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta(RT1 a, RT2 b, RT3 x, const Policy& pol); // Incomplete beta function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac(RT1 a, RT2 b, RT3 x); // Incomplete beta complement function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac(RT1 a, RT2 b, RT3 x, const Policy& pol); // Incomplete beta complement function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         libeta(RT1 a, RT2 b, RT3 x); // Log of the incomplete beta function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         libeta(RT1 a, RT2 b, RT3 x, const Policy& pol); // Log of the incomplete beta function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         libetac(RT1 a, RT2 b, RT3 x); // Log of the incomplete beta complement function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         libetac(RT1 a, RT2 b, RT3 x, const Policy& pol); // Log of the incomplete beta complement function.

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class T4>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3, T4>
         ibeta_inv(T1 a, T2 b, T3 p, T4* py);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class T4, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3, T4>
         ibeta_inv(T1 a, T2 b, T3 p, T4* py, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_inv(RT1 a, RT2 b, RT3 p); // Incomplete beta inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_inv(RT1 a, RT2 b, RT3 p, const Policy&); // Incomplete beta inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_inva(RT1 a, RT2 b, RT3 p); // Incomplete beta inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_inva(RT1 a, RT2 b, RT3 p, const Policy&); // Incomplete beta inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_invb(RT1 a, RT2 b, RT3 p); // Incomplete beta inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_invb(RT1 a, RT2 b, RT3 p, const Policy&); // Incomplete beta inverse function.

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class T4>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3, T4>
         ibetac_inv(T1 a, T2 b, T3 q, T4* py);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class T4, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3, T4>
         ibetac_inv(T1 a, T2 b, T3 q, T4* py, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac_inv(RT1 a, RT2 b, RT3 q); // Incomplete beta complement inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac_inv(RT1 a, RT2 b, RT3 q, const Policy&); // Incomplete beta complement inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac_inva(RT1 a, RT2 b, RT3 q); // Incomplete beta complement inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac_inva(RT1 a, RT2 b, RT3 q, const Policy&); // Incomplete beta complement inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac_invb(RT1 a, RT2 b, RT3 q); // Incomplete beta complement inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibetac_invb(RT1 a, RT2 b, RT3 q, const Policy&); // Incomplete beta complement inverse function.

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_derivative(RT1 a, RT2 b, RT3 x);  // derivative of incomplete beta

   BOOST_MATH_EXPORT template <class RT1, class RT2, class RT3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2, RT3>
         ibeta_derivative(RT1 a, RT2 b, RT3 x, const Policy& pol);  // derivative of incomplete beta

   // Binomial:
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED T binomial_coefficient(unsigned n, unsigned k, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED T binomial_coefficient(unsigned n, unsigned k);

   // erf & erfc error functions.
   BOOST_MATH_EXPORT template <class RT> // Error function.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erf(RT z);
   BOOST_MATH_EXPORT template <class RT, class Policy> // Error function.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erf(RT z, const Policy&);

   BOOST_MATH_EXPORT template <class RT>// Error function complement.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erfc(RT z);
   BOOST_MATH_EXPORT template <class RT, class Policy>// Error function complement.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erfc(RT z, const Policy&);

   BOOST_MATH_EXPORT template <class RT>// Error function inverse.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erf_inv(RT z);
   BOOST_MATH_EXPORT template <class RT, class Policy>// Error function inverse.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erf_inv(RT z, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT>// Error function complement inverse.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erfc_inv(RT z);
   BOOST_MATH_EXPORT template <class RT, class Policy>// Error function complement inverse.
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> erfc_inv(RT z, const Policy& pol);

   // Polynomials:
   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   tools::promote_args_t<T1, T2, T3>
         legendre_next(unsigned l, T1 x, T2 Pl, T3 Plm1);

   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T>
         legendre_p(int l, T x);
   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T>
          legendre_p_prime(int l, T x);


   BOOST_MATH_EXPORT template <class T, class Policy>
   inline std::vector<T> legendre_p_zeros(int l, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   inline std::vector<T> legendre_p_zeros(int l);

   BOOST_MATH_EXPORT template <class T, class Policy>
   typename std::enable_if<policies::is_policy<Policy>::value, tools::promote_args_t<T>>::type
         legendre_p(int l, T x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T, class Policy>
   inline typename std::enable_if<policies::is_policy<Policy>::value, tools::promote_args_t<T>>::type
      legendre_p_prime(int l, T x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T>
         legendre_q(unsigned l, T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   typename std::enable_if<policies::is_policy<Policy>::value, tools::promote_args_t<T>>::type
         legendre_q(unsigned l, T x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   tools::promote_args_t<T1, T2, T3>
         legendre_next(unsigned l, unsigned m, T1 x, T2 Pl, T3 Plm1);

   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T>
         legendre_p(int l, int m, T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T>
         legendre_p(int l, int m, T x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   tools::promote_args_t<T1, T2, T3>
         laguerre_next(unsigned n, T1 x, T2 Ln, T3 Lnm1);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   tools::promote_args_t<T1, T2, T3>
      laguerre_next(unsigned n, unsigned l, T1 x, T2 Pl, T3 Plm1);

   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T>
      laguerre(unsigned n, T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T>
      laguerre(unsigned n, unsigned m, T x, const Policy& pol);

   // laguerre(n, x, pol), laguerre(n, m, x) with an integer order m, or laguerre(n, alpha, x) with a real alpha.
   template <class T1, class T2>
   struct laguerre_result
   {
      using type = typename std::conditional<
         policies::is_policy<T2>::value,
         typename tools::promote_args<T1>::type,
         typename std::conditional<std::is_integral<T1>::value, tools::promote_args<T2>, tools::promote_args<T1, T2>>::type::type
      >::type;
   };

   BOOST_MATH_EXPORT template <class T1, class T2>
   typename laguerre_result<T1, T2>::type
      laguerre(unsigned n, T1 m, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   typename std::enable_if<!std::is_integral<T1>::value, tools::promote_args_t<T1, T2>>::type
      laguerre(unsigned n, T1 alpha, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T>
      hermite(unsigned n, T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T>
      hermite(unsigned n, T x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
      hermite_next(unsigned n, T1 x, T2 Hn, T3 Hnm1);

   BOOST_MATH_EXPORT template <class T, class Policy>
   std::vector<T> hermite_zeros(unsigned n, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   std::vector<T> hermite_zeros(unsigned n);

   BOOST_MATH_EXPORT template <class T, class Policy>
   std::vector<T> laguerre_zeros(unsigned n, T alpha, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   std::vector<T> laguerre_zeros(unsigned n, T alpha = 0);

   BOOST_MATH_EXPORT template <class T, class Policy>
   std::vector<T> jacobi_zeros(unsigned n, T alpha, T beta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   std::vector<T> jacobi_zeros(unsigned n, T alpha, T beta);

   BOOST_MATH_EXPORT template<class T1, class T2, class T3>
   tools::promote_args_t<T1, T2, T3> chebyshev_next(T1 const & x, T2 const & Tn, T3 const & Tn_1);

   BOOST_MATH_EXPORT template <class Real, class Policy>
   tools::promote_args_t<Real>
      chebyshev_t(unsigned n, Real const & x, const Policy&);
   BOOST_MATH_EXPORT template<class Real>
   tools::promote_args_t<Real> chebyshev_t(unsigned n, Real const & x);
   
   BOOST_MATH_EXPORT template <class Real, class Policy>
   tools::promote_args_t<Real>
      chebyshev_u(unsigned n, Real const & x, const Policy&);
   BOOST_MATH_EXPORT template<class Real>
   tools::promote_args_t<Real> chebyshev_u(unsigned n, Real const & x);

   BOOST_MATH_EXPORT template <class Real, class Policy>
   tools::promote_args_t<Real>
      chebyshev_t_prime(unsigned n, Real const & x, const Policy&);
   BOOST_MATH_EXPORT template<class Real>
   tools::promote_args_t<Real> chebyshev_t_prime(unsigned n, Real const & x);

   BOOST_MATH_EXPORT template<class Real, class T2>
   Real chebyshev_clenshaw_recurrence(const Real* const c, size_t length, const T2& x);

   BOOST_MATH_EXPORT template <class T1, class T2>
   std::complex<tools::promote_args_t<T1, T2>>
         spherical_harmonic(unsigned n, int m, T1 theta, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   std::complex<tools::promote_args_t<T1, T2>>
      spherical_harmonic(unsigned n, int m, T1 theta, T2 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   tools::promote_args_t<T1, T2>
         spherical_harmonic_r(unsigned n, int m, T1 theta, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   tools::promote_args_t<T1, T2>
      spherical_harmonic_r(unsigned n, int m, T1 theta, T2 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   tools::promote_args_t<T1, T2>
         spherical_harmonic_i(unsigned n, int m, T1 theta, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   tools::promote_args_t<T1, T2>
      spherical_harmonic_i(unsigned n, int m, T1 theta, T2 phi, const Policy& pol);

   // Elliptic integrals:
   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
         ellint_rf(T1 x, T2 y, T3 z);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
         ellint_rf(T1 x, T2 y, T3 z, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
         ellint_rd(T1 x, T2 y, T3 z);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
         ellint_rd(T1 x, T2 y, T3 z, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2>
         ellint_rc(T1 x, T2 y);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2>
         ellint_rc(T1 x, T2 y, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class T4>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3, T4>
         ellint_rj(T1 x, T2 y, T3 z, T4 p);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class T4, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3, T4>
         ellint_rj(T1 x, T2 y, T3 z, T4 p, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
      ellint_rg(T1 x, T2 y, T3 z);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
      ellint_rg(T1 x, T2 y, T3 z, const Policy& pol);

   BOOST_MATH_EXPORT template <typename T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> ellint_2(T k);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_2(T1 k, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_2(T1 k, T2 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <typename T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> ellint_1(T k);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_1(T1 k, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_1(T1 k, T2 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <typename T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> ellint_d(T k);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_d(T1 k, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_d(T1 k, T2 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> jacobi_zeta(T1 k, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> jacobi_zeta(T1 k, T2 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> heuman_lambda(T1 k, T2 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> heuman_lambda(T1 k, T2 phi, const Policy& pol);

   namespace detail{

   template <class T, class U, class V>
   struct ellint_3_result
   {
      using type = typename BOOST_MATH_NAMESPACE::conditional<
         policies::is_policy<V>::value,
         tools::promote_args_t<T, U>,
         tools::promote_args_t<T, U, V>
      >::type;
   };

   } // namespace detail


   BOOST_MATH_EXPORT template <class T1, class T2, class T3>
   BOOST_MATH_GPU_ENABLED typename detail::ellint_3_result<T1, T2, T3>::type ellint_3(T1 k, T2 v, T3 phi);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3> ellint_3(T1 k, T2 v, T3 phi, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> ellint_3(T1 k, T2 v);

   // Factorial functions.
   // Note: not for integral types, at present.
   BOOST_MATH_EXPORT template <class RT>
   struct max_factorial;
   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED RT factorial(unsigned int);
   BOOST_MATH_EXPORT template <class RT, class Policy>
   BOOST_MATH_GPU_ENABLED RT factorial(unsigned int, const Policy& pol);
   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED RT unchecked_factorial(unsigned int BOOST_MATH_APPEND_EXPLICIT_TEMPLATE_TYPE(RT));
   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED RT double_factorial(unsigned i);
   BOOST_MATH_EXPORT template <class RT, class Policy>
   BOOST_MATH_GPU_ENABLED RT double_factorial(unsigned i, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT>
   tools::promote_args_t<RT> falling_factorial(RT x, unsigned n);

   BOOST_MATH_EXPORT template <class RT, class Policy>
   tools::promote_args_t<RT> falling_factorial(RT x, unsigned n, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT>
   tools::promote_args_t<RT> rising_factorial(RT x, int n);

   BOOST_MATH_EXPORT template <class RT, class Policy>
   tools::promote_args_t<RT> rising_factorial(RT x, int n, const Policy& pol);

   // Gamma functions.
   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> tgamma(RT z);

   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> tgamma1pm1(RT z);

   BOOST_MATH_EXPORT template <class RT, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> tgamma1pm1(RT z, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> tgamma(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> tgamma(RT1 a, RT2 z, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> lgamma(RT z, int* sign);

   BOOST_MATH_EXPORT template <class RT, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> lgamma(RT z, int* sign, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> lgamma(RT x);

   BOOST_MATH_EXPORT template <class RT, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> lgamma(RT x, const Policy& pol);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> tgamma_lower(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> tgamma_lower(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> gamma_q(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> gamma_q(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> lgamma_q(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> lgamma_q(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> lgamma_p(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> lgamma_p(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> ligamma(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> ligamma(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> ligamma_lower(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> ligamma_lower(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class RT1, class RT2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> gamma_p(RT1 a, RT2 z);

   BOOST_MATH_EXPORT template <class RT1, class RT2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT1, RT2> gamma_p(RT1 a, RT2 z, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> tgamma_delta_ratio(T1 z, T2 delta);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> tgamma_delta_ratio(T1 z, T2 delta, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> tgamma_ratio(T1 a, T2 b);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> tgamma_ratio(T1 a, T2 b, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_p_derivative(T1 a, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_p_derivative(T1 a, T2 x, const Policy&);

   // gamma inverse.
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_p_inv(T1 a, T2 p);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_p_inva(T1 a, T2 p, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_p_inva(T1 a, T2 p);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_p_inv(T1 a, T2 p, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_q_inv(T1 a, T2 q);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_q_inv(T1 a, T2 q, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_q_inva(T1 a, T2 q);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2> gamma_q_inva(T1 a, T2 q, const Policy&);

   // digamma:
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> digamma(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> digamma(T x, const Policy&);

   // trigamma:
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> trigamma(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> trigamma(T x, const Policy&);

   // polygamma:
   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T> polygamma(int n, T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T> polygamma(int n, T x, const Policy&);

   // Hypotenuse function sqrt(x ^ 2 + y ^ 2).
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2>
         hypot(T1 x, T2 y);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy, BOOST_MATH_NAMESPACE::enable_if_t<policies::is_policy_v<Policy>, bool> = true>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2>
         hypot(T1 x, T2 y, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, BOOST_MATH_NAMESPACE::enable_if_t<!policies::is_policy_v<T3>, bool> = true>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
      hypot(T1 x, T2 y, T3 z);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2, T3>
      hypot(T1 x, T2 y, T3 z, const Policy& pol);

   // cbrt - cube root.
   BOOST_MATH_EXPORT template <class RT>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> cbrt(RT z);

   BOOST_MATH_EXPORT template <class RT, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<RT> cbrt(RT z, const Policy&);

   // log1p is log(x + 1)
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> log1p(T);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> log1p(T, const Policy&);

   // log1pmx is log(x + 1) - x
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> log1pmx(T);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> log1pmx(T, const Policy&);

   // Exp (x) minus 1 functions.
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> expm1(T);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> expm1(T, const Policy&);

   // Power - 1
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2>
         powm1(const T1 a, const T2 z);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T1, T2>
         powm1(const T1 a, const T2 z, const Policy&);

   // sqrt(1+x) - 1
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> sqrt1pm1(const T& val);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> sqrt1pm1(const T& val, const Policy&);

   // sinus cardinals:
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> sinc_pi(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> sinc_pi(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T> sinhc_pi(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T> sinhc_pi(T x, const Policy&);

   // inverse hyperbolics:
   BOOST_MATH_EXPORT template<typename T>
   tools::promote_args_t<T> asinh(T x);

   BOOST_MATH_EXPORT template<typename T, class Policy>
   tools::promote_args_t<T> asinh(T x, const Policy&);

   BOOST_MATH_EXPORT template<typename T>
   tools::promote_args_t<T> acosh(T x);

   BOOST_MATH_EXPORT template<typename T, class Policy>
   tools::promote_args_t<T> acosh(T x, const Policy&);

   BOOST_MATH_EXPORT template<typename T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> atanh(T x);

   BOOST_MATH_EXPORT template<typename T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> atanh(T x, const Policy&);

   namespace detail{

      typedef BOOST_MATH_NAMESPACE::integral_constant<int, 0> bessel_no_int_tag;      // No integer optimisation possible.
      typedef BOOST_MATH_NAMESPACE::integral_constant<int, 1> bessel_maybe_int_tag;   // Maybe integer optimisation.
      typedef BOOST_MATH_NAMESPACE::integral_constant<int, 2> bessel_int_tag;         // Definite integer optimisation.

      template <class T1, class T2, class Policy>
      struct bessel_traits
      {
         using result_type = typename BOOST_MATH_NAMESPACE::conditional<
            BOOST_MATH_NAMESPACE::is_integral<T1>::value,
            typename tools::promote_args<T2>::type,
            tools::promote_args_t<T1, T2>
         >::type;

         typedef typename policies::precision<result_type, Policy>::type precision_type;

         using optimisation_tag = typename BOOST_MATH_NAMESPACE::conditional<
            (precision_type::value <= 0 || precision_type::value > 64),
            bessel_no_int_tag,
            typename BOOST_MATH_NAMESPACE::conditional<
               BOOST_MATH_NAMESPACE::is_integral<T1>::value,
               bessel_int_tag,
               bessel_maybe_int_tag
            >::type
         >::type;

         using optimisation_tag128 = typename BOOST_MATH_NAMESPACE::conditional<
            (precision_type::value <= 0 || precision_type::value > 113),
            bessel_no_int_tag,
            typename BOOST_MATH_NAMESPACE::conditional<
               BOOST_MATH_NAMESPACE::is_integral<T1>::value,
               bessel_int_tag,
               bessel_maybe_int_tag
            >::type
         >::type;
      };
   } // detail

   // Bessel functions:
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_bessel_j(T1 v, T2 x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_bessel_j_prime(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_bessel_j(T1 v, T2 x);
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_bessel_j_prime(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, Policy>::result_type sph_bessel(unsigned v, T x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, Policy>::result_type sph_bessel_prime(unsigned v, T x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, policies::policy<> >::result_type sph_bessel(unsigned v, T x);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, policies::policy<> >::result_type sph_bessel_prime(unsigned v, T x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_bessel_i(T1 v, T2 x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_bessel_i_prime(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_bessel_i(T1 v, T2 x);
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_bessel_i_prime(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_bessel_k(T1 v, T2 x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_bessel_k_prime(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_bessel_k(T1 v, T2 x);
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_bessel_k_prime(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_neumann(T1 v, T2 x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, Policy>::result_type cyl_neumann_prime(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_neumann(T1 v, T2 x);
   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type cyl_neumann_prime(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, Policy>::result_type sph_neumann(unsigned v, T x, const Policy& pol);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, Policy>::result_type sph_neumann_prime(unsigned v, T x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, policies::policy<> >::result_type sph_neumann(unsigned v, T x);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, policies::policy<> >::result_type sph_neumann_prime(unsigned v, T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, Policy>::result_type cyl_bessel_j_zero(T v, int m, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, policies::policy<> >::result_type cyl_bessel_j_zero(T v, int m);

   BOOST_MATH_EXPORT template <class T, class OutputIterator>
   BOOST_MATH_GPU_ENABLED OutputIterator cyl_bessel_j_zero(T v,
                          int start_index,
                          unsigned number_of_zeros,
                          OutputIterator out_it);

   BOOST_MATH_EXPORT template <class T, class OutputIterator, class Policy>
   BOOST_MATH_GPU_ENABLED OutputIterator cyl_bessel_j_zero(T v,
                          int start_index,
                          unsigned number_of_zeros,
                          OutputIterator out_it,
                          const Policy&);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, Policy>::result_type cyl_neumann_zero(T v, int m, const Policy& pol);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename detail::bessel_traits<T, T, policies::policy<> >::result_type cyl_neumann_zero(T v, int m);

   BOOST_MATH_EXPORT template <class T, class OutputIterator>
   BOOST_MATH_GPU_ENABLED OutputIterator cyl_neumann_zero(T v,
                         int start_index,
                         unsigned number_of_zeros,
                         OutputIterator out_it);

   BOOST_MATH_EXPORT template <class T, class OutputIterator, class Policy>
   BOOST_MATH_GPU_ENABLED OutputIterator cyl_neumann_zero(T v,
                         int start_index,
                         unsigned number_of_zeros,
                         OutputIterator out_it,
                         const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type> cyl_hankel_1(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, Policy>::result_type> cyl_hankel_1(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, Policy>::result_type> cyl_hankel_2(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type> cyl_hankel_2(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, Policy>::result_type> sph_hankel_1(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type> sph_hankel_1(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, Policy>::result_type> sph_hankel_2(T1 v, T2 x, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::complex<typename detail::bessel_traits<T1, T2, policies::policy<> >::result_type> sph_hankel_2(T1 v, T2 x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_ai(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_ai(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_bi(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_bi(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_ai_prime(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_ai_prime(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_bi_prime(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> airy_bi_prime(T x);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED T airy_ai_zero(int m);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED T airy_ai_zero(int m, const Policy&);

   BOOST_MATH_EXPORT template <class OutputIterator>
   BOOST_MATH_GPU_ENABLED OutputIterator airy_ai_zero(
                     int start_index,
                     unsigned number_of_zeros,
                     OutputIterator out_it);
   BOOST_MATH_EXPORT template <class OutputIterator, class Policy>
   BOOST_MATH_GPU_ENABLED OutputIterator airy_ai_zero(
                     int start_index,
                     unsigned number_of_zeros,
                     OutputIterator out_it,
                     const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED T airy_bi_zero(int m);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED T airy_bi_zero(int m, const Policy&);

   BOOST_MATH_EXPORT template <class OutputIterator>
   BOOST_MATH_GPU_ENABLED OutputIterator airy_bi_zero(
                     int start_index,
                     unsigned number_of_zeros,
                     OutputIterator out_it);
   BOOST_MATH_EXPORT template <class OutputIterator, class Policy>
   BOOST_MATH_GPU_ENABLED OutputIterator airy_bi_zero(
                     int start_index,
                     unsigned number_of_zeros,
                     OutputIterator out_it,
                     const Policy&);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> sin_pi(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> sin_pi(T x);

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> cos_pi(T x, const Policy&);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> cos_pi(T x);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED int fpclassify BOOST_NO_MACRO_EXPAND(T t);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED bool isfinite BOOST_NO_MACRO_EXPAND(T z);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED bool isinf BOOST_NO_MACRO_EXPAND(T t);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED bool isnan BOOST_NO_MACRO_EXPAND(T t);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED bool isnormal BOOST_NO_MACRO_EXPAND(T t);

   BOOST_MATH_EXPORT template<class T>
   BOOST_MATH_GPU_ENABLED int signbit BOOST_NO_MACRO_EXPAND(T x);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED int sign BOOST_NO_MACRO_EXPAND(const T& z);

   BOOST_MATH_EXPORT template <class T, class U>
   BOOST_MATH_GPU_ENABLED typename tools::promote_args_permissive<T, U>::type 
   copysign BOOST_NO_MACRO_EXPAND(const T& x, const U& y);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED typename tools::promote_args_permissive<T>::type 
   changesign BOOST_NO_MACRO_EXPAND(const T& z);

   // Exponential integrals:
   namespace detail{

   template <class T, class U>
   struct expint_result
   {
      typedef typename BOOST_MATH_NAMESPACE::conditional<
         policies::is_policy<U>::value,
         tools::promote_args_t<T>,
         typename tools::promote_args<U>::type
      >::type type;
   };

   } // namespace detail

   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> expint(unsigned n, T z, const Policy&);

   BOOST_MATH_EXPORT template <class T, class U>
   BOOST_MATH_GPU_ENABLED typename detail::expint_result<T, U>::type expint(T const z, U const u);

   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_GPU_ENABLED tools::promote_args_t<T> expint(T z);

   // Zeta:
   template <class T, class Policy>
   tools::promote_args_t<T> zeta(T s, const Policy&);

   // Owen's T function:
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy>
   tools::promote_args_t<T1, T2> owens_t(T1 h, T2 a, const Policy& pol);

   BOOST_MATH_EXPORT template <class T1, class T2>
   tools::promote_args_t<T1, T2> owens_t(T1 h, T2 a);

   // Jacobi Functions:
   BOOST_MATH_EXPORT template <class T, class U, class V, class Policy>
   tools::promote_args_t<T, U, V> jacobi_elliptic(T k, U theta, V* pcn, V* pdn, const Policy&);

   BOOST_MATH_EXPORT template <class T, class U, class V>
   tools::promote_args_t<T, U, V> jacobi_elliptic(T k, U theta, V* pcn = 0, V* pdn = 0);

   BOOST_MATH_EXPORT template <class U, class T, class Policy>
   tools::promote_args_t<T, U> jacobi_sn(U k, T theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class U, class T>
   tools::promote_args_t<T, U> jacobi_sn(U k, T theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_cn(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_cn(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_dn(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_dn(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_cd(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_cd(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_dc(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_dc(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_ns(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_ns(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_sd(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_sd(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_ds(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_ds(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_nc(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_nc(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_nd(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_nd(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_sc(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_sc(T k, U theta);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_cs(T k, U theta, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_cs(T k, U theta);

   // Jacobi Theta Functions:
   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta1(T z, U q, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta1(T z, U q);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta2(T z, U q, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta2(T z, U q);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta3(T z, U q, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta3(T z, U q);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta4(T z, U q, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta4(T z, U q);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta1tau(T z, U tau, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta1tau(T z, U tau);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta2tau(T z, U tau, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta2tau(T z, U tau);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta3tau(T z, U tau, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta3tau(T z, U tau);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta4tau(T z, U tau, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta4tau(T z, U tau);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta3m1(T z, U q, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta3m1(T z, U q);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta4m1(T z, U q, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta4m1(T z, U q);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta3m1tau(T z, U tau, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta3m1tau(T z, U tau);

   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> jacobi_theta4m1tau(T z, U tau, const Policy& pol);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> jacobi_theta4m1tau(T z, U tau);


   template <class T>
   tools::promote_args_t<T> zeta(T s);

   // pow:
   BOOST_MATH_EXPORT template <int N, typename T, class Policy>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_CXX14_CONSTEXPR tools::promote_args_t<T> pow(T base, const Policy& policy);

   BOOST_MATH_EXPORT template <int N, typename T>
   BOOST_MATH_GPU_ENABLED BOOST_MATH_CXX14_CONSTEXPR tools::promote_args_t<T> pow(T base);

   // next:
   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> nextafter(const T&, const U&, const Policy&);
   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> nextafter(const T&, const U&);
   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T> float_next(const T&, const Policy&);
   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T> float_next(const T&);
   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T> float_prior(const T&, const Policy&);
   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T> float_prior(const T&);
   BOOST_MATH_EXPORT template <class T, class U, class Policy>
   tools::promote_args_t<T, U> float_distance(const T&, const U&, const Policy&);
   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> float_distance(const T&, const U&);
   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T> float_advance(T val, int distance, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T> float_advance(const T& val, int distance);

   BOOST_MATH_EXPORT template <class T, class Policy>
   tools::promote_args_t<T> ulp(const T& val, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   tools::promote_args_t<T> ulp(const T& val);

   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> relative_difference(const T&, const U&);
   BOOST_MATH_EXPORT template <class T, class U>
   tools::promote_args_t<T, U> epsilon_difference(const T&, const U&);

   BOOST_MATH_EXPORT template<class T>
   BOOST_MATH_CONSTEXPR_TABLE_FUNCTION T unchecked_bernoulli_b2n(const std::size_t n);
   BOOST_MATH_EXPORT template <class T, class Policy>
   T bernoulli_b2n(const int i, const Policy &pol);
   BOOST_MATH_EXPORT template <class T>
   T bernoulli_b2n(const int i);
   BOOST_MATH_EXPORT template <class T, class OutputIterator, class Policy>
   OutputIterator bernoulli_b2n(const int start_index,
                                       const unsigned number_of_bernoullis_b2n,
                                       OutputIterator out_it,
                                       const Policy& pol);
   BOOST_MATH_EXPORT template <class T, class OutputIterator>
   OutputIterator bernoulli_b2n(const int start_index,
                                       const unsigned number_of_bernoullis_b2n,
                                       OutputIterator out_it);
   BOOST_MATH_EXPORT template <class T, class Policy>
   T tangent_t2n(const int i, const Policy &pol);
   BOOST_MATH_EXPORT template <class T>
   T tangent_t2n(const int i);
   BOOST_MATH_EXPORT template <class T, class OutputIterator, class Policy>
   OutputIterator tangent_t2n(const int start_index,
                                       const unsigned number_of_bernoullis_b2n,
                                       OutputIterator out_it,
                                       const Policy& pol);
   BOOST_MATH_EXPORT template <class T, class OutputIterator>
   OutputIterator tangent_t2n(const int start_index,
                                       const unsigned number_of_bernoullis_b2n,
                                       OutputIterator out_it);

   // Lambert W:
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_w0(T z, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_w0(T z);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_wm1(T z, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_wm1(T z);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_w0_prime(T z, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_w0_prime(T z);
   BOOST_MATH_EXPORT template <class T, class Policy>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_wm1_prime(T z, const Policy& pol);
   BOOST_MATH_EXPORT template <class T>
   BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_wm1_prime(T z);

   // Hypergeometrics:
   BOOST_MATH_EXPORT template <class T1, class T2> tools::promote_args_t<T1, T2> hypergeometric_1F0(T1 a, T2 z);
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy> tools::promote_args_t<T1, T2> hypergeometric_1F0(T1 a, T2 z, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2> tools::promote_args_t<T1, T2> hypergeometric_0F1(T1 b, T2 z);
   BOOST_MATH_EXPORT template <class T1, class T2, class Policy> tools::promote_args_t<T1, T2> hypergeometric_0F1(T1 b, T2 z, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3> tools::promote_args_t<T1, T2, T3> hypergeometric_2F0(T1 a1, T2 a2, T3 z);
   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy> tools::promote_args_t<T1, T2, T3> hypergeometric_2F0(T1 a1, T2 a2, T3 z, const Policy&);

   BOOST_MATH_EXPORT template <class T1, class T2, class T3> tools::promote_args_t<T1, T2, T3> hypergeometric_1F1(T1 a, T2 b, T3 z);
   BOOST_MATH_EXPORT template <class T1, class T2, class T3, class Policy> tools::promote_args_t<T1, T2, T3> hypergeometric_1F1(T1 a, T2 b, T3 z, const Policy&);


    BOOST_MATH_NAMESPACE_END

#define BOOST_MATH_DETAIL_LL_FUNC(Policy)\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T modf(const T& v, long long* ipart){ using BOOST_MATH_NAMESPACE::modf; return modf(v, ipart, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline long long lltrunc(const T& v){ using BOOST_MATH_NAMESPACE::lltrunc; return lltrunc(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline long long llround(const T& v){ using BOOST_MATH_NAMESPACE::llround; return llround(v, Policy()); }\

#  define BOOST_MATH_DETAIL_11_FUNC(Policy)\
   template <class T, class U, class V>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> hypergeometric_1F1(const T& a, const U& b, const V& z)\
   { return BOOST_MATH_NAMESPACE::hypergeometric_1F1(a, b, z, Policy()); }\

#define BOOST_MATH_DECLARE_SPECIAL_FUNCTIONS(Policy)\
   \
   BOOST_MATH_DETAIL_LL_FUNC(Policy)\
   BOOST_MATH_DETAIL_11_FUNC(Policy)\
   \
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> \
   beta(RT1 a, RT2 b) { return ::BOOST_MATH_NAMESPACE::beta(a, b, Policy()); }\
\
   template <class RT1, class RT2, class A>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, A> \
   beta(RT1 a, RT2 b, A x){ return ::BOOST_MATH_NAMESPACE::beta(a, b, x, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> \
   lbeta(RT1 a, RT2 b) { return ::BOOST_MATH_NAMESPACE::lbeta(a, b, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   betac(RT1 a, RT2 b, RT3 x) { return ::BOOST_MATH_NAMESPACE::betac(a, b, x, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibeta(RT1 a, RT2 b, RT3 x){ return ::BOOST_MATH_NAMESPACE::ibeta(a, b, x, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibetac(RT1 a, RT2 b, RT3 x){ return ::BOOST_MATH_NAMESPACE::ibetac(a, b, x, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   libeta(RT1 a, RT2 b, RT3 x){ return ::BOOST_MATH_NAMESPACE::libeta(a, b, x, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   libetac(RT1 a, RT2 b, RT3 x){ return ::BOOST_MATH_NAMESPACE::libetac(a, b, x, Policy()); }\
\
   template <class T1, class T2, class T3, class T4>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3, T4>  \
   ibeta_inv(T1 a, T2 b, T3 p, T4* py){ return ::BOOST_MATH_NAMESPACE::ibeta_inv(a, b, p, py, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibeta_inv(RT1 a, RT2 b, RT3 p){ return ::BOOST_MATH_NAMESPACE::ibeta_inv(a, b, p, Policy()); }\
\
   template <class T1, class T2, class T3, class T4>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3, T4> \
   ibetac_inv(T1 a, T2 b, T3 q, T4* py){ return ::BOOST_MATH_NAMESPACE::ibetac_inv(a, b, q, py, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibeta_inva(RT1 a, RT2 b, RT3 p){ return ::BOOST_MATH_NAMESPACE::ibeta_inva(a, b, p, Policy()); }\
\
   template <class T1, class T2, class T3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3> \
   ibetac_inva(T1 a, T2 b, T3 q){ return ::BOOST_MATH_NAMESPACE::ibetac_inva(a, b, q, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibeta_invb(RT1 a, RT2 b, RT3 p){ return ::BOOST_MATH_NAMESPACE::ibeta_invb(a, b, p, Policy()); }\
\
   template <class T1, class T2, class T3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3> \
   ibetac_invb(T1 a, T2 b, T3 q){ return ::BOOST_MATH_NAMESPACE::ibetac_invb(a, b, q, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibetac_inv(RT1 a, RT2 b, RT3 q){ return ::BOOST_MATH_NAMESPACE::ibetac_inv(a, b, q, Policy()); }\
\
   template <class RT1, class RT2, class RT3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2, RT3> \
   ibeta_derivative(RT1 a, RT2 b, RT3 x){ return ::BOOST_MATH_NAMESPACE::ibeta_derivative(a, b, x, Policy()); }\
\
   template <class T> BOOST_MATH_GPU_ENABLED T binomial_coefficient(unsigned n, unsigned k){ return ::BOOST_MATH_NAMESPACE::binomial_coefficient<T, Policy>(n, k, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> erf(RT z) { return ::BOOST_MATH_NAMESPACE::erf(z, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> erfc(RT z){ return ::BOOST_MATH_NAMESPACE::erfc(z, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> erf_inv(RT z) { return ::BOOST_MATH_NAMESPACE::erf_inv(z, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> erfc_inv(RT z){ return ::BOOST_MATH_NAMESPACE::erfc_inv(z, Policy()); }\
\
   using BOOST_MATH_NAMESPACE::legendre_next;\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> \
   legendre_p(int l, T x){ return ::BOOST_MATH_NAMESPACE::legendre_p(l, x, Policy()); }\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> \
   legendre_p_prime(int l, T x){ return ::BOOST_MATH_NAMESPACE::legendre_p(l, x, Policy()); }\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> \
   legendre_q(unsigned l, T x){ return ::BOOST_MATH_NAMESPACE::legendre_q(l, x, Policy()); }\
\
   using ::BOOST_MATH_NAMESPACE::legendre_next;\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> \
   legendre_p(int l, int m, T x){ return ::BOOST_MATH_NAMESPACE::legendre_p(l, m, x, Policy()); }\
\
   using ::BOOST_MATH_NAMESPACE::laguerre_next;\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> \
   laguerre(unsigned n, T x){ return ::BOOST_MATH_NAMESPACE::laguerre(n, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::laguerre_result<T1, T2>::type \
   laguerre(unsigned n, T1 m, T2 x) { return ::BOOST_MATH_NAMESPACE::laguerre(n, m, x, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> \
   hermite(unsigned n, T x){ return ::BOOST_MATH_NAMESPACE::hermite(n, x, Policy()); }\
\
   using BOOST_MATH_NAMESPACE::hermite_next;\
\
   template <class T>\
   inline std::vector<T> hermite_zeros(unsigned n){ return ::BOOST_MATH_NAMESPACE::hermite_zeros<T>(n, Policy()); }\
\
   template <class T>\
   inline std::vector<T> laguerre_zeros(unsigned n, T alpha = 0){ return ::BOOST_MATH_NAMESPACE::laguerre_zeros<T>(n, alpha, Policy()); }\
\
   template <class T>\
   inline std::vector<T> jacobi_zeros(unsigned n, T alpha, T beta){ return ::BOOST_MATH_NAMESPACE::jacobi_zeros<T>(n, alpha, beta, Policy()); }\
\
   using BOOST_MATH_NAMESPACE::chebyshev_next;\
\
  template<class Real>\
  Real chebyshev_t(unsigned n, Real const & x){ return ::BOOST_MATH_NAMESPACE::chebyshev_t(n, x, Policy()); }\
\
  template<class Real>\
  Real chebyshev_u(unsigned n, Real const & x){ return ::BOOST_MATH_NAMESPACE::chebyshev_u(n, x, Policy()); }\
\
  template<class Real>\
  Real chebyshev_t_prime(unsigned n, Real const & x){ return ::BOOST_MATH_NAMESPACE::chebyshev_t_prime(n, x, Policy()); }\
\
  using ::BOOST_MATH_NAMESPACE::chebyshev_clenshaw_recurrence;\
\
   template <class T1, class T2>\
   inline std::complex<BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2>> \
   spherical_harmonic(unsigned n, int m, T1 theta, T2 phi){ return BOOST_MATH_NAMESPACE::spherical_harmonic(n, m, theta, phi, Policy()); }\
\
   template <class T1, class T2>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> \
   spherical_harmonic_r(unsigned n, int m, T1 theta, T2 phi){ return ::BOOST_MATH_NAMESPACE::spherical_harmonic_r(n, m, theta, phi, Policy()); }\
\
   template <class T1, class T2>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> \
   spherical_harmonic_i(unsigned n, int m, T1 theta, T2 phi){ return BOOST_MATH_NAMESPACE::spherical_harmonic_i(n, m, theta, phi, Policy()); }\
\
   template <class T1, class T2, class Policy>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> \
      spherical_harmonic_i(unsigned n, int m, T1 theta, T2 phi, const Policy& pol);\
\
   template <class T1, class T2, class T3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3> \
   ellint_rf(T1 x, T2 y, T3 z){ return ::BOOST_MATH_NAMESPACE::ellint_rf(x, y, z, Policy()); }\
\
   template <class T1, class T2, class T3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3> \
   ellint_rd(T1 x, T2 y, T3 z){ return ::BOOST_MATH_NAMESPACE::ellint_rd(x, y, z, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> \
   ellint_rc(T1 x, T2 y){ return ::BOOST_MATH_NAMESPACE::ellint_rc(x, y, Policy()); }\
\
   template <class T1, class T2, class T3, class T4>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3, T4> \
   ellint_rj(T1 x, T2 y, T3 z, T4 p){ return BOOST_MATH_NAMESPACE::ellint_rj(x, y, z, p, Policy()); }\
\
   template <class T1, class T2, class T3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3> \
   ellint_rg(T1 x, T2 y, T3 z){ return ::BOOST_MATH_NAMESPACE::ellint_rg(x, y, z, Policy()); }\
   \
   template <typename T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> ellint_2(T k){ return BOOST_MATH_NAMESPACE::ellint_2(k, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> ellint_2(T1 k, T2 phi){ return BOOST_MATH_NAMESPACE::ellint_2(k, phi, Policy()); }\
\
   template <typename T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> ellint_d(T k){ return BOOST_MATH_NAMESPACE::ellint_d(k, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> ellint_d(T1 k, T2 phi){ return BOOST_MATH_NAMESPACE::ellint_d(k, phi, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> jacobi_zeta(T1 k, T2 phi){ return BOOST_MATH_NAMESPACE::jacobi_zeta(k, phi, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> heuman_lambda(T1 k, T2 phi){ return BOOST_MATH_NAMESPACE::heuman_lambda(k, phi, Policy()); }\
\
   template <typename T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> ellint_1(T k){ return BOOST_MATH_NAMESPACE::ellint_1(k, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> ellint_1(T1 k, T2 phi){ return BOOST_MATH_NAMESPACE::ellint_1(k, phi, Policy()); }\
\
   template <class T1, class T2, class T3>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2, T3> ellint_3(T1 k, T2 v, T3 phi){ return BOOST_MATH_NAMESPACE::ellint_3(k, v, phi, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> ellint_3(T1 k, T2 v){ return BOOST_MATH_NAMESPACE::ellint_3(k, v, Policy()); }\
\
   using BOOST_MATH_NAMESPACE::max_factorial;\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline RT factorial(unsigned int i) { return BOOST_MATH_NAMESPACE::factorial<RT>(i, Policy()); }\
   using BOOST_MATH_NAMESPACE::unchecked_factorial;\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline RT double_factorial(unsigned i){ return BOOST_MATH_NAMESPACE::double_factorial<RT>(i, Policy()); }\
   template <class RT>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> falling_factorial(RT x, unsigned n){ return BOOST_MATH_NAMESPACE::falling_factorial(x, n, Policy()); }\
   template <class RT>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> rising_factorial(RT x, unsigned n){ return BOOST_MATH_NAMESPACE::rising_factorial(x, n, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> tgamma(RT z){ return BOOST_MATH_NAMESPACE::tgamma(z, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> tgamma1pm1(RT z){ return BOOST_MATH_NAMESPACE::tgamma1pm1(z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> tgamma(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::tgamma(a, z, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> lgamma(RT z, int* sign){ return BOOST_MATH_NAMESPACE::lgamma(z, sign, Policy()); }\
\
   template <class RT>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> lgamma(RT x){ return BOOST_MATH_NAMESPACE::lgamma(x, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> tgamma_lower(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::tgamma_lower(a, z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> gamma_q(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::gamma_q(a, z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> lgamma_q(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::lgamma_q(a, z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> lgamma_p(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::lgamma_p(a, z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> ligamma(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::ligamma(a, z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> ligamma_lower(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::ligamma_lower(a, z, Policy()); }\
\
   template <class RT1, class RT2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> gamma_p(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::gamma_p(a, z, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> tgamma_delta_ratio(T1 z, T2 delta){ return BOOST_MATH_NAMESPACE::tgamma_delta_ratio(z, delta, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> tgamma_ratio(T1 a, T2 b) { return BOOST_MATH_NAMESPACE::tgamma_ratio(a, b, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> gamma_p_derivative(T1 a, T2 x){ return BOOST_MATH_NAMESPACE::gamma_p_derivative(a, x, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> gamma_p_inv(T1 a, T2 p){ return BOOST_MATH_NAMESPACE::gamma_p_inv(a, p, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> gamma_p_inva(T1 a, T2 p){ return BOOST_MATH_NAMESPACE::gamma_p_inva(a, p, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> gamma_q_inv(T1 a, T2 q){ return BOOST_MATH_NAMESPACE::gamma_q_inv(a, q, Policy()); }\
\
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> gamma_q_inva(T1 a, T2 q){ return BOOST_MATH_NAMESPACE::gamma_q_inva(a, q, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> digamma(T x){ return BOOST_MATH_NAMESPACE::digamma(x, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> trigamma(T x){ return BOOST_MATH_NAMESPACE::trigamma(x, Policy()); }\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> polygamma(int n, T x){ return BOOST_MATH_NAMESPACE::polygamma(n, x, Policy()); }\
   \
   template <class T1, class T2>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> \
   BOOST_MATH_GPU_ENABLED hypot(T1 x, T2 y){ return BOOST_MATH_NAMESPACE::hypot(x, y, Policy()); }\
\
   template <class RT>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT> cbrt(RT z){ return BOOST_MATH_NAMESPACE::cbrt(z, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> log1p(T x){ return BOOST_MATH_NAMESPACE::log1p(x, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> log1pmx(T x){ return BOOST_MATH_NAMESPACE::log1pmx(x, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> expm1(T x){ return BOOST_MATH_NAMESPACE::expm1(x, Policy()); }\
\
   template <class T1, class T2>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T1, T2> \
   BOOST_MATH_GPU_ENABLED powm1(const T1 a, const T2 z){ return BOOST_MATH_NAMESPACE::powm1(a, z, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> sqrt1pm1(const T& val){ return BOOST_MATH_NAMESPACE::sqrt1pm1(val, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> sinc_pi(T x){ return BOOST_MATH_NAMESPACE::sinc_pi(x, Policy()); }\
\
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> sinhc_pi(T x){ return BOOST_MATH_NAMESPACE::sinhc_pi(x, Policy()); }\
\
   template<typename T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> asinh(const T x){ return BOOST_MATH_NAMESPACE::asinh(x, Policy()); }\
\
   template<typename T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> acosh(const T x){ return BOOST_MATH_NAMESPACE::acosh(x, Policy()); }\
\
   template<typename T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> atanh(const T x){ return BOOST_MATH_NAMESPACE::atanh(x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type cyl_bessel_j(T1 v, T2 x)\
   { return BOOST_MATH_NAMESPACE::cyl_bessel_j(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type cyl_bessel_j_prime(T1 v, T2 x)\
   { return BOOST_MATH_NAMESPACE::cyl_bessel_j_prime(v, x, Policy()); }\
\
   template <class T>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T, T, Policy >::result_type sph_bessel(unsigned v, T x)\
   { return BOOST_MATH_NAMESPACE::sph_bessel(v, x, Policy()); }\
\
   template <class T>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T, T, Policy >::result_type sph_bessel_prime(unsigned v, T x)\
   { return BOOST_MATH_NAMESPACE::sph_bessel_prime(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type \
   cyl_bessel_i(T1 v, T2 x) { return BOOST_MATH_NAMESPACE::cyl_bessel_i(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type \
   cyl_bessel_i_prime(T1 v, T2 x) { return BOOST_MATH_NAMESPACE::cyl_bessel_i_prime(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type \
   cyl_bessel_k(T1 v, T2 x) { return BOOST_MATH_NAMESPACE::cyl_bessel_k(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type \
   cyl_bessel_k_prime(T1 v, T2 x) { return BOOST_MATH_NAMESPACE::cyl_bessel_k_prime(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type \
   cyl_neumann(T1 v, T2 x){ return BOOST_MATH_NAMESPACE::cyl_neumann(v, x, Policy()); }\
\
   template <class T1, class T2>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type \
   cyl_neumann_prime(T1 v, T2 x){ return BOOST_MATH_NAMESPACE::cyl_neumann_prime(v, x, Policy()); }\
\
   template <class T>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T, T, Policy >::result_type \
   sph_neumann(unsigned v, T x){ return BOOST_MATH_NAMESPACE::sph_neumann(v, x, Policy()); }\
\
   template <class T>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T, T, Policy >::result_type \
   sph_neumann_prime(unsigned v, T x){ return BOOST_MATH_NAMESPACE::sph_neumann_prime(v, x, Policy()); }\
\
   template <class T>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T, T, Policy >::result_type cyl_bessel_j_zero(T v, int m)\
   { return BOOST_MATH_NAMESPACE::cyl_bessel_j_zero(v, m, Policy()); }\
\
template <class OutputIterator, class T>\
   inline void cyl_bessel_j_zero(T v,\
                                 int start_index,\
                                 unsigned number_of_zeros,\
                                 OutputIterator out_it)\
   { BOOST_MATH_NAMESPACE::cyl_bessel_j_zero(v, start_index, number_of_zeros, out_it, Policy()); }\
\
   template <class T>\
   inline typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T, T, Policy >::result_type cyl_neumann_zero(T v, int m)\
   { return BOOST_MATH_NAMESPACE::cyl_neumann_zero(v, m, Policy()); }\
\
template <class OutputIterator, class T>\
   inline void cyl_neumann_zero(T v,\
                                int start_index,\
                                unsigned number_of_zeros,\
                                OutputIterator out_it)\
   { BOOST_MATH_NAMESPACE::cyl_neumann_zero(v, start_index, number_of_zeros, out_it, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> sin_pi(T x){ return BOOST_MATH_NAMESPACE::sin_pi(x, Policy()); }\
\
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> cos_pi(T x){ return BOOST_MATH_NAMESPACE::cos_pi(x, Policy()); }\
\
   using BOOST_MATH_NAMESPACE::fpclassify;\
   using BOOST_MATH_NAMESPACE::isfinite;\
   using BOOST_MATH_NAMESPACE::isinf;\
   using BOOST_MATH_NAMESPACE::isnan;\
   using BOOST_MATH_NAMESPACE::isnormal;\
   using BOOST_MATH_NAMESPACE::signbit;\
   using BOOST_MATH_NAMESPACE::sign;\
   using BOOST_MATH_NAMESPACE::copysign;\
   using BOOST_MATH_NAMESPACE::changesign;\
   \
   template <class T, class U>\
   BOOST_MATH_GPU_ENABLED inline typename BOOST_MATH_NAMESPACE::tools::promote_args_t<T,U> expint(T const& z, U const& u)\
   { return BOOST_MATH_NAMESPACE::expint(z, u, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> expint(T z){ return BOOST_MATH_NAMESPACE::expint(z, Policy()); }\
   \
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> zeta(T s){ return BOOST_MATH_NAMESPACE::zeta(s, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T round(const T& v){ using BOOST_MATH_NAMESPACE::round; return round(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline int iround(const T& v){ using BOOST_MATH_NAMESPACE::iround; return iround(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline long lround(const T& v){ using BOOST_MATH_NAMESPACE::lround; return lround(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T trunc(const T& v){ using BOOST_MATH_NAMESPACE::trunc; return trunc(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline int itrunc(const T& v){ using BOOST_MATH_NAMESPACE::itrunc; return itrunc(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline long ltrunc(const T& v){ using BOOST_MATH_NAMESPACE::ltrunc; return ltrunc(v, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T modf(const T& v, T* ipart){ using BOOST_MATH_NAMESPACE::modf; return modf(v, ipart, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T modf(const T& v, int* ipart){ using BOOST_MATH_NAMESPACE::modf; return modf(v, ipart, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T modf(const T& v, long* ipart){ using BOOST_MATH_NAMESPACE::modf; return modf(v, ipart, Policy()); }\
   \
   template <int N, class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> pow(T v){ return BOOST_MATH_NAMESPACE::pow<N>(v, Policy()); }\
   \
   template <class T> T nextafter(const T& a, const T& b){ return static_cast<T>(BOOST_MATH_NAMESPACE::nextafter(a, b, Policy())); }\
   template <class T> T float_next(const T& a){ return static_cast<T>(BOOST_MATH_NAMESPACE::float_next(a, Policy())); }\
   template <class T> T float_prior(const T& a){ return static_cast<T>(BOOST_MATH_NAMESPACE::float_prior(a, Policy())); }\
   template <class T> T float_distance(const T& a, const T& b){ return static_cast<T>(BOOST_MATH_NAMESPACE::float_distance(a, b, Policy())); }\
   template <class T> T ulp(const T& a){ return static_cast<T>(BOOST_MATH_NAMESPACE::ulp(a, Policy())); }\
   \
   template <class RT1, class RT2>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<RT1, RT2> owens_t(RT1 a, RT2 z){ return BOOST_MATH_NAMESPACE::owens_t(a, z, Policy()); }\
   \
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::complex<typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type> cyl_hankel_1(T1 v, T2 x)\
   {  return BOOST_MATH_NAMESPACE::cyl_hankel_1(v, x, Policy()); }\
   \
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::complex<typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type> cyl_hankel_2(T1 v, T2 x)\
   { return BOOST_MATH_NAMESPACE::cyl_hankel_2(v, x, Policy()); }\
   \
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::complex<typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type> sph_hankel_1(T1 v, T2 x)\
   { return BOOST_MATH_NAMESPACE::sph_hankel_1(v, x, Policy()); }\
   \
   template <class T1, class T2>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::complex<typename BOOST_MATH_NAMESPACE::detail::bessel_traits<T1, T2, Policy >::result_type> sph_hankel_2(T1 v, T2 x)\
   { return BOOST_MATH_NAMESPACE::sph_hankel_2(v, x, Policy()); }\
   \
   template <class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> jacobi_elliptic(T k, T theta, T* pcn, T* pdn)\
   { return static_cast<BOOST_MATH_NAMESPACE::tools::promote_args_t<T>>(BOOST_MATH_NAMESPACE::jacobi_elliptic(k, theta, pcn, pdn, Policy())); }\
   \
   template <class U, class T>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_sn(U k, T theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_sn(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_cn(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_cn(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_dn(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_dn(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_cd(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_cd(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_dc(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_dc(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_ns(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_ns(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_sd(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_sd(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_ds(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_ds(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_nc(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_nc(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_nd(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_nd(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_sc(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_sc(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_cs(T k, U theta)\
   { return BOOST_MATH_NAMESPACE::jacobi_cs(k, theta, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta1(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta1(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta2(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta2(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta3(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta3(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta4(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta4(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta1tau(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta1tau(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta2tau(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta2tau(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta3tau(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta3tau(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta4tau(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta4tau(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta3m1(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta3m1(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta4m1(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta4m1(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta3m1tau(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta3m1tau(z, q, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> jacobi_theta4m1tau(T z, U q)\
   { return BOOST_MATH_NAMESPACE::jacobi_theta4m1tau(z, q, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> airy_ai(T x)\
   {  return BOOST_MATH_NAMESPACE::airy_ai(x, Policy());  }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> airy_bi(T x)\
   {  return BOOST_MATH_NAMESPACE::airy_bi(x, Policy());  }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> airy_ai_prime(T x)\
   {  return BOOST_MATH_NAMESPACE::airy_ai_prime(x, Policy());  }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> airy_bi_prime(T x)\
   {  return BOOST_MATH_NAMESPACE::airy_bi_prime(x, Policy());  }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T airy_ai_zero(int m)\
   { return BOOST_MATH_NAMESPACE::airy_ai_zero<T>(m, Policy()); }\
   template <class T, class OutputIterator>\
   BOOST_MATH_GPU_ENABLED OutputIterator airy_ai_zero(int start_index, unsigned number_of_zeros, OutputIterator out_it)\
   { return BOOST_MATH_NAMESPACE::airy_ai_zero<T>(start_index, number_of_zeros, out_it, Policy()); }\
   \
   template <class T>\
   BOOST_MATH_GPU_ENABLED inline T airy_bi_zero(int m)\
   { return BOOST_MATH_NAMESPACE::airy_bi_zero<T>(m, Policy()); }\
   template <class T, class OutputIterator>\
   BOOST_MATH_GPU_ENABLED OutputIterator airy_bi_zero(int start_index, unsigned number_of_zeros, OutputIterator out_it)\
   { return BOOST_MATH_NAMESPACE::airy_bi_zero<T>(start_index, number_of_zeros, out_it, Policy()); }\
   \
   template <class T>\
   T bernoulli_b2n(const int i)\
   { return BOOST_MATH_NAMESPACE::bernoulli_b2n<T>(i, Policy()); }\
   template <class T, class OutputIterator>\
   OutputIterator bernoulli_b2n(int start_index, unsigned number_of_bernoullis_b2n, OutputIterator out_it)\
   { return BOOST_MATH_NAMESPACE::bernoulli_b2n<T>(start_index, number_of_bernoullis_b2n, out_it, Policy()); }\
   \
   template <class T>\
   T tangent_t2n(const int i)\
   { return BOOST_MATH_NAMESPACE::tangent_t2n<T>(i, Policy()); }\
   template <class T, class OutputIterator>\
   OutputIterator tangent_t2n(int start_index, unsigned number_of_bernoullis_b2n, OutputIterator out_it)\
   { return BOOST_MATH_NAMESPACE::tangent_t2n<T>(start_index, number_of_bernoullis_b2n, out_it, Policy()); }\
   \
   template <class T> inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_w0(T z) { return BOOST_MATH_NAMESPACE::lambert_w0(z, Policy()); }\
   template <class T> inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_wm1(T z) { return BOOST_MATH_NAMESPACE::lambert_wm1(z, Policy()); }\
   template <class T> inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_w0_prime(T z) { return BOOST_MATH_NAMESPACE::lambert_w0_prime(z, Policy()); }\
   template <class T> inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T> lambert_wm1_prime(T z) { return BOOST_MATH_NAMESPACE::lambert_wm1_prime(z, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> hypergeometric_1F0(const T& a, const U& z)\
   { return BOOST_MATH_NAMESPACE::hypergeometric_1F0(a, z, Policy()); }\
   \
   template <class T, class U>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> hypergeometric_0F1(const T& a, const U& z)\
   { return BOOST_MATH_NAMESPACE::hypergeometric_0F1(a, z, Policy()); }\
   \
   template <class T, class U, class V>\
   inline BOOST_MATH_NAMESPACE::tools::promote_args_t<T, U> hypergeometric_2F0(const T& a1, const U& a2, const V& z)\
   { return BOOST_MATH_NAMESPACE::hypergeometric_2F0(a1, a2, z, Policy()); }\
   \




#endif // BOOST_MATH_HAS_NVRTC

#endif // BOOST_MATH_SPECIAL_MATH_FWD_HPP
