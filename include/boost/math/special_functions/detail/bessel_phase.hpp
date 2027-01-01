//  (C) Copyright Nick Thompson 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_BESSEL_PHASE_HPP
#define BOOST_MATH_BESSEL_PHASE_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/big_constant.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/tools/rational.hpp>
#include <boost/math/constants/constants.hpp>

#if defined(__GNUC__) && defined(BOOST_MATH_USE_FLOAT128)
//
// Avoids "non-standard suffix on floating constant" with -Wpedantic, see bessel_j0.hpp.
//
#pragma GCC system_header
#endif

BOOST_MATH_NAMESPACE_BEGIN namespace detail{

// p + e = a * b exactly:
#ifdef BOOST_MATH_HAS_GPU_SUPPORT
BOOST_MATH_GPU_ENABLED inline void bessel_two_product(float a, float b, float& p, float& e)
{
   p = fma(a, b, 0.0f);
   e = fma(a, b, -p);
}
BOOST_MATH_GPU_ENABLED inline void bessel_two_product(double a, double b, double& p, double& e)
{
   p = fma(a, b, 0.0);
   e = fma(a, b, -p);
}
#endif
#ifndef BOOST_MATH_HAS_NVRTC
template <class T>
inline void bessel_two_product(T a, T b, T& p, T& e)
{
   const two_product<T> product;
   product(a, b, p, e);
}
#endif

//
// J(v, x) = M cos(theta) and Y(v, x) = M sin(theta), with theta = x - pi(v/2 + 1/4) + (4v^2 - 1)/(8x) + tail,
// https://dlmf.nist.gov/10.18.E18.  Returns the cosine or the sine.  The large terms cancel near a zero, so reduce theta by the
// closest zero before anything is rounded: see J. Harrison, "Fast and Accurate Bessel Function Computation",
// ARITH 2009, https://www.cl.cam.ac.uk/~jrh13/papers/bessel.pdf.  Needs x * epsilon^2 to be negligible.
//
template <class T>
BOOST_MATH_GPU_ENABLED inline T bessel_phase_sine(T v, T x, T tail, bool neumann)
{
   BOOST_MATH_STD_USING
   // q + q_err = (4v^2 - 1)/(8x):
   T c = (4 * v * v - 1) / 8;
   T q = c / x;
   T p, e; // LCOV_EXCL_LINE
   bessel_two_product(q, x, p, e);
   T q_err = ((c - p) - e) / x;
   // The closest zero is at theta = pi(k + offset - 1/4), and b + b_err = k + offset + v/2:
   T offset = neumann ? T(0.25f) : T(0.75f);
   T half_v = v / 2;
   T k = floor((x + q) * constants::one_div_pi<T>() - half_v - offset + 0.5f);
   T zero = k + offset;
   T b = zero + half_v;
   T b_err = two_sum_error(k, offset, zero) + two_sum_error(zero, half_v, b);
   // x - pi b, where sin(pi) is the rounding error of pi:
   bessel_two_product(b, constants::pi<T>(), p, e);
   T r = x - p;
   T t = r + q;
   T t_err = two_sum_error(r, q, t);
   t += t_err + (tail + (q_err - e - b * sin(constants::pi<T>()) - b_err * constants::pi<T>()));
   return (2 * floor(k / 2) == k) == neumann ? T(sin(t)) : T(-sin(t));
}

//
// J0 (or Y0) for x > 8.  Rational approximations in y = (8/x)^2 to (sqrt(pi x / 2) M - 1) / y and to x^3 times the
// tail of the phase, with relative errors of 1.8e-15 and 1.9e-16.
//
template <class T>
BOOST_MATH_GPU_ENABLED inline T bessel_0_large_x(T x, bool neumann)
{
   BOOST_MATH_STATIC const T PM[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -9.765624999999979813567e-4)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -2.228991070942942742494e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.495899850626487387282e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -3.398766863193902462487e-4)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -2.190145742541353836754e-5)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.563746461412287139671e-7))
   };
   BOOST_MATH_STATIC const T QM[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.308365762895065383764)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.589418933389570621288)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.846282485651091404389e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.973259668384770250762e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.90257699948858322033e-4))
   };
   BOOST_MATH_STATIC const T PP[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 6.510416666666665121052e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.44182006305025729861e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.981087363731188601943e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.445119998743778357545e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.693858248848488882474e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.507232035800964822034e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 7.747247701521724513324e-6))
   };
   BOOST_MATH_STATIC const T QP[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.8009324918451136109)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.76398247006024213438)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.437345077613901831373)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 5.118413032160312094907e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.886714037131796014839e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 7.33532545584995487771e-4))
   };
   BOOST_MATH_STD_USING
   T y = 8 / x;
   y *= y;
   T modulus = sqrt(constants::two_div_pi<T>() / x);
   modulus += modulus * y * tools::evaluate_rational(PM, QM, y);
   T tail = tools::evaluate_rational(PP, QP, y) / (x * x * x);
   return modulus * bessel_phase_sine(T(0), x, tail, neumann);
}

//
// J1 (or Y1) for x > 8.  Rational approximations in y = (8/x)^2 to (sqrt(pi x / 2) M - 1) / y and to x^3 times the
// tail of the phase, with relative errors of 7.6e-16 and 9.2e-17.
//
template <class T>
BOOST_MATH_GPU_ENABLED inline T bessel_1_large_x(T x, bool neumann)
{
   BOOST_MATH_STATIC const T PM[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.929687499999997504551e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 6.493496530288813538521e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.201227040098123002979e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 9.120309884815079851054e-4)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 5.571062387271550564764e-5)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.913595056248274495013e-7))
   };
   BOOST_MATH_STATIC const T QM[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.232560096921705779043)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.468944133534170507078)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.327925727931509156573e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.314734845297118447829e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.122905829877672226747e-4))
   };
   BOOST_MATH_STATIC const T PP[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.640624999999999810812e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -6.008879973438841061246e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -7.131227410790217930628e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -3.342488696404862270843e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -5.989182333716701747426e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -3.204791783969262400987e-3)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.5695519030809451751e-5))
   };
   BOOST_MATH_STATIC const T QP[] = {
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.697879073096015883309)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.473749634098687035648)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.183029397958142790199)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.287871703913432170304e-1)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.940323358992656304217e-2)),
      static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.658751557948682861619e-4))
   };
   BOOST_MATH_STD_USING
   T y = 8 / x;
   y *= y;
   T modulus = sqrt(constants::two_div_pi<T>() / x);
   modulus += modulus * y * tools::evaluate_rational(PM, QM, y);
   T tail = tools::evaluate_rational(PP, QP, y) / (x * x * x);
   return modulus * bessel_phase_sine(T(1), x, tail, neumann);
}

} BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_BESSEL_PHASE_HPP
