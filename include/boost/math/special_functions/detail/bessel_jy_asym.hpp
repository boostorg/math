//  Copyright (c) 2007 John Maddock
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

//
// This is a partial header, do not include on it's own!!!
//
// Contains asymptotic expansions for Bessel J(v,x) and Y(v,x)
// functions, as x -> INF.
//
#ifndef BOOST_MATH_SF_DETAIL_BESSEL_JY_ASYM_HPP
#define BOOST_MATH_SF_DETAIL_BESSEL_JY_ASYM_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/detail/bessel_phase.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail{

template <class T>
BOOST_MATH_GPU_ENABLED inline T asymptotic_bessel_amplitude(T v, T x)
{
   // Calculate the amplitude of J(v, x) and Y(v, x) for large
   // x: see A&S 9.2.28.
   BOOST_MATH_STD_USING
   T mu = 4 * v * v;
   T z = 1 / (2 * x);
   z *= z;

   T term = (mu - 1) * z / 2;
   T s = 1 + term;
   term *= 3 * (mu - 9) * z / 4;
   s += term;
   term *= 5 * (mu - 25) * z / 6;
   s += term;
   term *= 7 * (mu - 49) * z / 8;
   s += term;

   return sqrt(s * 2 / (constants::pi<T>() * x));
}

template <class T>
BOOST_MATH_GPU_ENABLED T asymptotic_bessel_phase_tail(T v, T x)
{
   //
   // Calculate the phase of J(v, x) and Y(v, x) for large x.
   // See A&S 9.2.29.
   // Note that the result returned is the phase less x - PI(v/2 + 1/4) + (4v^2 - 1)/(8x),
   // which we'll factor in later when we calculate the sines/cosines of the result:
   //
   T mu = 4 * v * v;
   T z = 1 / (4 * x);
   T factor = (mu - 1) * z;
   z *= z;
   T m = mu * z;  // m and z are small, where powers of mu could overflow

   T s = (m - 25 * z) / 6;
   s += (m * m - 114 * m * z + 1073 * z * z) / 5;
   s += (5 * m * m * m - 1535 * m * m * z + 54703 * m * z * z - 375733 * z * z * z) / 14;
   s += (m - 25 * z) * (7 * m * m * m - 4333 * m * m * z + 284357 * m * z * z - 2215391 * z * z * z) / 9;
   return factor * s;
}

//
// Sine and cosine of x - PI(v/2 + 1/4), using the addition rules.  One of them cancels near a zero
// of J or Y; for integer v get that one from sin(chi) * cos(chi) = -cos(2x - PI v) / 2.
//
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline void asymptotic_bessel_sin_cos(T v, T x, T* s, T* c, const Policy& pol)
{
   BOOST_MATH_STD_USING
   T cx = cos(x);
   T sx = sin(x);
   T ci = BOOST_MATH_NAMESPACE::cos_pi(v / 2 + 0.25f, pol);
   T si = BOOST_MATH_NAMESPACE::sin_pi(v / 2 + 0.25f, pol);
   *s = sx * ci - cx * si;
   *c = cx * ci + sx * si;
   if((floor(v) == v) && (x < tools::max_value<T>() / 2))
   {
      T product = cos(2 * x) / (fmod(v, T(2)) == 0 ? -2 : 2);
      if(fabs(*s) < fabs(*c))
         *s = product / *c;
      else
         *c = product / *s;
   }
}

// The cosine (for J) or sine (for Y) of the phase:
template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T asymptotic_bessel_phase_sine(T v, T x, bool neumann, const Policy& pol)
{
   BOOST_MATH_STD_USING
   T phase = asymptotic_bessel_phase_tail(v, x);
   if(x < 1 / tools::root_epsilon<T>())
      return bessel_phase_sine(v, x, phase, neumann);
   // The library's sine and cosine reduce larger x better than we can:
   phase += (4 * v * v - 1) / (8 * x);
   T s, c; // LCOV_EXCL_LINE
   asymptotic_bessel_sin_cos(v, x, &s, &c, pol);
   return neumann ? T(sin(phase) * c + cos(phase) * s) : T(cos(phase) * c - sin(phase) * s);
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T asymptotic_bessel_y_large_x_2(T v, T x, const Policy& pol)
{
   // See A&S 9.2.19.
   T ampl = asymptotic_bessel_amplitude(v, x);
   return ampl == 0 ? ampl : T(ampl * asymptotic_bessel_phase_sine(v, x, true, pol));
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline T asymptotic_bessel_j_large_x_2(T v, T x, const Policy& pol)
{
   // See A&S 9.2.19.
   T ampl = asymptotic_bessel_amplitude(v, x);
   return ampl == 0 ? ampl : T(ampl * asymptotic_bessel_phase_sine(v, x, false, pol));
}

template <class T>
BOOST_MATH_GPU_ENABLED inline bool asymptotic_bessel_large_x_limit(int v, const T& x)
{
   BOOST_MATH_STD_USING
      //
      // Determines if x is large enough compared to v to take the asymptotic
      // forms above.  From A&S 9.2.28 we require:
      //    v < x * eps^1/8
      // and from A&S 9.2.29 we require:
      //    v^12/10 < 1.5 * x * eps^1/10
      // using the former seems to work OK in practice with broadly similar
      // error rates either side of the divide for v < 10000.
      // At double precision eps^1/8 ~= 0.01.
      //
      BOOST_MATH_ASSERT(v >= 0);
      return (v ? v : 1) < x * 0.004f;
}

template <class T>
BOOST_MATH_GPU_ENABLED inline bool asymptotic_bessel_large_x_limit(const T& v, const T& x)
{
   BOOST_MATH_STD_USING
   //
   // Determines if x is large enough compared to v to take the asymptotic
   // forms above.  From A&S 9.2.28 we require:
   //    v < x * eps^1/8
   // and from A&S 9.2.29 we require:
   //    v^12/10 < 1.5 * x * eps^1/10
   // using the former seems to work OK in practice with broadly similar
   // error rates either side of the divide for v < 10000.
   // At double precision eps^1/8 ~= 0.01.
   //
   return BOOST_MATH_GPU_SAFE_MAX(T(fabs(v)), T(1)) < x * sqrt(tools::forth_root_epsilon<T>());
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED void temme_asymptotic_y_small_x(T v, T x, T* Y, T* Y1, const Policy& pol)
{
   T c = 1;
   T p = (v / BOOST_MATH_NAMESPACE::sin_pi(v, pol)) * pow(x / 2, -v) / BOOST_MATH_NAMESPACE::tgamma(1 - v, pol);
   T q = (v / BOOST_MATH_NAMESPACE::sin_pi(v, pol)) * pow(x / 2, v) / BOOST_MATH_NAMESPACE::tgamma(1 + v, pol);
   T f = (p - q) / v;
   T g_prefix = BOOST_MATH_NAMESPACE::sin_pi(v / 2, pol);
   g_prefix *= g_prefix * 2 / v;
   T g = f + g_prefix * q;
   T h = p;
   T c_mult = -x * x / 4;

   T y(c * g), y1(c * h);

   for(int k = 1; k < policies::get_max_series_iterations<Policy>(); ++k)
   {
      f = (k * f + p + q) / (k*k - v*v);
      p /= k - v;
      q /= k + v;
      c *= c_mult / k;
      T c1 = pow(-x * x / 4, T(k)) / factorial<T>(k, pol);
      g = f + g_prefix * q;
      h = -k * g + p;
      y += c * g;
      y1 += c * h;
      if(c * g / tools::epsilon<T>() < y)
         break;
   }

   *Y = -y;
   *Y1 = (-2 / x) * y1;
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED T asymptotic_bessel_i_large_x(T v, T x, const Policy& pol)
{
   BOOST_MATH_STD_USING  // ADL of std names
   T s = 1;
   T mu = 4 * v * v;
   T ex = 8 * x;
   T num = mu - 1;
   T denom = ex;

   s -= num / denom;

   num *= mu - 9;
   denom *= ex * 2;
   s += num / denom;

   num *= mu - 25;
   denom *= ex * 3;
   s -= num / denom;

   // Try and avoid overflow to the last minute:
   T e = exp(x/2);

   s = e * (e * s / sqrt(2 * x * constants::pi<T>()));

   return (BOOST_MATH_NAMESPACE::isfinite)(s) ?
      s : policies::raise_overflow_error<T>("boost::math::asymptotic_bessel_i_large_x<%1%>(%1%,%1%)", nullptr, pol);
}

} BOOST_MATH_NAMESPACE_END

#endif

