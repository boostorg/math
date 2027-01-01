//  Copyright (c) 2006 Xiaogang Zhang
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_BESSEL_J1_HPP
#define BOOST_MATH_BESSEL_J1_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/detail/bessel_phase.hpp>
#include <boost/math/tools/rational.hpp>
#include <boost/math/tools/big_constant.hpp>
#include <boost/math/tools/assert.hpp>

#if defined(__GNUC__) && defined(BOOST_MATH_USE_FLOAT128)
//
// This is the only way we can avoid
// warning: non-standard suffix on floating constant [-Wpedantic]
// when building with -Wall -pedantic.  Neither __extension__
// nor #pragma diagnostic ignored work :(
//
#pragma GCC system_header
#endif

// Bessel function of the first kind of order one
// x <= 8, minimax rational approximations on root-bracketing intervals
// x > 8, modulus and phase, see bessel_phase.hpp

BOOST_MATH_NAMESPACE_BEGIN  namespace detail{

template <typename T>
BOOST_MATH_GPU_ENABLED T bessel_j1(T x)
{
    BOOST_MATH_STATIC const T P1[] = {
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.4258509801366645672e+11)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 6.6781041261492395835e+09)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.1548696764841276794e+08)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 9.8062904098958257677e+05)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -4.4615792982775076130e+03)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0650724020080236441e+01)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.0767857011487300348e-02))
    };
    BOOST_MATH_STATIC const T Q1[] = {
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.1868604460820175290e+12)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.2091902282580133541e+10)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.0228375140097033958e+08)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 5.9117614494174794095e+05)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0742272239517380498e+03)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 0.0))
    };
    BOOST_MATH_STATIC const T P2[] = {
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.3666474792490377976e-04)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.1739337553000980083e-04)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.6996819525924818439e-05)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -5.6906830700564396964e-06)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.6473431417837220087e-07)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -1.9632314095268544971e-08)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.4394092003853731357e-10)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 0.0))
    };
    BOOST_MATH_STATIC const T Q2[] = {
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.0)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.3784490049134217202e-01)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.8072414171777976006e-02)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 2.1546418184570793097e-03)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.1762044285624502458e-04)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 4.6351157514808773819e-06)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.2428400486870120558e-07)),
         static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.7875111602742036406e-09))
    };

    BOOST_MATH_STATIC const T x1  =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.8317059702075123156e+00));
    BOOST_MATH_STATIC const T x2  =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 7.0155866698156187535e+00));
    BOOST_MATH_STATIC const T x11 =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 9.810e+02));
    BOOST_MATH_STATIC const T x12 =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -3.2527979248768438556e-04));
    // x3 = sqrt of the zero of the original P2 near j(1,1)^2 (= j(1,1) to 19 digits), divided out of P2 below
    BOOST_MATH_STATIC const T x3  =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 3.8317059702075123161e+00));
    BOOST_MATH_STATIC const T x32 =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -3.2527979248768386597e-04));
    BOOST_MATH_STATIC const T x21 =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, 1.7960e+03));
    BOOST_MATH_STATIC const T x22 =  static_cast<T>(BOOST_MATH_BIG_CONSTANT(T, 64, -3.8330184381246462950e-05));

    T value, factor, r, w;

    BOOST_MATH_STD_USING
    using namespace BOOST_MATH_NAMESPACE::tools;
    using namespace BOOST_MATH_NAMESPACE::constants;

    w = abs(x);
    if (x == 0)
    {
        return static_cast<T>(0);
    }
    if (w <= 4)                       // w in (0, 4]
    {
        T y = x * x;
        BOOST_MATH_ASSERT(sizeof(P1) == sizeof(Q1));
        r = evaluate_rational(P1, Q1, y);
        factor = w * (w + x1) * ((w - x11/256) - x12);
        value = factor * r;
    }
    else if (w <= 8)                  // w in (4, 8]
    {
        // The original P2/Q2 in x^2, rewritten exactly (no refit) in t = (x^2 - 40) / 24 in [-1, 1] to avoid cancellation
        T t = (x * x - 40) / 24;
        BOOST_MATH_ASSERT(sizeof(P2) == sizeof(Q2));
        r = evaluate_rational(P2, Q2, t);
        factor = w * (w + x2) * ((w - x21/256) - x22) * (w + x3) * ((w - x11/256) - x32);
        value = factor * r;
    }
    else                                // w in (8, \infty)
    {
        value = bessel_1_large_x(w, false);
    }

    BOOST_MATH_ASSERT(x >= 0);  // Negative values handled by the caller.

    return value;
}

} BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_BESSEL_J1_HPP

