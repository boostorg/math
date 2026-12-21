//  Copyright John Maddock, 2026
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
//  See: https://github.com/boostorg/math/issues/1741
//
//  With a negative integer b and a negative integer a <= -50, the Kummer-reflection
//  branch moves b off the integer with float_next(b) before recursing.  Once |b| >= 2^52
//  every representable value is an integer, so float_next(b) stays integral and the
//  recursion never terminated: the stack overflowed.  The function is a polynomial of
//  degree -a in z in this case, so the fallback uses the backward recurrence on a.

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/special_functions/hypergeometric_1F1.hpp>
#else
import boost.math;
#endif

#include "math_unit_test.hpp"

template <class Real>
void test()
{
    // Exact case from the issue: 1F1(-50, -1e16, -1e16) is ~ -2e-86, i.e. zero at
    // double/float precision.  On the unpatched code this call overflowed the stack.
    CHECK_ABSOLUTE_ERROR(0.0L, boost::math::hypergeometric_1F1(Real(-50), Real(-1e16), Real(-1e16)),
                         static_cast<Real>(1e-4L));

    // Reference values computed from the degree-50 terminating polynomial
    //   1F1(-50, b, z) = sum_{n=0}^{50} (-50)_n z^n / ((b)_n n!)
    // at 80 digits.  Both lie in the crashing region (|b| >= 2^52, |z| >= ~1e14).
    const Real tol = static_cast<Real>(1e-4L);
    CHECK_RELATIVE_ERROR(static_cast<Real>(0.364169680087117083797459700183646008L),
                         boost::math::hypergeometric_1F1(Real(-50), Real(-1e16), Real(-2e14)), tol);
    CHECK_RELATIVE_ERROR(static_cast<Real>(0.00515377520732012110465427668918626582L),
                         boost::math::hypergeometric_1F1(Real(-50), Real(-1e16), Real(-1e15)), tol);
}

int main()
{
    test<float>();
    test<double>();

    return boost::math::test::report_errors();
}
