//  Copyright Nick Thompson, 2026
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
//  See: https://github.com/boostorg/math/issues/1741
//
//  hypergeometric_1F1 recursed until the stack overflowed for a negative integer b
//  so large that float_next(b) is an integer too, and lost all accuracy for many smaller ones.

#include <boost/math/differentiation/autodiff.hpp>
#include <boost/math/special_functions/hypergeometric_1F1.hpp>
#include <cmath>
#include <cstddef>
#include <limits>

#include "math_unit_test.hpp"

// The result is close to (1 - z / b)^-a, so its condition number in z and b together is about 2 |a z / (b - z)|:
// a relative change of epsilon in z or b moves it by that many ulps.
void check(double expected, double a, double b, double z)
{
    const auto ulps = static_cast<std::size_t>(2 + 2 * std::fabs(a * z / (b - z)));
    CHECK_ULP_CLOSE(expected, boost::math::hypergeometric_1F1(a, b, z), ulps);
}

// w = 1F1(a, b, z) satisfies z w'' + (b - z) w' - a w = 0, with the derivatives taken through the implementation:
void check_differential_equation(double a, double b, double z)
{
    const auto w = boost::math::hypergeometric_1F1(a, b, boost::math::differentiation::make_fvar<double, 2>(z));
    const double t1 = z * w.derivative(2), t2 = (b - z) * w.derivative(1), t3 = -a * w.derivative(0);
    CHECK_LE(std::fabs(t1 + t2 + t3), 100 * std::numeric_limits<double>::epsilon() * (std::fabs(t1) + std::fabs(t2) + std::fabs(t3)));
}

int main()
{
    using boost::math::hypergeometric_1F1;

    // References are the terminating series, summed with mpmath at up to 9000 digits.
    check(0.005153775207320121104654277, -50.0, -1e16, -1e15);
    check(1125899906842655.032616182, -50.0, -1e17, -3e17);
    check(1.000000000199800000019933, -1000.0, -1e16, -2e16);
    check(1.000000000001611900000001e-200, -200.0, -1e18, -9e17);
    check(1.000000122255129380624025e-150, -50.0, -1e16, -9.99e15);
    check(-1.001176659384098036761276e-245, -49.0, -1e16, -1.00001e16);
    // At z = b the leading term vanishes, and the condition number is far larger still:
    CHECK_ULP_CLOSE(9.450000000000200025e-78, hypergeometric_1F1(-10.0, -1e16, -1e16), 100);
    CHECK_EQUAL(0.0, hypergeometric_1F1(-50.0, -1e16, -1e16));   // 5.8e-369

    // Smaller b, from the recurrence on a in 300 digits.  The tolerances are the condition numbers in z and b:
    CHECK_ULP_CLOSE(9074.917680372184573385409, hypergeometric_1F1(-60.0, -61.0, -30.0), 355);
    CHECK_ULP_CLOSE(4.539992976248485153559152e-05, hypergeometric_1F1(-100.0, -100.0, -10.0), 20);
    CHECK_ULP_CLOSE(3.781763442224232916862932e-14, hypergeometric_1F1(-30.0, -100.0, -82.0), 119);
    CHECK_ULP_CLOSE(7.21068873478854536939611e-257, hypergeometric_1F1(-3000.0, -8193.0, -9640.0), 11700);
    CHECK_ULP_CLOSE(0.003618976587865779294228746, hypergeometric_1F1(-10000.0, -1e6, -562.0), 11);
    CHECK_ULP_CLOSE(52965666817.57579369809721, hypergeometric_1F1(-1000.0, -1e6, 25000.0), 49);
    CHECK_ULP_CLOSE(54.16425936043260045112947, hypergeometric_1F1(-1000.0, -1e19, 4e16), 8);

    // Outside the range of double, by each method:
    using boost::math::log_hypergeometric_1F1;
    CHECK_ULP_CLOSE(-847.88855498282163838, log_hypergeometric_1F1(-50.0, -1e16, -1e16), 4);
    CHECK_ULP_CLOSE(6522.1153846036347705, log_hypergeometric_1F1(-1000.0, -2000.0, 1e6), 4);
    CHECK_ULP_CLOSE(-5086.3267336572708184, log_hypergeometric_1F1(-10000.0, -1e6, -4e5), 4);
    CHECK_ULP_CLOSE(2587.6446640919782003, log_hypergeometric_1F1(-3000.0, -8193.0, -20482.5), 4);
    CHECK_ULP_CLOSE(-9500.746650496324499681, log_hypergeometric_1F1(-20000.0, -1e5, -4e4), 4);
    // The series stops long before -a terms:
    CHECK_ULP_CLOSE(22026.465794806716517, hypergeometric_1F1(-2e6, -2e6, 10.0), 4);

    // The expansion in 1 / b:
    check_differential_equation(-80.0, -1e8, -4.5e7);
    check_differential_equation(-1000.0, -1e16, 3e15);
    check_differential_equation(-50.0, -1e16, -2.5e16);
    // The series, z > 0:
    check_differential_equation(-1000.0, -1e6, 25000.0);
    check_differential_equation(-30.0, -100.0, 40.0);
    check_differential_equation(-200.0, -300.0, 7.0);
    // The recurrence on M_n / (1 - z / b)^n - 1:
    check_differential_equation(-10000.0, -1e6, -562.0);
    check_differential_equation(-1000.0, -1e6, -3e5);
    check_differential_equation(-40.0, -1000.0, -300.0);
    // The recurrence on M_n:
    check_differential_equation(-1000.0, -1e6, -1.9e6);
    check_differential_equation(-50.0, -1000.0, -900.0);
    check_differential_equation(-3000.0, -8193.0, -9640.0);
    check_differential_equation(-30.0, -100.0, -82.0);
    check_differential_equation(-60.0, -61.0, -30.0);

    return boost::math::test::report_errors();
}
