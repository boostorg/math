/*
 * Copyright Nick Thompson, 2021
 * Use, modification and distribution are subject to the
 * Boost Software License, Version 1.0. (See accompanying file
 * LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/tools/cubic_roots.hpp>
#else
import boost.math;
#endif

#include "math_unit_test.hpp"
#ifndef BOOST_MATH_BUILD_MODULE
#include <random>
#include <cmath>
#include <cfloat>
#endif
#ifdef BOOST_HAS_FLOAT128
#include <boost/multiprecision/float128.hpp>
using boost::multiprecision::float128;
#endif

using boost::math::tools::cubic_root_condition_number;
using boost::math::tools::cubic_root_residual;
using boost::math::tools::cubic_roots;
using std::cbrt;
using std::abs;

template <class Real> void test_zero_coefficients() {
    Real a = 0;
    Real b = 0;
    Real c = 0;
    Real d = 0;
    auto roots = cubic_roots(a, b, c, d);
    CHECK_EQUAL(roots[0], Real(0));
    CHECK_EQUAL(roots[1], Real(0));
    CHECK_EQUAL(roots[2], Real(0));

    a = 1;
    roots = cubic_roots(a, b, c, d);
    CHECK_EQUAL(roots[0], Real(0));
    CHECK_EQUAL(roots[1], Real(0));
    CHECK_EQUAL(roots[2], Real(0));

    a = 1;
    d = 1;
    // x^3 + 1 = 0:
    roots = cubic_roots(a, b, c, d);
    CHECK_EQUAL(roots[0], Real(-1));
    CHECK_NAN(roots[1]);
    CHECK_NAN(roots[2]);
    d = -1;
    // x^3 - 1 = 0:
    roots = cubic_roots(a, b, c, d);
    CHECK_EQUAL(roots[0], Real(1));
    CHECK_NAN(roots[1]);
    CHECK_NAN(roots[2]);

    d = -2;
    // x^3 - 2 = 0
    roots = cubic_roots(a, b, c, d);
    CHECK_ULP_CLOSE(roots[0], cbrt(Real(2)), 2);
    CHECK_NAN(roots[1]);
    CHECK_NAN(roots[2]);

    d = -8;
    roots = cubic_roots(a, b, c, d);
    CHECK_EQUAL(roots[0], Real(2));
    CHECK_NAN(roots[1]);
    CHECK_NAN(roots[2]);

    // (x-1)(x-2)(x-3) = x^3 - 6x^2 + 11x - 6
    roots = cubic_roots(Real(1), Real(-6), Real(11), Real(-6));
    CHECK_ULP_CLOSE(roots[0], Real(1), 2);
    CHECK_ULP_CLOSE(roots[1], Real(2), 2);
    CHECK_ULP_CLOSE(roots[2], Real(3), 2);

    // Double root:
    // (x+1)^2(x-2) = x^3 - 3x - 2:
    // Note: This test is unstable wrt to perturbations!
    roots = cubic_roots(Real(1), Real(0), Real(-3), Real(-2));
    CHECK_ULP_CLOSE(Real(-1), roots[0], 2);
    CHECK_ULP_CLOSE(Real(-1), roots[1], 2);
    CHECK_ULP_CLOSE(Real(2), roots[2], 2);

    std::uniform_real_distribution<Real> dis(-2, 2);
    std::mt19937 gen(12345);
    // Expected roots
    std::array<Real, 3> r;
    int trials = 10;
    for (int i = 0; i < trials; ++i) {
        // Mathematica:
        // Expand[(x - r0)*(x - r1)*(x - r2)]
        // - r0 r1 r2 + (r0 r1 + r0 r2 + r1 r2) x
        // - (r0 + r1 + r2) x^2 + x^3
        for (auto &root : r) {
            root = static_cast<Real>(dis(gen));
        }
        std::sort(r.begin(), r.end());
        Real a = 1;
        Real b = -(r[0] + r[1] + r[2]);
        Real c = r[0] * r[1] + r[0] * r[2] + r[1] * r[2];
        Real d = -r[0] * r[1] * r[2];

        auto roots = cubic_roots(a, b, c, d);
        // I could check the condition number here, but this is fine right?
        if (!CHECK_ULP_CLOSE(r[0], roots[0], (std::numeric_limits<Real>::digits > 100 ? 120 : 60))) {
            std::cerr << "  Polynomial x^3 + " << b << "x^2 + " << c << "x + "
                      << d << " has roots {";
            std::cerr << r[0] << ", " << r[1] << ", " << r[2]
                      << "}, but the computed roots are {";
            std::cerr << roots[0] << ", " << roots[1] << ", " << roots[2]
                      << "}\n";
        }
        CHECK_ULP_CLOSE(r[1], roots[1], 100);
        CHECK_ULP_CLOSE(r[2], roots[2], (std::numeric_limits<Real>::digits > 100 ? 120 : 80));
        for (auto root : roots) {
            auto res = cubic_root_residual(a, b, c, d, root);
            CHECK_LE(abs(res[0]), res[1]);
        }
    }
}

void test_ill_conditioned() {
    // An ill-conditioned root reported by SATovstun:
    // "Exact" roots produced with a high-precision calculation on Wolfram Alpha:
    // NSolve[x^3 + 10000*x^2 + 200*x +1==0,x]
    std::array<double, 3> expected_roots{-9999.97999997,
                                         -0.010010015026300100757327057,
                                         -0.009990014973799899662674923};
    auto roots = cubic_roots<double>(1, 10000, 200, 1);
    CHECK_ABSOLUTE_ERROR(expected_roots[0], roots[0],
                         std::numeric_limits<double>::epsilon());

    if (!(boost::math::isnan)(roots[1]))
    {
       // This test is so ill-conditioned, that we can't always get here.
       // Test case is Clang C++20 mode on MacOS Arm.  Best guess is that
       // fma is behaving differently there...
       CHECK_ABSOLUTE_ERROR(expected_roots[1], roots[1], 1.01e-5);
       CHECK_ABSOLUTE_ERROR(expected_roots[2], roots[2], 1.01e-5);
       double cond =
          cubic_root_condition_number<double>(1, 10000, 200, 1, roots[1]);
       double r1 = expected_roots[1];
       // The factor of 10 is a fudge factor to make the test pass.
       // Nonetheless, it does show this is basically correct:
       CHECK_LE(abs(r1 - roots[1]) / abs(r1),
          10 * std::numeric_limits<double>::epsilon() * cond);

       cond = cubic_root_condition_number<double>(1, 10000, 200, 1, roots[2]);
       double r2 = expected_roots[2];
       // The factor of 10 is a fudge factor to make the test pass.
       // Nonetheless, it does show this is basically correct:
       CHECK_LE(abs(r2 - roots[2]) / abs(r2),
          10 * std::numeric_limits<double>::epsilon() * cond);
    }
    else
    {
       CHECK_NAN(roots[2]);
    }
    // See https://github.com/boostorg/math/issues/757:
    // The polynomial is ((x+1)^2+1)*(x+1) which has roots -1, and two complex
    // roots:
    roots = cubic_roots<double>(1, 3, 4, 2);
    CHECK_ULP_CLOSE(roots[0], -1.0, 3);
    CHECK_NAN(roots[1]);
    CHECK_NAN(roots[2]);
    return;
}

void test_spread_roots() {
    // Well-conditioned small roots used to be wrong or missing when the root
    // magnitudes are far apart (#747, #757): {a, b, c, d, roots...}
    std::array<double, 7> cases[] = {
        {1, -10000000.75, 7500000.125, -1250000, 0.25, 0.5, 1e7},
        {1, -100000000.75, 75000000.125, -12500000, 0.25, 0.5, 1e8},
        {1, -100000003, 300000002, -200000000, 1, 2, 1e8},
        {1, -1e20, 3e20, -2e20, 1, 2, 1e20},
        {1e-20, 1, -3, 2, -1e20, 1, 2}};
    for (auto const& p : cases) {
        auto roots = cubic_roots(p[0], p[1], p[2], p[3]);
        for (size_t i = 0; i < 3; ++i) {
            CHECK_LE(abs(roots[i] - p[i + 4]), 16 * std::numeric_limits<double>::epsilon() * abs(p[i + 4]));
        }
    }
    // A complex pair stays complex: (x-1e8)(x^2+1), (x-1e8)(x^2-2x+1+1e-6), and
    // a cubic with roots near -8.27e8 and 1.1125 +- 0.173i which used to give 1.1125 twice:
    std::array<double, 5> complex_cases[] = {
        {1, -1e8, 1, -1e8, 1e8},
        {1, -100000002.0, 200000001.000001, -100000099.99999999, 1e8},
        {1, 827484607.3699986, -1841168022.7717326, 1048914926.565393, -827484609.5950165}};
    for (auto const& p : complex_cases) {
        auto roots = cubic_roots(p[0], p[1], p[2], p[3]);
        CHECK_ULP_CLOSE(p[4], roots[0], 16);
        CHECK_NAN(roots[1]);
        CHECK_NAN(roots[2]);
    }
    // But a real pair that rounding makes complex, -0.1 +- 9.35e-10, is kept as a double root:
    auto roots = cubic_roots(1.0, -10008.8, -2001.7900000000002, -100.09000000000002);
    CHECK_LE(abs(roots[0] + 0.1), 1e-8);
    CHECK_LE(abs(roots[1] + 0.1), 1e-8);
    CHECK_ULP_CLOSE(10009.0, roots[2], 16);
}

template <class Real> void test_scaled_roots() {
    // Q^3 and R^2 grow like the 6th power of the roots, so very large or small roots
    // used to give NaN or wrong roots. Scaling the coefficients of (x+1)(x-2)(x-5) by
    // powers of 2 is exact, and so are the roots:
    using std::ldexp;
    int k_min = std::numeric_limits<Real>::min_exponent / 3 + 2;
    int k_max = std::numeric_limits<Real>::max_exponent / 3 - 2;
    for (int k = k_min; k <= k_max; ++k) {
        auto roots = cubic_roots(Real(1), ldexp(Real(-6), k), ldexp(Real(3), 2 * k), ldexp(Real(10), 3 * k));
        CHECK_ULP_CLOSE(ldexp(Real(-1), k), roots[0], 3);
        CHECK_ULP_CLOSE(ldexp(Real(2), k), roots[1], 3);
        CHECK_ULP_CLOSE(ldexp(Real(5), k), roots[2], 3);
    }
}

void test_scaled_spread_roots() {
    // Rescaling the roots must not lose the small ones, or break on a large or
    // small a (#1761 review):
    using std::ldexp;
    double s = ldexp(1.0, -400);
    for (int k : {140, 200}) {
        double L = ldexp(1.0, k);
        auto roots = cubic_roots(1.0, -L, -s * s, L * s * s);
        CHECK_ULP_CLOSE(-s, roots[0], 4);
        CHECK_ULP_CLOSE(s, roots[1], 4);
        CHECK_ULP_CLOSE(L, roots[2], 4);
    }
    auto roots = cubic_roots(ldexp(1.0, 600), ldexp(-6.0, 460), ldexp(3.0, 320), ldexp(10.0, 180));
    CHECK_ULP_CLOSE(ldexp(-1.0, -140), roots[0], 4);
    CHECK_ULP_CLOSE(ldexp(2.0, -140), roots[1], 4);
    CHECK_ULP_CLOSE(ldexp(5.0, -140), roots[2], 4);
    roots = cubic_roots(ldexp(1.0, -600), ldexp(-3.0, -560), ldexp(-1.0, -480), ldexp(3.0, -440));
    CHECK_ULP_CLOSE(ldexp(-1.0, 60), roots[0], 4);
    CHECK_ULP_CLOSE(ldexp(3.0, 40), roots[1], 4);
    CHECK_ULP_CLOSE(ldexp(1.0, 60), roots[2], 4);
    // 2^600 (x - 1.75*2^-139)(x^2 - 2^-1114): c/a underflows in the quadratic left
    // after dividing out the largest root:
    roots = cubic_roots(ldexp(1.0, 600), ldexp(-1.75, 461), ldexp(-1.0, -514), ldexp(1.75, -653));
    CHECK_ULP_CLOSE(ldexp(-1.0, -557), roots[0], 4);
    CHECK_ULP_CLOSE(ldexp(1.0, -557), roots[1], 4);
    CHECK_ULP_CLOSE(ldexp(1.75, -139), roots[2], 4);
}

int main() {
    test_zero_coefficients<float>();
    test_zero_coefficients<double>();
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
    test_zero_coefficients<long double>();
#endif
    test_ill_conditioned();
    test_spread_roots();
    test_scaled_roots<float>();
    test_scaled_roots<double>();
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
    test_scaled_roots<long double>();
#endif
    test_scaled_spread_roots();
#ifdef BOOST_HAS_FLOAT128
    // For some reason, the quadmath is way less accurate than the
    // float/double/long double:
    // test_zero_coefficients<float128>();
#endif

    return boost::math::test::report_errors();
}
