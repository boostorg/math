// Copyright Nick Thompson, 2017
// Use, modification and distribution are subject to the
// Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt
// or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <boost/config.hpp>
#include "math_unit_test.hpp"

#if __has_include(<stdfloat>)
# include <stdfloat>
#endif

#if !defined(BOOST_NO_CXX11_DECLTYPE) && !defined(BOOST_NO_CXX11_TRAILING_RESULT_TYPES) && !defined(BOOST_NO_SFINAE_EXPR)

#include <boost/math/concepts/real_concept.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/special_functions/sinc.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

#if !defined(TEST1) && !defined(TEST1A) && !defined(TEST2) && !defined(TEST3)
#  define TEST1
#  define TEST1A
#  define TEST2
#  define TEST3
#endif

#ifdef _MSC_VER
#pragma warning(disable:4127)  // Conditional expression is constant
#endif

using std::expm1;
using std::atan;
using std::tan;
using std::log;
using std::log1p;
using std::asinh;
using std::atanh;
using std::sqrt;
using std::isnormal;
using std::abs;
using std::sinh;
using std::tanh;
using std::cosh;
using std::pow;
using std::exp;
using std::sin;
using std::cos;
using std::string;
using boost::math::quadrature::gauss_kronrod;
using boost::math::constants::pi;
using boost::math::constants::half_pi;
using boost::math::constants::two_div_pi;
using boost::math::constants::two_pi;
using boost::math::constants::half;
using boost::math::constants::third;
using boost::math::constants::half;
using boost::math::constants::third;
using boost::math::constants::catalan;
using boost::math::constants::ln_two;
using boost::math::constants::root_two;
using boost::math::constants::root_two_pi;
using boost::math::constants::root_pi;
using boost::multiprecision::cpp_bin_float_quad;

template <class Real>
Real get_termination_condition()
{
   return boost::math::tools::epsilon<Real>() * 1000;
}


template<class Real, unsigned Points>
void test_linear()
{
    std::cout << "Testing linear functions are integrated properly by gauss_kronrod on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real error;
    auto f = [](const Real& x)
    {
       return 5*x + 7;
    };
    Real L1;
    Real Q = gauss_kronrod<Real, Points>::integrate(f, (Real) 0, (Real) 1, 15, get_termination_condition<Real>(), &error, &L1);
    CHECK_ULP_CLOSE(Real(9.5), Q, 8);
    CHECK_ULP_CLOSE(Real(9.5), L1, 8);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());
    CHECK_GE(abs(error), abs(Q - Real(9.5)));
}

template<class Real, unsigned Points>
void test_quadratic()
{
    std::cout << "Testing quadratic functions are integrated properly by gauss-kronrod on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real error;

    auto f = [](const Real& x) { return 5*x*x + 7*x + 12; };
    Real L1;
    Real Q = gauss_kronrod<Real, Points>::integrate(f, 0, 1, 15, get_termination_condition<Real>(), &error, &L1);
    CHECK_ULP_CLOSE((Real) 17 + half<Real>()*third<Real>(), Q, 8);
    CHECK_ULP_CLOSE((Real) 17 + half<Real>()*third<Real>(), L1, 8);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());
    CHECK_GE(abs(error), abs(Q - ((Real)17 + half<Real>()*third<Real>())));
}

// Examples taken from
//http://crd-legacy.lbl.gov/~dhbailey/dhbpapers/quadrature.pdf
template<class Real, unsigned Points>
void test_ca()
{
    std::cout << "Testing integration of C(a) on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real L1;
    Real error;

    auto f1 = [](const Real& x) { return atan(x)/(x*(x*x + 1)) ; };
    Real Q = gauss_kronrod<Real, Points>::integrate(f1, 0, 1, 15, get_termination_condition<Real>(), &error, &L1);
    Real Q_expected = pi<Real>()*ln_two<Real>()/8 + catalan<Real>()*half<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 8);
    CHECK_ULP_CLOSE(Q_expected, L1, 8);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());
    CHECK_GE(abs(error), abs(Q - Q_expected));

    auto f2 = [](Real x)->Real { Real t0 = x*x + 1; Real t1 = sqrt(t0); return atan(t1)/(t0*t1); };
    Q = gauss_kronrod<Real, Points>::integrate(f2, 0 , 1, 15, get_termination_condition<Real>(), &error, &L1);
    Q_expected = pi<Real>()/4 - pi<Real>()/root_two<Real>() + 3*atan(root_two<Real>())/root_two<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 8);
    CHECK_ULP_CLOSE(Q_expected, L1, 8);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());
    CHECK_GE(abs(error), abs(Q - Q_expected));

    auto f5 = [](Real t)->Real { return t*t*log(t)/((t*t - 1)*(t*t*t*t + 1)); };
    Q = gauss_kronrod<Real, Points>::integrate(f5, 0, 1, 25, get_termination_condition<Real>());
    Q_expected = pi<Real>()*pi<Real>()*(2 - root_two<Real>())/32;
    CHECK_ULP_CLOSE(Q_expected, Q, 1192);
}

// The local error estimate must be in the integration variable: the estimate, its error and the
// subdivision are invariant under a linear change of variable, and the scalar path agrees with the
// explicit zero/norm path.
template<class Real, unsigned Points>
void test_error_scaling()
{
    std::cout << "Testing error estimate scaling with interval width on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    using std::ldexp;
    // A loose tolerance keeps the error estimates well above rounding, so they can be compared to 25%:
    // enough to catch a missing factor of two or of the interval width.
    Real tol = boost::math::tools::root_epsilon<Real>();
    Real eps = boost::math::tools::epsilon<Real>();
    // int_0^1 f(x) dx == int_0^L f(u/L)/L du; L is a power of two so that the mapped abscissas are exact.
    auto f = [](const Real& x)->Real { return exp(x) * cos(7 * x); };
    std::size_t calls = 0;
    Real error1;
    Real Q1 = gauss_kronrod<Real, Points>::integrate([&](const Real& x)->Real { ++calls; return f(x); }, Real(0), Real(1), 15, tol, &error1);
    std::size_t calls1 = calls;
    for (int k : {-20, -6, 4, 10})
    {
        Real L = ldexp(Real(1), k);
        Real errorL;
        calls = 0;
        Real QL = gauss_kronrod<Real, Points>::integrate([&](const Real& u)->Real { ++calls; return f(u / L) / L; }, Real(0), L, 15, tol, &errorL);
        CHECK_RELATIVE_ERROR(Q1, QL, 64 * eps);
        CHECK_ABSOLUTE_ERROR(error1, errorL, error1 / 4);
        CHECK_EQUAL(calls, calls1);
    }
    // Finite, half-infinite and infinite ranges: the scalar path and the zero/norm path give the same result and error.
    auto g = [](const Real& x)->Real { return exp(-x * x / 50) * cos(x); };
    auto norm = [](const Real& v)->Real { using std::abs; return abs(v); };
    Real inf = std::numeric_limits<Real>::infinity();
    Real limits[][2] = { {Real(0), Real(20)}, {Real(0), Real(1) / 1048576}, {Real(1), inf}, {-inf, Real(1)}, {-inf, inf} };
    for (auto& ab : limits)
    {
        Real error_s, error_n;
        Real Qs = gauss_kronrod<Real, Points>::integrate(g, ab[0], ab[1], 15, tol, &error_s);
        Real Qn = gauss_kronrod<Real, Points>::integrate(g, ab[0], ab[1], Real(0), norm, 15, tol, &error_n);
        CHECK_ABSOLUTE_ERROR(Qn, Qs, 64 * eps);
        CHECK_ABSOLUTE_ERROR(error_n, error_s, error_n / 4);
    }
}

template<class Real, unsigned Points>
void test_three_quadrature_schemes_examples()
{
    std::cout << "Testing integral in 'A Comparison of Three High Precision Quadrature Schemes' on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real Q;
    Real Q_expected;

    // Example 1:
    auto f1 = [](const Real& t) { return t*boost::math::log1p(t); };
    Q = gauss_kronrod<Real, Points>::integrate(f1, 0 , 1);
    Q_expected = half<Real>()*half<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 4);


    // Example 2:
    auto f2 = [](const Real& t) { return t*t*atan(t); };
    Q = gauss_kronrod<Real, Points>::integrate(f2, 0, 1);
    Q_expected = (pi<Real>() -2 + 2*ln_two<Real>())/12;
    CHECK_ULP_CLOSE(Q_expected, Q, 40);

    // Example 3:
    auto f3 = [](const Real& t) { return exp(t)*cos(t); };
    Q = gauss_kronrod<Real, Points>::integrate(f3, 0, half_pi<Real>());
    Q_expected = boost::math::expm1(half_pi<Real>())*half<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 12);

    // Example 4:
    auto f4 = [](Real x)->Real { Real t0 = sqrt(x*x + 2); return atan(t0)/(t0*(x*x+1)); };
    Q = gauss_kronrod<Real, Points>::integrate(f4, 0, 1);
    Q_expected = 5*pi<Real>()*pi<Real>()/96;
    CHECK_ULP_CLOSE(Q_expected, Q, 8);
}


template<class Real, unsigned Points>
void test_integration_over_real_line()
{
    std::cout << "Testing integrals over entire real line in 'A Comparison of Three High Precision Quadrature Schemes' on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real Q;
    Real Q_expected;
    Real L1;
    Real error;

    auto f1 = [](const Real& t) { return 1/(1+t*t);};
    Q = gauss_kronrod<Real, Points>::integrate(f1, -boost::math::tools::max_value<Real>(), boost::math::tools::max_value<Real>(), 15, get_termination_condition<Real>(), &error, &L1);
    Q_expected = pi<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 8);
    CHECK_ULP_CLOSE(Q_expected, L1, 8);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());

    auto f4 = [](const Real& t) { return 1/cosh(t);};
    Q = gauss_kronrod<Real, Points>::integrate(f4, -boost::math::tools::max_value<Real>(), boost::math::tools::max_value<Real>(), 15, get_termination_condition<Real>(), &error, &L1);
    Q_expected = pi<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 4);
    CHECK_ULP_CLOSE(Q_expected, L1, 4);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());

}

template<class Real, unsigned Points>
void test_right_limit_infinite()
{
    std::cout << "Testing right limit infinite for Gauss-Kronrod in 'A Comparison of Three High Precision Quadrature Schemes' on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real Q;
    Real Q_expected;
    Real L1;
    Real error;

    // Example 11:
    auto f1 = [](const Real& t) { return 1/(1+t*t);};
    Q = gauss_kronrod<Real, Points>::integrate(f1, 0, boost::math::tools::max_value<Real>(), 15, get_termination_condition<Real>(), &error, &L1);
    Q_expected = half_pi<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 8);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());

    auto f4 = [](const Real& t) { return 1/(1+t*t); };
    Q = gauss_kronrod<Real, Points>::integrate(f4, 1, boost::math::tools::max_value<Real>(), 15, get_termination_condition<Real>(), &error, &L1);
    Q_expected = pi<Real>()/4;
    CHECK_ULP_CLOSE(Q_expected, Q, 4);
    CHECK_LE(abs(error / Q), get_termination_condition<Real>());
}

template<class Real, unsigned Points>
void test_left_limit_infinite()
{
    std::cout << "Testing left limit infinite for Gauss-Kronrod in 'A Comparison of Three High Precision Quadrature Schemes' on type " << boost::math::test::detail::demangle(typeid(Real).name()) << "\n";
    Real Q;
    Real Q_expected;

    // Example 11:
    auto f1 = [](const Real& t) { return 1/(1+t*t);};
    Q = gauss_kronrod<Real, Points>::integrate(f1, -boost::math::tools::max_value<Real>(), 0);
    Q_expected = half_pi<Real>();
    CHECK_ULP_CLOSE(Q_expected, Q, 60);
}

void gauss_quadrature_test()
{
#ifdef TEST1
    std::cout << "Testing with 15 point Gauss-Kronrod rule:\n";
    test_linear<double, 15>();
    test_quadratic<double, 15>();
    test_ca<double, 15>();
    test_error_scaling<double, 15>();
    test_three_quadrature_schemes_examples<double, 15>();
    test_integration_over_real_line<double, 15>();
    test_right_limit_infinite<double, 15>();
    test_left_limit_infinite<double, 15>();

    //  test one case where we do not have pre-computed constants:
    std::cout << "Testing with 17 point Gauss-Kronrod rule:\n";
    test_linear<double, 17>();
    test_quadratic<double, 17>();
    test_ca<double, 17>();
    test_error_scaling<double, 17>();
    test_three_quadrature_schemes_examples<double, 17>();
    test_integration_over_real_line<double, 17>();
    test_right_limit_infinite<double, 17>();
    test_left_limit_infinite<double, 17>();

    #ifdef __STDCPP_FLOAT64_T__
    test_linear<std::float64_t, 15>();
    test_quadratic<std::float64_t, 15>();
    test_ca<std::float64_t, 15>();
    test_error_scaling<std::float64_t, 15>();
    test_three_quadrature_schemes_examples<std::float64_t, 15>();
    test_integration_over_real_line<std::float64_t, 15>();
    test_right_limit_infinite<std::float64_t, 15>();
    test_left_limit_infinite<std::float64_t, 15>();
    #endif

#endif
#ifdef TEST1A
#if LDBL_MANT_DIG < 100 // If we have too many digits in a long double, we get build errors due to a constexpr issue.
    std::cout << "Testing with 21 point Gauss-Kronrod rule:\n";
    test_linear<cpp_bin_float_quad, 21>();
    test_quadratic<cpp_bin_float_quad, 21>();
    test_ca<cpp_bin_float_quad, 21>();
    test_error_scaling<cpp_bin_float_quad, 21>();
    test_three_quadrature_schemes_examples<cpp_bin_float_quad, 21>();
    test_integration_over_real_line<cpp_bin_float_quad, 21>();
    test_right_limit_infinite<cpp_bin_float_quad, 21>();
    test_left_limit_infinite<cpp_bin_float_quad, 21>();

    std::cout << "Testing with 31 point Gauss-Kronrod rule:\n";
    test_linear<cpp_bin_float_quad, 31>();
    test_quadratic<cpp_bin_float_quad, 31>();
    test_ca<cpp_bin_float_quad, 31>();
    test_error_scaling<cpp_bin_float_quad, 31>();
    test_three_quadrature_schemes_examples<cpp_bin_float_quad, 31>();
    test_integration_over_real_line<cpp_bin_float_quad, 31>();
    test_right_limit_infinite<cpp_bin_float_quad, 31>();
    test_left_limit_infinite<cpp_bin_float_quad, 31>();
#endif
#endif
#ifdef TEST2
#if LDBL_MANT_DIG < 100 // If we have too many digits in a long double, we get build errors due to a constexpr issue.
    std::cout << "Testing with 41 point Gauss-Kronrod rule:\n";
    test_linear<cpp_bin_float_quad, 41>();
    test_quadratic<cpp_bin_float_quad, 41>();
    test_ca<cpp_bin_float_quad, 41>();
    test_error_scaling<cpp_bin_float_quad, 41>();
    test_three_quadrature_schemes_examples<cpp_bin_float_quad, 41>();
    test_integration_over_real_line<cpp_bin_float_quad, 41>();
    test_right_limit_infinite<cpp_bin_float_quad, 41>();
    test_left_limit_infinite<cpp_bin_float_quad, 41>();

    std::cout << "Testing with 51 point Gauss-Kronrod rule:\n";
    test_linear<cpp_bin_float_quad, 51>();
    test_quadratic<cpp_bin_float_quad, 51>();
    test_ca<cpp_bin_float_quad, 51>();
    test_error_scaling<cpp_bin_float_quad, 51>();
    test_three_quadrature_schemes_examples<cpp_bin_float_quad, 51>();
    test_integration_over_real_line<cpp_bin_float_quad, 51>();
    test_right_limit_infinite<cpp_bin_float_quad, 51>();
    test_left_limit_infinite<cpp_bin_float_quad, 51>();
#endif
#endif
#ifdef TEST3
#if LDBL_MANT_DIG < 100 // If we have too many digits in a long double, we get build errors due to a constexpr issue.
    std::cout << "Testing with 61 point Gauss-Kronrod rule:\n";
    test_linear<cpp_bin_float_quad, 61>();
    test_quadratic<cpp_bin_float_quad, 61>();
    test_ca<cpp_bin_float_quad, 61>();
    test_error_scaling<cpp_bin_float_quad, 61>();
    test_three_quadrature_schemes_examples<cpp_bin_float_quad, 61>();
    test_integration_over_real_line<cpp_bin_float_quad, 61>();
    test_right_limit_infinite<cpp_bin_float_quad, 61>();
    test_left_limit_infinite<cpp_bin_float_quad, 61>();
#endif
#endif
}

int main()
{
    gauss_quadrature_test();
    return boost::math::test::report_errors();
}

#else

int main() { return 0; }

#endif
