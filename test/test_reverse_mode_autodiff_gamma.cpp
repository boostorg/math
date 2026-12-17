// Copyright Akshay Kumar Sharma 2026
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#include <boost/math/differentiation/autodiff_reverse.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/expm1.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/log1p.hpp>
#include <boost/math/special_functions/powm1.hpp>
#include <boost/math/special_functions/sqrt1pm1.hpp>
#include <boost/math/special_functions/trigamma.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <cmath>
#include <initializer_list>
#include "math_unit_test.hpp"

using namespace boost::math::differentiation::reverse_mode;
using var = rvar<double, 1>;

template<class F>
double derivative(F f, double at)
{
    var x = at;
    var y = f(x);
    return grad(y, &x)[0];
}

// Derivatives in an argument whose integer values take a shortcut in the scalar algorithms.
void test_integer_arguments()
{
    using namespace boost::math;
    const auto q = [](const var& a) { return gamma_q(a, var(3.0)); };
    CHECK_ULP_CLOSE(0.096482941991346353, derivative(q, 1), 100);
    CHECK_ULP_CLOSE(0.19742541957920247, derivative(q, 2), 100);
    CHECK_ULP_CLOSE(0.22754855127826082, derivative(q, 2.5), 100);
    CHECK_ULP_CLOSE(0.13305676070192275, derivative(q, 5), 100);

    rvar<double, 2> a = 2.0;
    rvar<double, 2> q2 = gamma_q(a, rvar<double, 2>(3.0));
    CHECK_ULP_CLOSE(0.079308616296455419, hess(q2, &a)[0][0], 1000);

    rvar<double, 2> s = 0.0;
    rvar<double, 2> z = zeta(s);
    CHECK_ULP_CLOSE(-2.0063564559085849, hess(z, &s)[0][0], 1000);

    CHECK_ULP_CLOSE(-11.0 / 18, derivative([](const var& x) { return beta(x, var(3.0)); }, 1), 100);
    CHECK_ULP_CLOSE(-0.25, derivative([](const var& x) { return tgamma_delta_ratio(x, var(1.0)); }, 2), 100);
    CHECK_ULP_CLOSE(digamma(2.0), derivative([](const var& x) { return tgamma1pm1(x); }, 1), 100);
    CHECK_ULP_CLOSE(-0.93754825431584375, derivative([](const var& x) { return zeta(x + 1.0); }, 1), 100);
    CHECK_ULP_CLOSE(-0.030448457058393271, derivative([](const var& x) { return zeta(x); }, -2), 100);
}

// Arguments that are expressions, and functions that pass expressions on.
void test_expressions()
{
    using namespace boost::math;
    const double two_div_root_pi = constants::two_div_root_pi<double>();
    CHECK_ULP_CLOSE(digamma(30.0), derivative([](const var& x) { return lgamma(x + 1.0); }, 29), 20);
    CHECK_ULP_CLOSE(1.0, derivative([](const var& x) { return log1p(x * x); }, 1), 20);
    CHECK_ULP_CLOSE(two_div_root_pi * std::exp(-4.0), derivative([](const var& x) { return boost::math::erf(x + 1.0); }, 1), 100);
    CHECK_ULP_CLOSE(-two_div_root_pi * std::exp(-4.0), derivative([](const var& x) { return boost::math::erfc(x + 1.0); }, 1), 100);
    CHECK_ULP_CLOSE(6.0, derivative([](const var& x) { return powm1(x + 1.0, 2.0); }, 2), 20);
    CHECK_ULP_CLOSE(1 / (2 * std::sqrt(1.25)), derivative([](const var& x) { return sqrt1pm1(x - 1.0); }, 1.25), 20);
    // -i wraps around
    CHECK_ULP_CLOSE(2.0, var(var(5.0) - 3u).item(), 0);
}

// Coefficients in function-local statics outlive the tape they were recorded on.
void test_cleared_tape()
{
    auto& tape = get_active_tape<double, 1>();
    tape.clear();
    for (int i = 0; i < 3; ++i)
    {
        CHECK_ULP_CLOSE(1 / 1.3, derivative([](const var& x) { return boost::math::log1p(x); }, 0.3), 20);
        CHECK_ULP_CLOSE(std::exp(0.3), derivative([](const var& x) { return boost::math::expm1(x); }, 0.3), 20);
        CHECK_ULP_CLOSE(boost::math::trigamma(2.3), derivative([](const var& x) { return boost::math::digamma(x); }, 2.3), 100);
        tape.clear();
    }

    // Rewinding keeps what was recorded before the checkpoint, and only that.
    var before = 2.0;
    tape.add_checkpoint();
    var after = 3.0;
    tape.rewind_to_last_checkpoint();
    var y = before * after;
    const auto g = grad(y, &before, &after);
    CHECK_EQUAL(3.0, g[0]);
    CHECK_EQUAL(0.0, g[1]); // now a constant
    after = 3.0; // records it again
    y = before * after;
    CHECK_EQUAL(2.0, grad(y, &after)[0]);

    // The adjoint of a variable whose node is gone is zero, read through a const reference too.
    var gone = 4.0;
    var z = gone * gone;
    z.backward();
    const var& read_only = gone;
    CHECK_EQUAL(8.0, read_only.adjoint());
    tape.clear();
    CHECK_EQUAL(0.0, read_only.adjoint());
}

int main()
{

    for (double value : {1.0, 2.0, 30.0, 29.5, -0.25})
    {
        const double gamma = boost::math::tgamma(value);
        const double psi = boost::math::digamma(value);

        auto x = make_rvar<double, 1>(value);
        auto g = boost::math::tgamma(x);
        CHECK_ULP_CLOSE(gamma, g.item(), 4);
        CHECK_ULP_CLOSE(gamma * psi, grad(g, &x)[0], 8);

        auto y = make_rvar<double, 1>(value);
        int sign = 0;
        auto lg = boost::math::lgamma(y, &sign);
        CHECK_ULP_CLOSE(boost::math::lgamma(value), lg.item(), 4);
        CHECK_EQUAL(gamma < 0 ? -1 : 1, sign);
        CHECK_ULP_CLOSE(psi, grad(lg, &y)[0], 8);
    }

    auto x = make_rvar<double, 2>(30.0);
    auto g = boost::math::tgamma(x);
    const double psi = boost::math::digamma(30.0);
    const double psi1 = boost::math::trigamma(30.0);
    CHECK_ULP_CLOSE(boost::math::tgamma(30.0) * (psi * psi + psi1), hess(g, &x)[0][0], 16);

    auto y = make_rvar<double, 2>(30.0);
    auto lg = boost::math::lgamma(y);
    CHECK_ULP_CLOSE(psi1, hess(lg, &y)[0][0], 16);

    test_integer_arguments();
    test_expressions();
    test_cleared_tape();
    return boost::math::test::report_errors();
}
