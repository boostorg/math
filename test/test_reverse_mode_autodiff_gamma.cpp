// Copyright Akshay Kumar Sharma 2026
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#include <boost/math/differentiation/autodiff_reverse.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/trigamma.hpp>
#include <initializer_list>
#include "math_unit_test.hpp"

int main()
{
    using namespace boost::math::differentiation::reverse_mode;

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
    return boost::math::test::report_errors();
}
