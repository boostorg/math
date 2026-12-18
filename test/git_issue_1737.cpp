//  Copyright Nick Thompson, 2026
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
//  See: https://github.com/boostorg/math/issues/1737
//
//  ibeta_inv, gamma_p_inv and gamma_q_inv stopped iterating at half precision,
//  which is not enough once the distribution is narrow: large a and b.

#include <boost/math/distributions/binomial.hpp>
#include <boost/math/special_functions/gamma.hpp>

#include "math_unit_test.hpp"

int main()
{
    using binomial = boost::math::binomial_distribution<double>;

    // References from cpp_bin_float_100, agreeing with the Arb values in the issue.
    CHECK_ULP_CLOSE(0.0999941201738199549096303830566, binomial::find_lower_bound_on_p(1e10, 1e9, 0.025), 4);
    CHECK_ULP_CLOSE(0.100005880057727128767534209169, binomial::find_upper_bound_on_p(1e10, 1e9, 0.025), 4);
    CHECK_ULP_CLOSE(0.0999993636097941658135766800064, binomial::find_lower_bound_on_p(2e12, 2e11, 0.00135), 4);
    CHECK_ULP_CLOSE(0.100000636392739132122420870209, binomial::find_upper_bound_on_p(2e12, 2e11, 0.00135), 4);
    CHECK_ULP_CLOSE(0.0999999549050631554022716830992, binomial::find_lower_bound_on_p(1e15, 1e14, 1e-6), 4);
    CHECK_ULP_CLOSE(0.100000045094949161954013916596, binomial::find_upper_bound_on_p(1e15, 1e14, 1e-6), 4);

    CHECK_ULP_CLOSE(998828925.067988867035861278067, boost::math::gamma_p_inv(1e9, 1e-300), 4);
    CHECK_ULP_CLOSE(1001171989.25689329855078282719, boost::math::gamma_q_inv(1e9, 1e-300), 4);

    return boost::math::test::report_errors();
}
