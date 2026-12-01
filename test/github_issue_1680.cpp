//  Copyright Matt Borland, 2026
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
//  See: https://github.com/boostorg/math/issues/1680
//
//  a == 1e-300 and b == -1000000.1 are the smallest a and b in the negative b region table
//  of hypergeometric_1F1, and either one used to read outside that table.

#include <boost/math/special_functions/hypergeometric_1F1.hpp>
#include <boost/math/special_functions/relative_difference.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/core/lightweight_test.hpp>
#include <stdexcept>

int main()
{
    using boost::math::hypergeometric_1F1;
    using boost::math::relative_difference;
    using ignore_overflow = boost::math::policies::policy<boost::math::policies::overflow_error<boost::math::policies::ignore_error>>;

    // Reproducer from the issue: the exact value is about Gamma(b) / Gamma(a) * e^z * z^(a - b),
    // which is far outside the range of double.
    constexpr double b {-6.693611945725211};
    BOOST_TEST_THROWS(hypergeometric_1F1(1e-300, b, 4.904091779483435e+21), std::overflow_error);
    BOOST_TEST((boost::math::isinf)(hypergeometric_1F1(1e-300, b, 4.904091779483435e+21, ignore_overflow())));

    // Finite results on the a == 1e-300 edge, reference values from cpp_bin_float_100
    BOOST_TEST_EQ(hypergeometric_1F1(1e-300, b, 100.0), 1.0);
    BOOST_TEST(relative_difference(hypergeometric_1F1(1e-300, b, 1000.0), -3.299394917236852084329333325061141135913e+151) < 1e-13);

    // Finite results on the b == -1000000.1 edge, reference values from cpp_bin_float_100
    BOOST_TEST_EQ(hypergeometric_1F1(1e-280, -1000000.1, 1e5), 1.0);
    BOOST_TEST(relative_difference(hypergeometric_1F1(0.5, -1000000.1, 1e5), 0.9534625965344601054559529151393279301566) < 1e-14);

    return boost::report_errors();
}
