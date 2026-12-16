//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/distributions/continuous_bernoulli.hpp>
// #includes all the files that it needs to.
//
#define BOOST_MATH_ASSERT_UNDEFINED_POLICY false
#include <boost/math/distributions/continuous_bernoulli.hpp>
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   TEST_DIST_FUNC(continuous_bernoulli)
}

template class boost::math::continuous_bernoulli_distribution<float, boost::math::policies::policy<> >;
template class boost::math::continuous_bernoulli_distribution<double, boost::math::policies::policy<> >;
