//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/distributions/categorical.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/distributions/categorical.hpp>
#include "test_compile_result.hpp"

#ifdef __cpp_lib_span

void compile_and_link_test()
{
   const double weights[] = { 1, 2 };
   const boost::math::categorical_distribution<double> dist{ std::span<const double>(weights) };
   check_result<double>(boost::math::pdf(dist, 1.0));
   check_result<double>(boost::math::cdf(dist, 1.0));
   check_result<double>(boost::math::quantile(dist, 0.5));
   check_result<double>(boost::math::entropy(dist));
}

template class boost::math::categorical_distribution<float, boost::math::policies::policy<> >;
template class boost::math::categorical_distribution<double, boost::math::policies::policy<> >;

#else // The distribution needs std::span (C++20).

void compile_and_link_test()
{
}

#endif
