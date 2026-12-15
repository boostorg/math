//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/distributions/dirichlet.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/distributions/dirichlet.hpp>
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   const boost::math::dirichlet_distribution<double> dist({ 1, 2 });
   check_result<double>(boost::math::logpdf(dist, std::vector<double>{ 0.5, 0.5 }));
   check_result<double>(boost::math::pdf(dist, std::vector<double>{ 0.5, 0.5 }));
   check_result<double>(boost::math::entropy(dist));
}

template class boost::math::dirichlet_distribution<float, boost::math::policies::policy<> >;
template class boost::math::dirichlet_distribution<double, boost::math::policies::policy<> >;
