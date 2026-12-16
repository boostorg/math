//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/special_functions/softmax.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/special_functions/softmax.hpp>
#include "test_compile_result.hpp"
#include <vector>

void compile_and_link_test()
{
   const float x[2] = { 0, 1 };
   float p[2];
   check_result<float*>(boost::math::softmax(x, x + 2, p));
   check_result<float*>(boost::math::softmax(x, x + 2, p, 2.0f));
   check_result<std::vector<double> >(boost::math::softmax(std::vector<double>(2), 2.0));
}
