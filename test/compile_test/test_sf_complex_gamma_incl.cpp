//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/special_functions/complex_gamma.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/special_functions/complex_gamma.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   check_result<float>(boost::math::lgamma(std::complex<float>(f, f)).real());
   check_result<double>(boost::math::lgamma(std::complex<double>(d, d)).real());
   check_result<double>(boost::math::tgamma(std::complex<double>(d, d)).imag());
   check_result<double>(boost::math::digamma(std::complex<double>(d, d), boost::math::policies::policy<>()).real());
}
