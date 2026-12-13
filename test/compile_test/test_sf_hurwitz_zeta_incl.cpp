//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/special_functions/hurwitz_zeta.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/special_functions/hurwitz_zeta.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   check_result<double>(boost::math::hurwitz_zeta(2.0, 1.0));
   check_result<float>(boost::math::hurwitz_zeta(2.0f, 1.0f));
   const std::complex<double> z = boost::math::hurwitz_zeta(std::complex<double>(2.0, 1.0), std::complex<double>(0.5, 0.25));
   check_result<double>(z.real());
   const std::complex<double> p = boost::math::hurwitz_zeta_near_one(std::complex<double>(1e-20, 0.0), std::complex<double>(1.5, 0.0));
   check_result<double>(p.real());
}
