//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/special_functions/lerch_phi.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/special_functions/lerch_phi.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   const std::complex<double> phi_d = boost::math::lerch_phi(std::complex<double>(0.5, 0.25), std::complex<double>(2.0, 1.0), 1.5);
   check_result<double>(phi_d.real());
   const std::complex<float> phi_f = boost::math::lerch_phi(std::complex<float>(0.5f, 0.25f), std::complex<float>(2.0f, 1.0f), 1.5f);
   check_result<float>(phi_f.real());
   const std::complex<double> phi_c = boost::math::lerch_phi(std::complex<double>(0.5, 0.25), std::complex<double>(2.0, 1.0), std::complex<double>(1.5, 0.5));
   check_result<double>(phi_c.real());
   const std::complex<float> phi_cf = boost::math::lerch_phi(std::complex<float>(0.5f, 0.25f), std::complex<float>(2.0f, 1.0f), std::complex<float>(1.5f, 0.5f));
   check_result<float>(phi_cf.real());
   const std::complex<double> li_d = boost::math::lerch_polylog(std::complex<double>(2.0, 0.0), std::complex<double>(0.5, 0.0));
   check_result<double>(li_d.real());
}
