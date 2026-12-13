//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/tools/double_word_functions.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/tools/double_word_functions.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   using boost::math::detail::dw64;
   const dw64 e = boost::math::detail::dw_exp(dw64{1.0, 0.0});
   check_result<double>(e.hi);
   dw64 sn, cs;
   boost::math::detail::dw_sincos(dw64{0.5, 0.0}, sn, cs);
   check_result<double>(sn.hi + cs.hi + boost::math::detail::dw_log(dw64{2.0, 0.0}).hi + boost::math::detail::dw_atan2(dw64{1.0, 0.0}, dw64{1.0, 0.0}).hi);
}
