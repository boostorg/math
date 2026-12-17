//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// The function of a real Boost.Multiprecision type must compile when no complex header of Multiprecision is included
// (boostorg/math#1732): the complex type of the working arithmetic is then a plain struct of the header.
//
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

void compile_and_link_test()
{
   using mp_real = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<110>, boost::multiprecision::et_off>;
   const mp_real s = mp_real(1) / 3;
   const mp_real hz = boost::math::hurwitz_zeta(s, mp_real(1));
   if (!(hz < 0))
   {
      throw 0;
   }
   const boost::multiprecision::cpp_bin_float_50 h50 = boost::math::hurwitz_zeta(boost::multiprecision::cpp_bin_float_50(2), boost::multiprecision::cpp_bin_float_50(1));
   if (!(h50 > 1))
   {
      throw 0;
   }
}
