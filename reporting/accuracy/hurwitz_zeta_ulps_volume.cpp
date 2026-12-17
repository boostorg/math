//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Writes the error of the real part of hurwitz_zeta(s, a) in double over Re s in [-13, 30], Im s in [0, 40] and
// a in [0.05, 100] (logarithmic) as a raw 64 x 64 x 64 array of floats, a fastest. The reference is the same
// function in 50 digits. Requires C++23.

#include <complex>
#include <fstream>
#include <iostream>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/math/tools/ulps_volume.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

using boost::math::tools::ulps_volume;
using PreciseReal = boost::multiprecision::cpp_bin_float_50;
using CoarseReal = double;

int main()
{
   auto precise = [](PreciseReal const & re_s, PreciseReal const & im_s, PreciseReal const & a) {
      return boost::math::hurwitz_zeta(boost::multiprecision::cpp_complex_50(re_s, im_s), boost::multiprecision::cpp_complex_50(a, 0)).real();
   };
   auto hurwitz_zeta = [](CoarseReal re_s, CoarseReal im_s, CoarseReal a) {
      return boost::math::hurwitz_zeta(std::complex<CoarseReal>(re_s, im_s), std::complex<CoarseReal>(a, 0)).real();
   };

   auto v = ulps_volume<decltype(precise), PreciseReal, CoarseReal>(precise, {-13, 0, 0.05}, {30, 40, 100}, {64, 64, 64}, {false, false, true});
   v.add_fn(hurwitz_zeta, "Re hurwitz_zeta");
   std::cout << v.summary();

   auto const error = v.error_over_cond();
   std::ofstream file("hurwitz_zeta_error_over_cond.f32", std::ios::binary);
   file.write(reinterpret_cast<char const *>(error.data_handle()), error.size()*sizeof(float));
}
