//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Writes the error of hypergeometric_1F1(a, b, z) in double over the box [-10, 10]^3 as a raw 64 x 64 x 64 array
// of floats, z fastest. The reference is the same function in 50 digits. Requires C++23.

#include <fstream>
#include <iostream>
#include <boost/math/special_functions/hypergeometric_1F1.hpp>
#include <boost/math/tools/ulps_volume.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

using boost::math::tools::ulps_volume;
using PreciseReal = boost::multiprecision::cpp_bin_float_50;
using CoarseReal = double;

int main()
{
   auto precise = [](PreciseReal const & a, PreciseReal const & b, PreciseReal const & z) { return boost::math::hypergeometric_1F1(a, b, z); };
   auto hypergeometric_1F1 = [](CoarseReal a, CoarseReal b, CoarseReal z) { return boost::math::hypergeometric_1F1(a, b, z); };

   auto v = ulps_volume<decltype(precise), PreciseReal, CoarseReal>(precise, {-10, -10, -10}, {10, 10, 10});
   v.add_fn(hypergeometric_1F1, "hypergeometric_1F1");
   std::cout << v.summary();

   auto const error = v.error_over_cond();
   std::ofstream file("hypergeometric_1F1_error_over_cond.f32", std::ios::binary);
   file.write(reinterpret_cast<char const *>(error.data_handle()), error.size()*sizeof(float));
}
