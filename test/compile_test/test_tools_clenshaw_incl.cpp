//  Copyright Salvatore Pennacchio 2027.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header
// #includes all the files that it needs to.
//
#include <boost/math/tools/clenshaw.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

template <class T>
struct chebyshev_coefficients
{
   std::pair<T, T> operator()(int) const { return std::pair<T, T>(T(1), T(-1)); }
};

template <class T>
struct two_terms
{
   std::size_t size() const { return 2; }
   T operator[](std::size_t) const { return T(1); }
};

template <class T>
void instantiate(const T& x)
{
   check_result<T>(boost::math::tools::clenshaw_recurrence(two_terms<T>(), chebyshev_coefficients<T>(), x, x));
   check_result<T>(boost::math::tools::clenshaw_recurrence_log(two_terms<T>(), chebyshev_coefficients<T>(), x, x));
   check_result<T>(boost::math::tools::clenshaw_recurrence_minimal(two_terms<T>(), chebyshev_coefficients<T>(), x, x));
}

void compile_and_link_test()
{
   instantiate<float>(f);
   instantiate<double>(d);
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
   instantiate<long double>(l);
#endif
}
