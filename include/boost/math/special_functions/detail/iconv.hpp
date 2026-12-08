//  Copyright (c) 2009 John Maddock
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_ICONV_HPP
#define BOOST_MATH_ICONV_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/type_traits.hpp>
#include <boost/math/special_functions/round.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail{

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline int iconv_imp(T v, Policy const&, BOOST_MATH_NAMESPACE::true_type const&)
{
   // NaN and values outside the range of int give 0, so that the callers' (v - iconv(v) == 0) tests fail for them:
   const T limit = static_cast<T>((BOOST_MATH_NAMESPACE::numeric_limits<int>::max)());
   return (v > -limit && v < limit) ? static_cast<int>(v) : 0;
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline int iconv_imp(T v, Policy const& pol, BOOST_MATH_NAMESPACE::false_type const&)
{
   BOOST_MATH_STD_USING
   // As above: NaN and out of range values give 0 rather than raising a rounding error in iround:
   const T limit {static_cast<T>((BOOST_MATH_NAMESPACE::numeric_limits<int>::max)())};
   if (!(v > -limit && v < limit))
   {
      return 0;
   }
   return iround(v, pol);
}

template <class T, class Policy>
BOOST_MATH_GPU_ENABLED inline int iconv(T v, Policy const& pol)
{
   typedef typename BOOST_MATH_NAMESPACE::is_convertible<T, int>::type tag_type;
   return iconv_imp(v, pol, tag_type());
}


} BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_ICONV_HPP

