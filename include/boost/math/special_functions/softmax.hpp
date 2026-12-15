//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_SOFTMAX_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_SOFTMAX_HPP

#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#endif
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/tools/config.hpp>

BOOST_MATH_NAMESPACE_BEGIN

// softmax(x / temperature) without allocating: out[k] = exp(x[k] / T) / sum_j exp(x[j] / T), without overflow; out may be first.
// A logit of -infinity gives 0, and a single one of +infinity gives 1 there and 0 elsewhere. As T -> 0 the
// largest logits share the probability equally, which is what T = 0 gives. A domain error (every output NaN) for
// no logits, a NaN, logits all -infinity, more than one of +infinity, or a temperature that is not in [0, infinity).
// Returns the end of the output.
BOOST_MATH_EXPORT template <class ForwardIterator, class OutputIterator, class Policy>
OutputIterator softmax(ForwardIterator first, ForwardIterator last, OutputIterator out, typename std::iterator_traits<ForwardIterator>::value_type temperature, const Policy& pol)
{
   BOOST_MATH_STD_USING
   using Real = typename std::iterator_traits<ForwardIterator>::value_type;
   constexpr auto function = "boost::math::softmax<%1%>(first, last, out, temperature)";
   const Real infinity = std::numeric_limits<Real>::infinity();
   Real largest = -infinity, invalid = 0;
   std::size_t ties = 0;
   const char* message = first == last ? "There must be at least one logit, but there were %1%." : nullptr;
   if (!(temperature >= 0 && temperature < infinity))
   {
      message = "The temperature must be in [0, infinity), but got %1%.";
      invalid = temperature;
   }
   for (auto i = first; i != last && !message; ++i)
   {
      if ((BOOST_MATH_NAMESPACE::isnan)(*i))
      {
         message = "The logits must not be NaN, but one was %1%.";
         invalid = *i;
      }
      ties = *i > largest ? 1 : ties + (*i == largest);
      largest = *i > largest ? Real(*i) : largest;
   }
   if (!message && (largest == -infinity || (largest == infinity && ties > 1)))
   {
      message = "The logits must not all be -infinity, and at most one may be +infinity, but the largest was %1%.";
      invalid = largest;
   }
   if (message)
   {
      const Real nan = policies::raise_domain_error<Real>(function, message, invalid, pol);
      for (; first != last; ++first)
         *out++ = nan;
      return out;
   }
   // The limit: the largest logits, equally.
   const bool hard = temperature == 0 || largest == infinity;
   Real sum = 0;
   for (auto i = first; i != last && !hard; ++i)
      sum += *i == largest ? Real(1) : Real(exp((*i - largest) / temperature));
   for (; first != last; ++first)
   {
      const Real x = *first;  // read before the write: out may be first
      *out++ = hard ? (x == largest ? Real(1) / ties : Real(0)) : x == largest ? Real(1 / sum) : Real(exp((x - largest) / temperature) / sum);
   }
   return out;
}

BOOST_MATH_EXPORT template <class ForwardIterator, class OutputIterator>
inline OutputIterator softmax(ForwardIterator first, ForwardIterator last, OutputIterator out, typename std::iterator_traits<ForwardIterator>::value_type temperature = 1)
{
   return softmax(first, last, out, temperature, policies::policy<>());
}

// The same as a new container, of the type of the logits.
BOOST_MATH_EXPORT template <class Container, class Policy>
inline Container softmax(const Container& logits, typename Container::value_type temperature, const Policy& pol)
{
   Container result(logits);
   softmax(std::begin(logits), std::end(logits), std::begin(result), temperature, pol);
   return result;
}

BOOST_MATH_EXPORT template <class Container>
inline Container softmax(const Container& logits, typename Container::value_type temperature = 1)
{
   return softmax(logits, temperature, policies::policy<>());
}

BOOST_MATH_NAMESPACE_END

#endif
