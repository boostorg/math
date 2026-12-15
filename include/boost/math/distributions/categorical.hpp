//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DISTRIBUTIONS_CATEGORICAL_HPP
#define BOOST_MATH_DISTRIBUTIONS_CATEGORICAL_HPP

// The categorical distribution of k = 0, ..., n - 1, with probabilities proportional to weights.
// It is a view of the weights, a std::span: this header needs C++20, and defines nothing without it.

#include <boost/math/tools/config.hpp>
#ifdef __has_include
#  if __has_include(<version>)
#    include <version>
#  endif
#endif
#ifdef __cpp_lib_span

#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/distributions/fwd.hpp>
#include <boost/math/distributions/complement.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/log1p.hpp>
#include <boost/math/special_functions/trunc.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
#endif

BOOST_MATH_NAMESPACE_BEGIN

namespace detail {

template <class T>
struct categorical_is_span : std::false_type {};
template <class T, std::size_t N>
struct categorical_is_span<std::span<T, N> > : std::true_type {};

} // namespace detail

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class categorical_distribution
{
   static_assert(!std::is_integral<RealType>::value, "The weights must be of a floating-point type.");
public:
   using value_type = RealType;
   using policy_type = Policy;
   using span_type = std::span<const RealType>;

   // Probabilities proportional to the weights: at least one, each finite and not negative, not all zero.
   // The distribution does not copy them: they must outlive it, so a temporary container is refused.
   explicit categorical_distribution(span_type l_weights) : m_weights(l_weights)
   {
      constexpr auto function = "boost::math::categorical_distribution<%1%>::categorical_distribution";
      RealType invalid = 0;
      const char* message = m_weights.empty() ? "There must be at least one outcome, but there were %1%." : nullptr;
      for (std::size_t k = 0; k < m_weights.size() && !message; ++k)
      {
         if (!((BOOST_MATH_NAMESPACE::isfinite)(m_weights[k]) && m_weights[k] >= 0))
         {
            invalid = m_weights[k];
            message = "The weights must be finite and not negative, but one was %1%.";
         }
         m_sum.add(m_weights[k]);
      }
      if (!message && !(m_sum.value() > 0 && (BOOST_MATH_NAMESPACE::isfinite)(m_sum.value())))
      {
         invalid = m_sum.value();
         message = "The weights must have a finite positive sum, but it was %1%.";
      }
      if (message)
      {
         policies::raise_domain_error<RealType>(function, message, invalid, Policy());
         m_weights = span_type();
      }
   }
   template <class Container, typename std::enable_if<!std::is_lvalue_reference<Container>::value && !detail::categorical_is_span<typename std::remove_cv<Container>::type>::value, bool>::type = true>
   explicit categorical_distribution(Container&&) = delete;

   // The weights, as given; empty if they were not valid.
   span_type weights() const { return m_weights; }
   std::size_t size() const { return m_weights.size(); }
   // The sum of the weights.
   const detail::compensated_sum<RealType>& normaliser() const { return m_sum; }
   // The probability of k < size().
   RealType probability(std::size_t k) const { return m_weights[k] / m_sum.value(); }

private:
   span_type m_weights;
   detail::compensated_sum<RealType> m_sum;
};

BOOST_MATH_EXPORT using categorical = categorical_distribution<double>;

template <class T, std::size_t N>
categorical_distribution(std::span<T, N>) -> categorical_distribution<typename std::remove_const<T>::type>;
template <class Container>
categorical_distribution(Container&) -> categorical_distribution<typename std::remove_const<typename Container::value_type>::type>;
template <class T, std::size_t N>
categorical_distribution(T (&)[N]) -> categorical_distribution<typename std::remove_const<T>::type>;

namespace detail {

// Whether k is an outcome; otherwise *result is what to return: NaN for a distribution that is not valid.
template <class RealType, class Policy>
inline bool categorical_outcome(const categorical_distribution<RealType, Policy>& dist, const RealType& k, const char* function, RealType* result)
{
   if (dist.size() == 0)
      *result = std::numeric_limits<RealType>::quiet_NaN();
   else if (!(k >= 0 && k <= RealType(dist.size() - 1)))
      *result = policies::raise_domain_error<RealType>(function, "The outcome must be in [0, n - 1], but got %1%.", k, Policy());
   else
      return true;
   return false;
}

// The probability of first <= k < last.
template <class RealType, class Policy>
inline RealType categorical_sum(const categorical_distribution<RealType, Policy>& dist, std::size_t first, std::size_t last)
{
   compensated_sum<RealType> sum;
   for (std::size_t k = first; k < last; ++k)
      sum.add(dist.weights()[k]);
   return sum.value() / dist.normaliser().value();
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline std::pair<RealType, RealType> range(const categorical_distribution<RealType, Policy>& dist)
{
   const RealType top = dist.size() ? RealType(dist.size() - 1) : std::numeric_limits<RealType>::quiet_NaN();
   return std::pair<RealType, RealType>(dist.size() ? RealType(0) : top, top);
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline std::pair<RealType, RealType> support(const categorical_distribution<RealType, Policy>& dist)
{
   return range(dist);
}

// Zero where k is not an integer.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType pdf(const categorical_distribution<RealType, Policy>& dist, const RealType& k)
{
   BOOST_MATH_STD_USING
   RealType result = 0;
   if (!detail::categorical_outcome(dist, k, "boost::math::pdf(const categorical_distribution<%1%>&, %1%)", &result) || floor(k) != k)
      return result;
   return dist.probability(static_cast<std::size_t>(lltrunc(k, Policy())));
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType logpdf(const categorical_distribution<RealType, Policy>& dist, const RealType& k)
{
   BOOST_MATH_STD_USING
   RealType result = -std::numeric_limits<RealType>::infinity();
   if (!detail::categorical_outcome(dist, k, "boost::math::logpdf(const categorical_distribution<%1%>&, %1%)", &result) || floor(k) != k)
      return result;
   const std::size_t i = static_cast<std::size_t>(lltrunc(k, Policy()));
   return dist.weights()[i] > 0 ? RealType(log(dist.probability(i))) : result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType cdf(const categorical_distribution<RealType, Policy>& dist, const RealType& k)
{
   RealType result = 0;
   if (!detail::categorical_outcome(dist, k, "boost::math::cdf(const categorical_distribution<%1%>&, %1%)", &result))
      return result;
   const std::size_t i = static_cast<std::size_t>(lltrunc(k, Policy()));
   return i + 1 == dist.size() ? RealType(1) : detail::categorical_sum(dist, 0, i + 1);
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType cdf(const complemented2_type<categorical_distribution<RealType, Policy>, RealType>& c)
{
   RealType result = 0;
   if (!detail::categorical_outcome(c.dist, c.param, "boost::math::cdf(const categorical_distribution<%1%>&, %1%)", &result))
      return result;
   return detail::categorical_sum(c.dist, static_cast<std::size_t>(lltrunc(c.param, Policy())) + 1, c.dist.size());
}

// The least k with cdf(k) >= p.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType quantile(const categorical_distribution<RealType, Policy>& dist, const RealType& p)
{
   if (dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();
   if (!(p >= 0 && p <= 1))
      return policies::raise_domain_error<RealType>("boost::math::quantile(const categorical_distribution<%1%>&, %1%)", "The probability must be in [0, 1], but got %1%.", p, Policy());
   detail::compensated_sum<RealType> sum;
   std::size_t k = 0;
   for (; k + 1 < dist.size(); ++k)
   {
      sum.add(dist.weights()[k]);
      if (sum.value() / dist.normaliser().value() >= p)
         break;
   }
   while (k + 1 < dist.size() && dist.weights()[k] == 0)
      ++k;  // at the end of the range of probabilities
   return RealType(k);
}

// The least k with cdf(complement(k)) <= q.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType quantile(const complemented2_type<categorical_distribution<RealType, Policy>, RealType>& c)
{
   const categorical_distribution<RealType, Policy>& dist = c.dist;
   if (dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();
   if (!(c.param >= 0 && c.param <= 1))
      return policies::raise_domain_error<RealType>("boost::math::quantile(const categorical_distribution<%1%>&, %1%)", "The probability must be in [0, 1], but got %1%.", c.param, Policy());
   // k goes down for as long as the probability of k and above is at most q.
   detail::compensated_sum<RealType> sum;
   std::size_t k = dist.size() - 1;
   for (; k > 0; --k)
   {
      sum.add(dist.weights()[k]);
      if (sum.value() / dist.normaliser().value() > c.param)
         break;
   }
   while (k + 1 < dist.size() && dist.weights()[k] == 0)
      ++k;  // at the end of the range of probabilities
   return RealType(k);
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType mean(const categorical_distribution<RealType, Policy>& dist)
{
   if (dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();
   detail::compensated_sum<RealType> sum;
   for (std::size_t k = 1; k < dist.size(); ++k)
      sum.add(RealType(k) * dist.weights()[k]);
   return sum.value() / dist.normaliser().value();
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType variance(const categorical_distribution<RealType, Policy>& dist)
{
   if (dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();
   const RealType centre = mean(dist);
   detail::compensated_sum<RealType> sum;
   for (std::size_t k = 0; k < dist.size(); ++k)
      sum.add((RealType(k) - centre) * (RealType(k) - centre) * dist.weights()[k]);
   return sum.value() / dist.normaliser().value();
}

// The first of the most probable outcomes.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType mode(const categorical_distribution<RealType, Policy>& dist)
{
   if (dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();
   const auto w = dist.weights();
   return RealType(std::max_element(w.begin(), w.end()) - w.begin());
}

// -sum P log(P), in nats: a sum of terms that are not negative.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType entropy(const categorical_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING
   if (dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();
   const std::size_t largest = static_cast<std::size_t>(lltrunc(mode(dist), Policy()));
   detail::compensated_sum<RealType> sum, others;
   for (std::size_t k = 0; k < dist.size(); ++k)
   {
      const RealType p = dist.probability(k);
      if (k == largest || p == 0)
         continue;
      others.add(p);
      sum.add(-p * log(p));
   }
   // The largest probability is 1 - others, and near 1 its logarithm comes from the others:
   const RealType p = dist.probability(largest);
   sum.add(others.value() < 0.5 ? RealType(-(1 - others.value()) * BOOST_MATH_NAMESPACE::log1p(RealType(-others.value()), Policy())) : RealType(-p * log(p)));
   return sum.value();
}

BOOST_MATH_NAMESPACE_END

// This include must be at the end, *after* the accessors
// for this distribution have been defined, in order to
// keep compilers that support two-phase lookup happy.
#include <boost/math/distributions/detail/derived_accessors.hpp>

#endif // __cpp_lib_span
#endif // BOOST_MATH_DISTRIBUTIONS_CATEGORICAL_HPP
