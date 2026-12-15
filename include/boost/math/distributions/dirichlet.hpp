//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DISTRIBUTIONS_DIRICHLET_HPP
#define BOOST_MATH_DISTRIBUTIONS_DIRICHLET_HPP

// The Dirichlet distribution: the density on the simplex sum_j x_j = 1, x_j >= 0, proportional to
// prod_j x_j^(alpha_j - 1). It is multivariate, so it has only the functions below.

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/promotion.hpp>
#include <boost/math/distributions/fwd.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/gamma.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
#endif

BOOST_MATH_NAMESPACE_BEGIN

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class dirichlet_distribution
{
public:
   using value_type = RealType;
   using policy_type = Policy;

   // At least two concentrations, each finite and positive, in anything with size() and operator[]:
   // std::array, std::span, Eigen::VectorXd, say.
   template <class RandomAccessContainer>
   explicit dirichlet_distribution(const RandomAccessContainer& l_concentration) : dirichlet_distribution(to_std_vector(l_concentration)) {}

   explicit dirichlet_distribution(std::vector<RealType> l_concentration) : m_concentration(std::move(l_concentration))
   {
      constexpr auto function = "boost::math::dirichlet_distribution<%1%>::dirichlet_distribution";
      RealType invalid = 0;
      const char* message = nullptr;
      if (m_concentration.size() < 2)
      {
         invalid = RealType(m_concentration.size());
         message = "There must be at least two concentrations, but there were %1%.";
      }
      for (const RealType& a : m_concentration)
      {
         if (!message && (!(a > 0) || !(BOOST_MATH_NAMESPACE::isfinite)(a)))
         {
            invalid = a;
            message = "The concentrations must be finite and positive, but one was %1%.";
         }
      }
      if (message)
      {
         m_concentration.clear();
         policies::raise_domain_error<RealType>(function, message, invalid, Policy());
      }
   }

   // Empty if the concentrations given were not valid.
   const std::vector<RealType>& concentration() const { return m_concentration; }

   template <class RandomAccessContainer>
   static std::vector<RealType> to_std_vector(const RandomAccessContainer& v)
   {
      std::vector<RealType> result(static_cast<std::size_t>(v.size()));
      for (std::size_t i = 0; i < result.size(); ++i)
         result[i] = v[static_cast<decltype(v.size())>(i)];
      return result;
   }

private:
   std::vector<RealType> m_concentration;
};

BOOST_MATH_EXPORT using dirichlet = dirichlet_distribution<double>;

#ifdef __cpp_deduction_guides
// Integer concentrations make a distribution of double:
BOOST_MATH_EXPORT template <class RandomAccessContainer>
dirichlet_distribution(const RandomAccessContainer&) -> dirichlet_distribution<typename tools::promote_args<typename std::decay<decltype(std::declval<const RandomAccessContainer&>()[0])>::type>::type>;
BOOST_MATH_EXPORT template <class T>
dirichlet_distribution(std::vector<T>) -> dirichlet_distribution<typename tools::promote_args<T>::type>;
#endif

// x must have as many elements as there are concentrations, each in [0, 1], which sum to one to within sqrt(epsilon).
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType logpdf(const dirichlet_distribution<RealType, Policy>& dist, const std::vector<RealType>& x)
{
   BOOST_MATH_STD_USING
   constexpr auto function = "boost::math::logpdf(const dirichlet_distribution<%1%>&, const std::vector<%1%>&)";
   const std::vector<RealType>& a = dist.concentration();
   if (a.empty() || x.size() != a.size())
      return policies::raise_domain_error<RealType>(function, "The random variable must have as many elements as there are concentrations, but had %1%.", RealType(x.size()), Policy());
   RealType sum_x = 0, sum_a = 0, result = 0;
   for (std::size_t j = 0; j < a.size(); ++j)
   {
      if (!(x[j] >= 0 && x[j] <= 1))
         return policies::raise_domain_error<RealType>(function, "The elements of the random variable must be in [0, 1], but one was %1%.", x[j], Policy());
      sum_x += x[j];
      sum_a += a[j];
      if (a[j] != 1)
         result += (a[j] - 1) * log(x[j]);
      result -= BOOST_MATH_NAMESPACE::lgamma(a[j], Policy());
   }
   if (fabs(sum_x - 1) > tools::root_epsilon<RealType>())
      return policies::raise_domain_error<RealType>(function, "The elements of the random variable must sum to one, but their sum was %1%.", sum_x, Policy());
   if ((BOOST_MATH_NAMESPACE::isnan)(result))  // the density is infinite at one zero element and zero at another
      return policies::raise_domain_error<RealType>(function, "The density is not defined at this point (sum %1%).", sum_x, Policy());
   if (result > 0 && (BOOST_MATH_NAMESPACE::isinf)(result))
      return policies::raise_overflow_error<RealType>(function, nullptr, Policy());
   return result + BOOST_MATH_NAMESPACE::lgamma(sum_a, Policy());
}

// For any other vector type:
BOOST_MATH_EXPORT template <class RealType, class Policy, class RandomAccessContainer>
inline RealType logpdf(const dirichlet_distribution<RealType, Policy>& dist, const RandomAccessContainer& x)
{
   return logpdf(dist, dirichlet_distribution<RealType, Policy>::to_std_vector(x));
}

// A braced list is a std::vector.
BOOST_MATH_EXPORT template <class RealType, class Policy, class RandomAccessContainer = std::vector<RealType>>
inline RealType pdf(const dirichlet_distribution<RealType, Policy>& dist, const RandomAccessContainer& x)
{
   BOOST_MATH_STD_USING
   return exp(logpdf(dist, x));
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline std::vector<RealType> mean(const dirichlet_distribution<RealType, Policy>& dist)
{
   std::vector<RealType> result = dist.concentration();
   RealType sum = 0;
   for (const RealType& a : result)
      sum += a;
   for (RealType& a : result)
      a /= sum;
   return result;
}

// The variance of each element.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline std::vector<RealType> variance(const dirichlet_distribution<RealType, Policy>& dist)
{
   std::vector<RealType> result = dist.concentration();
   RealType sum = 0;
   for (const RealType& a : result)
      sum += a;
   for (RealType& a : result)
      a = (a / sum) * ((sum - a) / sum) / (sum + 1);
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType entropy(const dirichlet_distribution<RealType, Policy>& dist)
{
   const std::vector<RealType>& a = dist.concentration();
   if (a.empty())
      return policies::raise_domain_error<RealType>("boost::math::entropy(const dirichlet_distribution<%1%>&)", "The distribution is not valid (%1% concentrations).", RealType(0), Policy());
   RealType sum = 0, result = 0;
   for (const RealType& aj : a)
   {
      sum += aj;
      result += BOOST_MATH_NAMESPACE::lgamma(aj, Policy()) - (aj - 1) * BOOST_MATH_NAMESPACE::digamma(aj, Policy());
   }
   return result - BOOST_MATH_NAMESPACE::lgamma(sum, Policy()) + (sum - a.size()) * BOOST_MATH_NAMESPACE::digamma(sum, Policy());
}

BOOST_MATH_NAMESPACE_END

#endif
