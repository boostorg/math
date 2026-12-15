//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DISTRIBUTIONS_MULTIVARIATE_NORMAL_HPP
#define BOOST_MATH_DISTRIBUTIONS_MULTIVARIATE_NORMAL_HPP

// The normal distribution in n dimensions. It is multivariate, so it has only the functions below.
// Matrices are std::mdspan: this header needs C++23, and defines nothing without it.

#include <boost/math/tools/config.hpp>
#ifdef __has_include
#  if __has_include(<version>)
#    include <version>
#  endif
#endif
#ifdef __cpp_lib_mdspan

#include <boost/math/constants/constants.hpp>
#include <boost/math/distributions/fwd.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/tools/detail/linear_algebra/cholesky.hpp>
#include <boost/math/tools/promotion.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <cstddef>
#include <array>
#include <mdspan>
#include <type_traits>
#include <utility>
#include <vector>
#endif

BOOST_MATH_NAMESPACE_BEGIN

namespace detail {

// A matrix is a std::mdspan, or anything with rows(), cols() and operator()(i, j), such as an Eigen matrix.
template <class Element, class Extents, class Layout, class Accessor>
inline std::size_t matrix_rows(const std::mdspan<Element, Extents, Layout, Accessor>& m) { return static_cast<std::size_t>(m.extent(0)); }
template <class Element, class Extents, class Layout, class Accessor>
inline std::size_t matrix_columns(const std::mdspan<Element, Extents, Layout, Accessor>& m) { return static_cast<std::size_t>(m.extent(1)); }
template <class Element, class Extents, class Layout, class Accessor>
inline Element matrix_element(const std::mdspan<Element, Extents, Layout, Accessor>& m, std::size_t i, std::size_t j)
{
   // An array of indices, not m[i, j]: that needs the multidimensional subscript operator of the language.
   return m[std::array<typename Extents::index_type, 2>{ static_cast<typename Extents::index_type>(i), static_cast<typename Extents::index_type>(j) }];
}
template <class MatrixType>
inline std::size_t matrix_rows(const MatrixType& m) { return static_cast<std::size_t>(m.rows()); }
template <class MatrixType>
inline std::size_t matrix_columns(const MatrixType& m) { return static_cast<std::size_t>(m.cols()); }
template <class MatrixType>
inline auto matrix_element(const MatrixType& m, std::size_t i, std::size_t j) -> decltype(m(m.rows(), m.cols()))
{
   return m(static_cast<decltype(m.rows())>(i), static_cast<decltype(m.cols())>(j));
}

// A vector is anything with size() and operator[]: std::vector, std::array, std::span, an Eigen vector.
template <class RealType, class RandomAccessContainer>
inline std::vector<RealType> to_std_vector(const RandomAccessContainer& v)
{
   std::vector<RealType> result(static_cast<std::size_t>(v.size()));
   for (std::size_t i = 0; i < result.size(); ++i)
      result[i] = v[static_cast<decltype(v.size())>(i)];
   return result;
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class multivariate_normal_distribution
{
public:
   using value_type = RealType;
   using policy_type = Policy;

   using matrix_type = std::mdspan<const RealType, std::dextents<std::size_t, 2> >;

   // A mean of n > 0 elements, and a positive definite n by n covariance matrix, of which only the lower triangle
   // is read. Both are copied. RandomAccessContainer is anything with size() and operator[]; MatrixType is a std::mdspan, or anything
   // with rows(), cols() and operator()(i, j): Eigen::VectorXd and Eigen::MatrixXd, say.
   template <class RandomAccessContainer, class MatrixType>
   multivariate_normal_distribution(const RandomAccessContainer& l_mean, const MatrixType& l_covariance)
      : multivariate_normal_distribution(detail::to_std_vector<RealType>(l_mean), l_covariance) {}

   template <class MatrixType>
   multivariate_normal_distribution(std::vector<RealType> l_mean, const MatrixType& l_covariance)
      : m_mean(std::move(l_mean))
   {
      constexpr auto function = "boost::math::multivariate_normal_distribution<%1%>::multivariate_normal_distribution";
      const std::size_t n = m_mean.size();
      bool finite = true;
      for (const RealType& m : m_mean)
         finite = finite && (BOOST_MATH_NAMESPACE::isfinite)(m);
      if (n == 0 || !finite || detail::matrix_rows(l_covariance) != n || detail::matrix_columns(l_covariance) != n)
      {
         policies::raise_domain_error<RealType>(function, "The mean must have n > 0 finite elements and the covariance be n by n, but the mean had %1%.", RealType(n), Policy());
         return;
      }
      m_covariance.resize(n * n);
      for (std::size_t i = 0; i < n; ++i)
         for (std::size_t j = 0; j <= i; ++j)
         {
            m_covariance[j * n + i] = m_covariance[i * n + j] = detail::matrix_element(l_covariance, i, j);
            finite = finite && (BOOST_MATH_NAMESPACE::isfinite)(m_covariance[i * n + j]);
         }
      m_cholesky = m_covariance;
      if (!finite || !tools::detail::cholesky(m_cholesky.data(), n))
      {
         m_cholesky.clear();
         policies::raise_domain_error<RealType>(function, "The covariance is not finite and positive definite (n = %1%).", RealType(n), Policy());
         return;
      }
      for (std::size_t i = 0; i < n; ++i)
         for (std::size_t j = i + 1; j < n; ++j)
            m_cholesky[i * n + j] = 0;
   }

   std::size_t dimension() const { return m_mean.size(); }
   const std::vector<RealType>& mean() const { return m_mean; }
   // Views of this object's storage, by rows:
   matrix_type covariance() const { return view(m_covariance); }
   // The lower triangular L with covariance = L L^T; empty if the parameters were not valid.
   matrix_type cholesky() const { return view(m_cholesky); }

private:
   matrix_type view(const std::vector<RealType>& m) const { return matrix_type(m.data(), m.empty() ? 0 : dimension(), m.empty() ? 0 : dimension()); }

   std::vector<RealType> m_mean, m_covariance, m_cholesky;
};

BOOST_MATH_EXPORT using multivariate_normal = multivariate_normal_distribution<double>;

BOOST_MATH_EXPORT template <class RandomAccessContainer, class MatrixType>
multivariate_normal_distribution(const RandomAccessContainer&, const MatrixType&) -> multivariate_normal_distribution<typename tools::promote_args<std::decay_t<decltype(std::declval<const RandomAccessContainer&>()[0])> >::type>;
BOOST_MATH_EXPORT template <class T, class MatrixType>
multivariate_normal_distribution(std::vector<T>, const MatrixType&) -> multivariate_normal_distribution<typename tools::promote_args<T>::type>;

namespace detail {

// The sum of the logarithms of the diagonal of the Cholesky factor: half the log-determinant of the covariance.
template <class RealType, class Policy>
inline bool multivariate_normal_log_scale(const char* function, const multivariate_normal_distribution<RealType, Policy>& dist, RealType* result)
{
   BOOST_MATH_STD_USING
   const std::size_t n = dist.dimension();
   if (dist.cholesky().empty())
   {
      *result = policies::raise_domain_error<RealType>(function, "The parameters of the distribution are not valid (n = %1%).", RealType(n), Policy());
      return false;
   }
   *result = 0;
   for (std::size_t i = 0; i < n; ++i)
      *result += log(dist.cholesky()[std::array<std::size_t, 2>{ i, i }]);
   return true;
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType logpdf(const multivariate_normal_distribution<RealType, Policy>& dist, const std::vector<RealType>& x)
{
   BOOST_MATH_STD_USING
   constexpr auto function = "boost::math::logpdf(const multivariate_normal_distribution<%1%>&, const std::vector<%1%>&)";
   const std::size_t n = dist.dimension();
   RealType log_scale;
   if (!detail::multivariate_normal_log_scale(function, dist, &log_scale))
      return log_scale;
   if (x.size() != n)
      return policies::raise_domain_error<RealType>(function, "The random variable must have as many elements as the mean, but had %1%.", RealType(x.size()), Policy());
   std::vector<RealType> z = x;
   for (std::size_t i = 0; i < n; ++i)
      z[i] -= dist.mean()[i];
   tools::detail::forward_solve(dist.cholesky().data_handle(), n, z.data());
   const RealType r2 = tools::detail::dot(z.data(), z.data(), n);
   if ((BOOST_MATH_NAMESPACE::isnan)(r2))
      return policies::raise_domain_error<RealType>(function, "The random variable must not be NaN, but its distance from the mean was %1%.", r2, Policy());
   return -(r2 + n * log(constants::two_pi<RealType>())) / 2 - log_scale;
}

// For any other vector type:
BOOST_MATH_EXPORT template <class RealType, class Policy, class RandomAccessContainer>
inline RealType logpdf(const multivariate_normal_distribution<RealType, Policy>& dist, const RandomAccessContainer& x)
{
   return logpdf(dist, detail::to_std_vector<RealType>(x));
}

// A braced list is a std::vector.
BOOST_MATH_EXPORT template <class RealType, class Policy, class RandomAccessContainer = std::vector<RealType>>
inline RealType pdf(const multivariate_normal_distribution<RealType, Policy>& dist, const RandomAccessContainer& x)
{
   BOOST_MATH_STD_USING
   return exp(logpdf(dist, x));
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline const std::vector<RealType>& mean(const multivariate_normal_distribution<RealType, Policy>& dist)
{
   return dist.mean();
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType entropy(const multivariate_normal_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING
   RealType log_scale;
   if (!detail::multivariate_normal_log_scale("boost::math::entropy(const multivariate_normal_distribution<%1%>&)", dist, &log_scale))
      return log_scale;
   return dist.dimension() * (1 + log(constants::two_pi<RealType>())) / 2 + log_scale;
}

BOOST_MATH_NAMESPACE_END

#endif // __cpp_lib_mdspan
#endif
