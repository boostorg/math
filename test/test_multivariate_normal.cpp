//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <boost/math/distributions/multivariate_normal.hpp>
#include <boost/math/distributions/normal.hpp>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#ifdef __cpp_lib_mdspan

using namespace boost::math;

// The interface of an Eigen matrix, stored by columns.
template <class Real>
struct eigen_like
{
   std::array<Real, 9> a;
   std::ptrdiff_t rows() const { return 3; }
   std::ptrdiff_t cols() const { return 3; }
   Real operator()(std::ptrdiff_t i, std::ptrdiff_t j) const { return a[static_cast<std::size_t>(i + 3 * j)]; }
};

template <class Real>
static void test_values()
{
   using std::exp;
   // Only the lower triangle is read:
   Real c[] = { 4, 99, 99, 1, 3, 99, Real(0.5), Real(0.25), 2 };
   const multivariate_normal_distribution<Real> d({ 1, 2, 3 }, std::mdspan(c, 3, 3));
   CHECK_EQUAL(std::size_t(3), d.dimension());
   CHECK_EQUAL(Real(2), mean(d)[1]);
   CHECK_EQUAL(Real(0.25), (d.covariance()[1, 2]));
   CHECK_EQUAL(Real(2), (d.cholesky()[0, 0]));
   CHECK_EQUAL(Real(0), (d.cholesky()[0, 1]));
   // Any layout will do: by columns, the same nine numbers are the transpose, whose lower triangle is all 99 and 0.5.
   Real columns[] = { 4, 1, Real(0.5), 99, 3, Real(0.25), 99, 99, 2 };
   const multivariate_normal_distribution<Real> e({ 1, 2, 3 }, std::mdspan<Real, std::dextents<int, 2>, std::layout_left>(columns, 3, 3));
   CHECK_EQUAL(entropy(d), entropy(e));
   // Any vector with size() and operator[], and any matrix with rows(), cols() and operator()(i, j):
   const std::array<Real, 3> mu = { 1, 2, 3 }, at = { Real(1.5), 1, 5 };
   const multivariate_normal_distribution f(mu, eigen_like<Real>{ { 4, 1, Real(0.5), 99, 3, Real(0.25), 99, 99, 2 } });
   CHECK_EQUAL(entropy(d), entropy(f));
   CHECK_EQUAL(logpdf(d, std::vector<Real>(at.begin(), at.end())), logpdf(f, at));
   CHECK_EQUAL(pdf(d, std::vector<Real>(at.begin(), at.end())), pdf(f, at));
   // From mpmath:
   const std::vector<Real> x = { Real(1.5), 1, 5 };
   CHECK_ULP_CLOSE(Real(-5.5699205178874664375L), logpdf(d, x), 8);
   CHECK_ULP_CLOSE(exp(Real(-5.5699205178874664375L)), pdf(d, x), 16);
   CHECK_ULP_CLOSE(Real(5.7849940472992311433L), entropy(d), 8);

   // One dimension is the normal distribution:
   Real v[] = { Real(2.25) };
   const multivariate_normal_distribution<Real> one({ Real(0.5) }, std::mdspan(v, 1, 1));
   const normal_distribution<Real> n(Real(0.5), Real(1.5));
   CHECK_ULP_CLOSE(pdf(n, Real(2)), pdf(one, { Real(2) }), 4);
   CHECK_ULP_CLOSE(entropy(n), entropy(one), 4);

   Real indefinite[] = { 1, 2, 2, 1 };
   CHECK_THROW(multivariate_normal_distribution<Real>({ 1, 2 }, std::mdspan(indefinite, 2, 2)), std::domain_error);
   CHECK_THROW(multivariate_normal_distribution<Real>({ 1, 2 }, std::mdspan(indefinite, 1, 1)), std::domain_error);
   CHECK_THROW(multivariate_normal_distribution<Real>({}, std::mdspan(indefinite, 0, 0)), std::domain_error);
   CHECK_THROW(logpdf(d, { Real(1), Real(2) }), std::domain_error);
   CHECK_THROW(pdf(one, { std::numeric_limits<Real>::quiet_NaN() }), std::domain_error);
   Real infinite[] = { std::numeric_limits<Real>::infinity() };
   CHECK_THROW(multivariate_normal_distribution<Real>({ 0 }, std::mdspan(infinite, 1, 1)), std::domain_error);
   CHECK_THROW(multivariate_normal_distribution<Real>({ std::numeric_limits<Real>::quiet_NaN() }, std::mdspan(v, 1, 1)), std::domain_error);
   // Under a policy that does not throw, the matrices of an invalid distribution are empty:
   using quiet = policies::policy<policies::domain_error<policies::ignore_error> >;
   const multivariate_normal_distribution<Real, quiet> invalid({ 1, 2 }, std::mdspan(indefinite, 1, 1));
   CHECK_EQUAL(std::size_t(0), invalid.covariance().size());
   CHECK_EQUAL(std::size_t(0), invalid.cholesky().size());
   CHECK_NAN(entropy(invalid));
   // Integer vectors make a distribution of double:
   const multivariate_normal_distribution promoted(std::array<int, 1>{ 1 }, std::mdspan(v, 1, 1));
   CHECK_EQUAL(Real(2.25), static_cast<Real>(promoted.covariance()[0, 0]));
   static_assert(std::is_same<decltype(promoted), const multivariate_normal_distribution<double> >::value, "integers promote to double");
}

int main()
{
   test_values<float>();
   test_values<double>();
   return boost::math::test::report_errors();
}

#else // The distribution needs std::mdspan (C++23).

int main()
{
   return 0;
}

#endif
