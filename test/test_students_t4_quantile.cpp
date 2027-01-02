// Copyright 2027 Boost.Math contributors
// Use, modification and distribution are subject to the
// Boost Software License, Version 1.0. (See accompanying file
// LICENSE_1_0.txt or copy at https://www.boost.org/LICENSE_1_0.txt)

#include <boost/math/distributions/students_t.hpp>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/tools/big_constant.hpp>
#include "math_unit_test.hpp"

template <class T>
void test_quantiles()
{
   using boost::math::quantile;
   using std::ldexp;
   const boost::math::students_t_distribution<T> t(4);
   const boost::math::beta_distribution<T> beta(T(0.5), 2);

   // mpmath 1.3.0, 100-digit inversion of F(t) = 1/2 + z(3-z^2)/4,
   // z = t/sqrt(4+t^2), and I_x(1/2,2) = sqrt(x)(3-x)/2.
   const T p = T(0.5) - ldexp(T(1), -24);
   const T expected = BOOST_MATH_BIG_CONSTANT(T, 113, -1.5894571940104250324241704129194694928796095078553e-7);
   CHECK_ULP_CLOSE(expected, quantile(t, p), 16);
   CHECK_ULP_CLOSE(-expected, quantile(t, T(1) - p), 16);
   if (std::numeric_limits<T>::digits > 40)
   {
      const T p40 = T(0.5) - ldexp(T(1), -40);
      const T expected40 = BOOST_MATH_BIG_CONSTANT(T, 113, -2.4253192047278086344401071387807783753639707654044e-12);
      const T beta40 = BOOST_MATH_BIG_CONSTANT(T, 113, 3.6763582780134563327618173102405141259413350271843e-25);
      CHECK_ULP_CLOSE(expected40, quantile(t, p40), 16);
      CHECK_ULP_CLOSE(beta40, quantile(beta, ldexp(T(1), -40)), 16);
   }
}

int main()
{
   test_quantiles<float>();
   test_quantiles<double>();
   test_quantiles<long double>();
   return boost::math::test::report_errors();
}
