//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <boost/math/special_functions/softmax.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

using boost::math::softmax;

template <class Real>
void test()
{
   const Real inf = std::numeric_limits<Real>::infinity();
   // mpmath: exp(x) / sum(exp(x)) for x = (1, 2, 3.5, -1), and for x / 0.25.
   const std::vector<Real> x = { 1, 2, Real(3.5), -1 };
   const Real expected[] = { Real(0.062359258768241491506), Real(0.16951003994588623049), Real(0.75969129333804709225), Real(0.008439407947825185747) };
   const Real sharp[] = { Real(0.000045285621276449866994), Real(0.002472511144795758764), Real(0.99748218804229427177), Real(1.5191633519595774946e-8) };
   std::vector<Real> p(4), q(4);
   CHECK_EQUAL(true, softmax(x.begin(), x.end(), p.begin()) == p.end());
   softmax(x.begin(), x.end(), q.begin(), Real(0.25));
   Real sum = 0;
   for (std::size_t k = 0; k < 4; ++k)
   {
      CHECK_ULP_CLOSE(expected[k], p[k], 4);
      CHECK_ULP_CLOSE(sharp[k], q[k], 8);
      sum += p[k];
   }
   CHECK_ULP_CLOSE(Real(1), sum, 2);
   // An integer temperature:
   softmax(x.begin(), x.end(), q.begin(), 1);
   CHECK_EQUAL(p[1], q[1]);
   softmax(x.begin(), x.end(), q.begin(), Real(0.25));
   // As a new container:
   const std::vector<Real> r1 = softmax(x), r2 = softmax(x, Real(0.25)), r3 = softmax(x, 1);
   CHECK_EQUAL(p[2], r1[2]);
   CHECK_EQUAL(q[2], r2[2]);
   CHECK_EQUAL(p[0], r3[0]);
   CHECK_THROW(softmax(x, Real(-1)), std::domain_error);
   // In place, and no overflow:
   std::vector<Real> big = { 10000, 10000, -10000 };
   softmax(big.begin(), big.end(), big.begin());
   CHECK_EQUAL(Real(0.5), big[0]);
   CHECK_EQUAL(Real(0.5), big[1]);
   CHECK_EQUAL(Real(0), big[2]);
   // Shifting the logits changes nothing; a high temperature flattens.
   const std::vector<Real> shifted = { 101, 102, Real(103.5), 99 };
   softmax(shifted.begin(), shifted.end(), q.begin());
   for (std::size_t k = 0; k < 4; ++k)
      CHECK_ULP_CLOSE(p[k], q[k], 2);
   softmax(x.begin(), x.end(), q.begin(), Real(1e30f));
   CHECK_ULP_CLOSE(Real(0.25), q[3], 2);
   // Temperature zero: the largest, ties shared.
   const std::vector<Real> tied = { 2, -1, 2, 0 };
   softmax(tied.begin(), tied.end(), q.begin(), Real(0));
   CHECK_EQUAL(Real(0.5), q[0]);
   CHECK_EQUAL(Real(0), q[1]);
   CHECK_EQUAL(Real(0.5), q[2]);
   // Infinite logits:
   const std::vector<Real> holed = { 0, -inf, 0 }, certain = { 0, inf, 5 }, twice = { inf, 0, inf }, none = { -inf, -inf }, empty, nan = { 0, std::numeric_limits<Real>::quiet_NaN() };
   std::vector<Real> r(3);
   softmax(holed.begin(), holed.end(), r.begin());
   CHECK_EQUAL(Real(0.5), r[0]);
   CHECK_EQUAL(Real(0), r[1]);
   softmax(certain.begin(), certain.end(), r.begin());
   CHECK_EQUAL(Real(0), r[0]);
   CHECK_EQUAL(Real(1), r[1]);
   CHECK_EQUAL(Real(0), r[2]);
   CHECK_THROW(softmax(twice.begin(), twice.end(), r.begin()), std::domain_error);
   CHECK_THROW(softmax(none.begin(), none.end(), r.begin()), std::domain_error);
   CHECK_THROW(softmax(empty.begin(), empty.end(), r.begin()), std::domain_error);
   CHECK_THROW(softmax(nan.begin(), nan.end(), r.begin()), std::domain_error);
   CHECK_THROW(softmax(x.begin(), x.end(), p.begin(), Real(-1)), std::domain_error);
   CHECK_THROW(softmax(x.begin(), x.end(), p.begin(), inf), std::domain_error);
   using quiet = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error> >;
   softmax(twice.begin(), twice.end(), r.begin(), Real(1), quiet());
   CHECK_NAN(r[0]);
   CHECK_NAN(r[2]);
}

int main()
{
   test<float>();
   test<double>();
   return boost::math::test::report_errors();
}
