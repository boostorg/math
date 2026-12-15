//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <boost/math/distributions/dirichlet.hpp>
#include <boost/math/distributions/beta.hpp>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

using namespace boost::math;

template <class Real>
static void test_values()
{
   using std::exp;
   using std::log;
   const dirichlet_distribution<Real> d({ Real(0.5), 2, Real(3.25), 40 });
   const std::vector<Real> x = { Real(0.0625), Real(0.125), Real(0.0625), Real(0.75) };
   // From mpmath. The normalising constant is a difference of lgammas about 70 times the result.
   CHECK_ULP_CLOSE(Real(1.8791888073284280125L), logpdf(d, x), 128);
   CHECK_ULP_CLOSE(exp(Real(1.8791888073284280125L)), pdf(d, x), 256);
   CHECK_ULP_CLOSE(Real(-7.9394869305034838169L), entropy(d), 128);
   CHECK_ULP_CLOSE(Real(2) / Real(45.75), mean(d)[1], 2);
   CHECK_ULP_CLOSE(Real(2) * Real(43.75) / (Real(45.75) * Real(45.75) * Real(46.75)), variance(d)[1], 4);
   CHECK_EQUAL(std::size_t(4), d.concentration().size());

   // Two concentrations make a beta distribution; all ones make the uniform density (n - 1)!.
   const dirichlet_distribution<Real> two({ Real(2.5), Real(0.75) });
   const beta_distribution<Real> b(Real(2.5), Real(0.75));
   CHECK_ULP_CLOSE(log(pdf(b, Real(0.25))), logpdf(two, { Real(0.25), Real(0.75) }), 16);
   CHECK_ULP_CLOSE(Real(6), pdf(dirichlet_distribution<Real>({ 1, 1, 1, 1 }), { Real(0.5), Real(0.5), Real(0), Real(0) }), 4);
   // Any vector with size() and operator[]:
   const std::array<Real, 2> a = { Real(2.5), Real(0.75) }, at = { Real(0.25), Real(0.75) };
   const dirichlet_distribution<Real> same(a);
   CHECK_EQUAL(logpdf(two, { Real(0.25), Real(0.75) }), logpdf(same, at));
   CHECK_EQUAL(pdf(two, { Real(0.25), Real(0.75) }), pdf(same, at));
#ifdef __cpp_deduction_guides
   // Integer concentrations make a distribution of double:
   const dirichlet_distribution uniform(std::vector<int>{ 1, 1 });
   CHECK_EQUAL(0.5, mean(uniform)[0]);
#endif
   // Zero and infinite densities on the boundary:
   CHECK_EQUAL(Real(0), pdf(d, { Real(0.25), Real(0), Real(0.25), Real(0.5) }));
   CHECK_THROW(pdf(d, { Real(0), Real(0.25), Real(0.25), Real(0.5) }), std::overflow_error);

   // Under a policy that does not throw, an invalid distribution has no concentrations and its properties are NaN:
   using quiet = policies::policy<policies::domain_error<policies::ignore_error> >;
   const dirichlet_distribution<Real, quiet> invalid({ Real(1), Real(-1) });
   CHECK_EQUAL(std::size_t(0), invalid.concentration().size());
   CHECK_NAN(entropy(invalid));
   CHECK_NAN(logpdf(invalid, std::vector<Real>{ Real(0.5), Real(0.5) }));

   CHECK_THROW(dirichlet_distribution<Real>(std::vector<Real>{ Real(1) }), std::domain_error);
   CHECK_THROW(dirichlet_distribution<Real>({ Real(1), Real(0) }), std::domain_error);
   CHECK_THROW(logpdf(d, { Real(0.5), Real(0.5) }), std::domain_error);
   CHECK_THROW(logpdf(d, { Real(0.5), Real(0.5), Real(0.5), Real(0.5) }), std::domain_error);
   CHECK_THROW(logpdf(d, { Real(1.5), Real(-0.5), Real(0), Real(0) }), std::domain_error);
}

int main()
{
   test_values<float>();
   test_values<double>();
   return boost::math::test::report_errors();
}
