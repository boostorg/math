//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// stein_score(dist, x) = d/dx log pdf(dist, x), against a central difference of logpdf in cpp_bin_float_50.

#include "math_unit_test.hpp"
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/cauchy.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/exponential.hpp>
#include <boost/math/distributions/extreme_value.hpp>
#include <boost/math/distributions/gamma.hpp>
#include <boost/math/distributions/laplace.hpp>
#include <boost/math/distributions/logistic.hpp>
#include <boost/math/distributions/lognormal.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/pareto.hpp>
#include <boost/math/distributions/rayleigh.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/distributions/uniform.hpp>
#include <boost/math/distributions/weibull.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

using boost::multiprecision::cpp_bin_float_50;
using namespace boost::math;

// The step is 1e-15 relative, so the O(h^2) truncation error of the reference is about 1e-30.
// Every x has to be far enough from the ends of the support that x - h and x + h are inside it.
template <template <class, class> class Dist, class... Args>
void test_against_difference(std::size_t ulps, std::initializer_list<double> xs, Args... args)
{
    const Dist<double, policies::policy<>> dist(static_cast<double>(args)...);
    const Dist<cpp_bin_float_50, policies::policy<>> reference(static_cast<cpp_bin_float_50>(args)...);
    for (double x : xs)
    {
        const cpp_bin_float_50 X = x;
        const cpp_bin_float_50 h = (x == 0 ? cpp_bin_float_50(1) : cpp_bin_float_50(abs(X))) / 1000000000000000LL;
        const cpp_bin_float_50 expected = (logpdf(reference, cpp_bin_float_50(X + h)) - logpdf(reference, cpp_bin_float_50(X - h))) / (2 * h);
        if (abs(expected) < 1e-25)
        {
            // The score is exactly zero, and the reference is the rounding error of the difference.
            CHECK_EQUAL(0.0, stein_score(dist, x));
        }
        else
        {
            CHECK_ULP_CLOSE(expected, stein_score(dist, x), ulps);
        }
    }
}

void test_values()
{
    test_against_difference<normal_distribution>(2, {-30.0, -1.5, 0.25, 1.0, 7.0, 1e5}, 0.0, 1.0);
    test_against_difference<normal_distribution>(2, {-30.0, -1.5, 0.25, 1.0, 7.0}, 1.25, 0.125);
    test_against_difference<normal_distribution>(2, {-30.0, 0.25, 700.0}, -3.0, 100.0);

    test_against_difference<exponential_distribution>(1, {0.001, 1.0, 50.0}, 1.0);
    test_against_difference<exponential_distribution>(1, {0.001, 1.0, 50.0}, 0.3);
    test_against_difference<exponential_distribution>(1, {0.001, 1.0}, 17.0);

    test_against_difference<gamma_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 1.0, 2.0);
    test_against_difference<gamma_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 0.25, 1.0);
    test_against_difference<gamma_distribution>(4, {0.001, 0.5, 3.0, 400.0}, 7.5, 3.0);
    test_against_difference<gamma_distribution>(4, {1.0, 30.0, 400.0}, 100.0, 0.5);

    test_against_difference<beta_distribution>(4, {0.001, 0.25, 0.5, 0.75, 0.999}, 1.0, 1.0);
    test_against_difference<beta_distribution>(4, {0.001, 0.25, 0.5, 0.75, 0.999}, 0.5, 0.5);
    test_against_difference<beta_distribution>(4, {0.001, 0.25, 0.5, 0.75, 0.999}, 2.0, 5.0);
    test_against_difference<beta_distribution>(4, {0.001, 0.25, 0.5, 0.75, 0.999}, 1.0, 3.0);
    test_against_difference<beta_distribution>(4, {0.001, 0.25, 0.75, 0.999}, 40.0, 0.25);

    test_against_difference<students_t_distribution>(4, {-1e6, -3.0, -0.25, 0.5, 2.0, 100.0}, 1.0);
    test_against_difference<students_t_distribution>(4, {-1e6, -3.0, -0.25, 0.5, 2.0, 100.0}, 0.5);
    test_against_difference<students_t_distribution>(4, {-1e6, -3.0, -0.25, 0.5, 2.0, 100.0}, 12.0);
    test_against_difference<students_t_distribution>(4, {-3.0, -0.25, 0.5, 2.0, 100.0}, 1e6);

    test_against_difference<cauchy_distribution>(4, {-1e6, -3.0, -0.25, 0.5, 2.0, 100.0}, 0.0, 1.0);
    test_against_difference<cauchy_distribution>(4, {-1e6, -3.0, -0.25, 0.5, 2.0, 100.0}, 1.25, 0.125);
    test_against_difference<cauchy_distribution>(4, {-1e6, -3.0, -0.25, 0.5, 2.0, 100.0}, -7.0, 30.0);

    test_against_difference<logistic_distribution>(4, {-800.0, -3.0, -0.25, 0.5, 2.0, 100.0}, 0.0, 1.0);
    test_against_difference<logistic_distribution>(4, {-3.0, -0.25, 0.5, 2.0, 100.0}, 1.25, 0.125);
    test_against_difference<logistic_distribution>(4, {-800.0, -3.0, -0.25, 0.5, 2.0, 100.0}, -7.0, 30.0);

    test_against_difference<laplace_distribution>(1, {-800.0, -3.0, -0.25, 0.0, 0.5, 2.0, 100.0}, 0.0, 1.0);
    test_against_difference<laplace_distribution>(1, {-3.0, -0.25, 0.5, 1.25, 2.0, 100.0}, 1.25, 0.125);
    test_against_difference<laplace_distribution>(1, {-800.0, -7.0, -0.25, 0.5, 100.0}, -7.0, 30.0);

    test_against_difference<lognormal_distribution>(4, {1e-6, 0.25, 1.0, 3.0, 1e4}, 0.0, 1.0);
    // ln(3) - 1.25 cancels three bits:
    test_against_difference<lognormal_distribution>(16, {1e-6, 0.25, 1.0, 3.0, 1e4}, 1.25, 0.125);
    test_against_difference<lognormal_distribution>(4, {1e-6, 0.25, 1.0, 3.0, 1e4}, -2.0, 3.0);

    test_against_difference<chi_squared_distribution>(4, {0.001, 0.5, 3.0, 400.0}, 2.0);
    test_against_difference<chi_squared_distribution>(4, {0.001, 0.5, 3.0, 400.0}, 0.5);
    test_against_difference<chi_squared_distribution>(4, {0.001, 0.5, 3.0, 400.0}, 7.0);
    test_against_difference<chi_squared_distribution>(4, {1.0, 30.0, 400.0}, 100.0);

    test_against_difference<weibull_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 1.0, 2.0);
    test_against_difference<weibull_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 0.25, 1.0);
    test_against_difference<weibull_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 2.0, 3.0);
    test_against_difference<weibull_distribution>(4, {0.001, 0.25, 0.75}, 7.5, 0.5);

    test_against_difference<rayleigh_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 1.0);
    test_against_difference<rayleigh_distribution>(4, {0.001, 0.5, 3.0, 40.0}, 0.125);
    test_against_difference<rayleigh_distribution>(4, {0.001, 0.5, 3.0, 400.0}, 30.0);

    test_against_difference<extreme_value_distribution>(4, {-5.0, -0.25, 1e-3, 0.5, 2.0, 100.0}, 0.0, 1.0);
    test_against_difference<extreme_value_distribution>(4, {0.5, 1.0, 1.26, 2.0, 100.0}, 1.25, 0.125);
    test_against_difference<extreme_value_distribution>(4, {-100.0, -7.5, 0.5, 2.0, 1000.0}, -7.0, 30.0);

    test_against_difference<uniform_distribution>(0, {0.001, 0.5, 0.999}, 0.0, 1.0);
    test_against_difference<uniform_distribution>(0, {-2.9, 0.0, 6.9}, -3.0, 7.0);
}

void test_special_values()
{
    const double inf = std::numeric_limits<double>::infinity();
    // Finite values at the ends of the support, and at the kink of the Laplace density:
    CHECK_EQUAL(-0.5, stein_score(gamma_distribution<double>(1, 2), 0.0));
    CHECK_EQUAL(-0.25, stein_score(exponential_distribution<double>(0.25), 0.0));
    CHECK_EQUAL(-2.0, stein_score(beta_distribution<double>(1, 3), 0.0));
    CHECK_EQUAL(4.0, stein_score(beta_distribution<double>(5, 1), 1.0));
    CHECK_EQUAL(-0.5, stein_score(chi_squared_distribution<double>(2), 0.0));
    CHECK_EQUAL(-0.5, stein_score(weibull_distribution<double>(1, 2), 0.0));
    CHECK_EQUAL(0.0, stein_score(uniform_distribution<double>(-3, 7), -3.0));
    CHECK_EQUAL(0.0, stein_score(uniform_distribution<double>(-3, 7), 7.0));
    CHECK_EQUAL(0.0, stein_score(laplace_distribution<double>(1.25, 3), 1.25));
    CHECK_EQUAL(-3.0, stein_score(students_t_distribution<double>(inf), 3.0));
    // Neither x * x nor df * x overflows:
    CHECK_ULP_CLOSE(-4e-200, stein_score(students_t_distribution<double>(3), 1e200), 1);
    CHECK_ULP_CLOSE(-0.5, stein_score(students_t_distribution<double>(1e300), 0.5), 1);

    // Outside the support the density is zero and the score does not exist:
    CHECK_THROW(stein_score(normal_distribution<double>(), inf), std::domain_error);
    CHECK_THROW(stein_score(exponential_distribution<double>(), inf), std::domain_error);
    CHECK_THROW(stein_score(exponential_distribution<double>(), -1.0), std::domain_error);
    CHECK_THROW(stein_score(gamma_distribution<double>(2, 1), -1.0), std::domain_error);
    CHECK_THROW(stein_score(beta_distribution<double>(2, 2), 1.5), std::domain_error);
    CHECK_THROW(stein_score(students_t_distribution<double>(3), -inf), std::domain_error);
    CHECK_THROW(stein_score(cauchy_distribution<double>(), inf), std::domain_error);
    CHECK_THROW(stein_score(logistic_distribution<double>(), -inf), std::domain_error);
    CHECK_THROW(stein_score(laplace_distribution<double>(), inf), std::domain_error);
    CHECK_THROW(stein_score(lognormal_distribution<double>(), -1.0), std::domain_error);
    CHECK_THROW(stein_score(chi_squared_distribution<double>(3), inf), std::domain_error);
    CHECK_THROW(stein_score(weibull_distribution<double>(2, 1), -1.0), std::domain_error);
    CHECK_THROW(stein_score(rayleigh_distribution<double>(), inf), std::domain_error);
    CHECK_THROW(stein_score(extreme_value_distribution<double>(), inf), std::domain_error);
    CHECK_THROW(stein_score(uniform_distribution<double>(0, 1), 1.5), std::domain_error);
    CHECK_THROW(stein_score(normal_distribution<double>(), std::numeric_limits<double>::quiet_NaN()), std::domain_error);

    // Infinite at the end of the support:
    CHECK_THROW(stein_score(gamma_distribution<double>(2, 1), 0.0), std::overflow_error);
    CHECK_THROW(stein_score(gamma_distribution<double>(0.5, 1), 0.0), std::overflow_error);
    CHECK_THROW(stein_score(beta_distribution<double>(2, 1), 0.0), std::overflow_error);
    CHECK_THROW(stein_score(beta_distribution<double>(1, 0.5), 1.0), std::overflow_error);
    CHECK_THROW(stein_score(lognormal_distribution<double>(), 0.0), std::overflow_error);
    CHECK_THROW(stein_score(chi_squared_distribution<double>(3), 0.0), std::overflow_error);
    CHECK_THROW(stein_score(weibull_distribution<double>(0.5, 1), 0.0), std::overflow_error);
    CHECK_THROW(stein_score(rayleigh_distribution<double>(), 0.0), std::overflow_error);

    // The sign of the infinity, with errors ignored:
    using ignore = policies::policy<policies::overflow_error<policies::ignore_error>>;
    CHECK_EQUAL(inf, stein_score(gamma_distribution<double, ignore>(2, 1), 0.0));
    CHECK_EQUAL(-inf, stein_score(gamma_distribution<double, ignore>(0.5, 1), 0.0));
    CHECK_EQUAL(inf, stein_score(beta_distribution<double, ignore>(2, 3), 0.0));
    CHECK_EQUAL(-inf, stein_score(beta_distribution<double, ignore>(0.5, 3), 0.0));
    CHECK_EQUAL(-inf, stein_score(beta_distribution<double, ignore>(2, 3), 1.0));
    CHECK_EQUAL(inf, stein_score(beta_distribution<double, ignore>(2, 0.5), 1.0));
    CHECK_EQUAL(inf, stein_score(lognormal_distribution<double, ignore>(), 0.0));
    CHECK_EQUAL(inf, stein_score(chi_squared_distribution<double, ignore>(3), 0.0));
    CHECK_EQUAL(-inf, stein_score(chi_squared_distribution<double, ignore>(1), 0.0));
    CHECK_EQUAL(inf, stein_score(weibull_distribution<double, ignore>(2, 1), 0.0));
    CHECK_EQUAL(-inf, stein_score(weibull_distribution<double, ignore>(0.5, 1), 0.0));
    CHECK_EQUAL(inf, stein_score(rayleigh_distribution<double, ignore>(), 0.0));
}

template <class Real>
void test_other_types()
{
    CHECK_ULP_CLOSE(Real(-0.5f), stein_score(normal_distribution<Real>(1, 2), Real(3)), 1);
    CHECK_ULP_CLOSE(Real(-3), stein_score(exponential_distribution<Real>(3), Real(1)), 1);
    CHECK_ULP_CLOSE(Real(1), stein_score(gamma_distribution<Real>(4, 2), Real(2)), 1);
    CHECK_ULP_CLOSE(Real(-2), stein_score(beta_distribution<Real>(2, 3), Real(0.5f)), 1);
    CHECK_ULP_CLOSE(Real(-1), stein_score(students_t_distribution<Real>(5), Real(1)), 1);
    CHECK_ULP_CLOSE(Real(-0.5f), stein_score(cauchy_distribution<Real>(1, 2), Real(3)), 1);
    CHECK_EQUAL(Real(0), stein_score(logistic_distribution<Real>(1, 2), Real(1)));
    CHECK_ULP_CLOSE(Real(0.25f), stein_score(laplace_distribution<Real>(1, 4), Real(-3)), 1);
    CHECK_ULP_CLOSE(Real(-1), stein_score(lognormal_distribution<Real>(0, 2), Real(1)), 1);
    CHECK_ULP_CLOSE(Real(0.25f), stein_score(chi_squared_distribution<Real>(5), Real(2)), 1);
    CHECK_ULP_CLOSE(Real(-0.5f), stein_score(weibull_distribution<Real>(2, 2), Real(2)), 1);
    CHECK_ULP_CLOSE(Real(0.75f), stein_score(rayleigh_distribution<Real>(2), Real(1)), 1);
    CHECK_EQUAL(Real(0), stein_score(extreme_value_distribution<Real>(1, 2), Real(1)));
    CHECK_EQUAL(Real(0), stein_score(uniform_distribution<Real>(0, 2), Real(1)));
}

// There is no generic fallback: a distribution without its own stein_score has none.
template <class Dist, class = void>
struct has_stein_score : std::false_type {};
template <class Dist>
struct has_stein_score<Dist, decltype(void(stein_score(std::declval<const Dist&>(), std::declval<const typename Dist::value_type&>())))> : std::true_type {};

static_assert(has_stein_score<normal_distribution<double>>::value, "normal provides stein_score");
static_assert(!has_stein_score<pareto_distribution<double>>::value, "pareto does not provide stein_score");

int main()
{
    test_values();
    test_special_values();
    test_other_types<float>();
    test_other_types<double>();
    test_other_types<cpp_bin_float_50>();
    return boost::math::test::report_errors();
}
