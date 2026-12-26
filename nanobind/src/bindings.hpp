// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#ifndef BOOST_MATH_NANOBIND_BINDINGS_HPP
#define BOOST_MATH_NANOBIND_BINDINGS_HPP

#include "vectorize.hpp"

namespace bmpy {

void bind_errors(nb::module_& m);
void bind_gamma(nb::module_& m);
void bind_beta(nb::module_& m);
void bind_erf_expint_zeta(nb::module_& m);
void bind_elementary(nb::module_& m);
void bind_bessel(nb::module_& m);
void bind_elliptic(nb::module_& m);
void bind_jacobi_theta(nb::module_& m);
void bind_spheroidal(nb::module_& m);
void bind_polynomials(nb::module_& m);
void bind_hypergeometric(nb::module_& m);
void bind_distributions_continuous(nb::module_& m);
void bind_distributions_heavy(nb::module_& m);
void bind_distributions_discrete(nb::module_& m);
void bind_distributions_noncentral(nb::module_& m);
void bind_distributions_multivariate(nb::module_& m);
void bind_fft(nb::module_& m);
void bind_quadrature(nb::module_& m);
void bind_optimization(nb::module_& m);
void bind_polynomial_roots(nb::module_& m);
void bind_roots(nb::module_& m);
void bind_statistics(nb::module_& m);
void bind_interpolators(nb::module_& m);
void bind_special_extras(nb::module_& m);
void bind_daubechies(nb::module_& m);
void bind_constants(nb::module_& m);
void bind_differentiation(nb::module_& m);
void bind_expansions(nb::module_& m);
void bind_filters(nb::module_& m);
void bind_naive_monte_carlo(nb::module_& m);
// Only with Boost.Multiprecision and zlib; see CMakeLists.txt.
void bind_ulps(nb::module_& m);

}  // namespace bmpy

#endif
