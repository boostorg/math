// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// tools::polynomial_roots<double> by either polish, coefficients in increasing degree (a_0 first). Also the global
// Aberth iteration it falls back to, for comparison (polynomial_roots then polishes the iteration's roots;
// polynomial_roots_aberth returns them as they are).

#include "bindings.hpp"

#include <boost/math/tools/polynomial_roots.hpp>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <complex>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace bmpy {

namespace {

using C = std::complex<double>;

nb::ndarray<nb::numpy, C, nb::ndim<1>> to_array(std::vector<C>&& roots)
{
   auto* data = new std::vector<C>(std::move(roots));
   nb::capsule owner(data, [](void* p) noexcept { delete static_cast<std::vector<C>*>(p); });
   return nb::ndarray<nb::numpy, C, nb::ndim<1>>(data->data(), {data->size()}, owner);
}

namespace prd = boost::math::tools::polynomial_roots_detail;

using solver = std::vector<C> (*)(std::vector<double> const&);

template <class Polish>
std::vector<C> piecewise(std::vector<double> const& a)
{
   return boost::math::tools::polynomial_roots<Polish>(a);
}

// The Aberth iteration as polynomial_roots<Polish> falls back to it: on the coefficients without their exact leading
// and trailing zeros, with the Newton corrections and the stopping test evaluated as Polish chooses, and the roots at
// zero appended.
template <class Polish>
std::vector<C> aberth(std::vector<double> const& a)
{
   std::size_t zero_roots = 0;
   auto trimmed = prd::prepare_coefficients(a.begin(), a.end(), zero_roots, "polynomial_roots_aberth");
   prd::reversible_polynomial<double> const p(trimmed.first, trimmed.second);
   auto roots = prd::aberth_iteration(std::vector<C>(trimmed.first, trimmed.second),
                                      std::numeric_limits<double>::infinity(), prd::polish_tests<Polish>(p));
   roots.insert(roots.end(), zero_roots, C(0, 0));
   return roots;
}

// The solver for the polish named, given its instantiations for each; name is the Python function's, for the error.
solver select_polish(std::string const& polish, char const* name, solver compensated, solver plain)
{
   if (polish == "compensated")
      return compensated;
   if (polish == "plain")
      return plain;
   throw nb::value_error((std::string(name) + ": polish must be 'compensated' or 'plain'").c_str());
}

}  // namespace

void bind_polynomial_roots(nb::module_& m)
{
   namespace bm = boost::math;
   m.def("polynomial_roots", [](std::vector<double> a, std::string const& polish) {
      solver solve = select_polish(polish, "polynomial_roots", &piecewise<bm::tools::compensated_polish>,
                                   &piecewise<bm::tools::plain_polish>);
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = solve(a);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"), nb::arg("polish") = "compensated",
      "The n complex roots of a_0 + a_1 x + ... + a_n x^n, given the coefficients in increasing order (the reverse of "
      "numpy.roots). polish is 'compensated' (the default) or 'plain', and evaluates the polynomial while the roots "
      "are polished, accepted and merged, and in the Aberth fallback, by the compensated Horner scheme or by Horner's "
      "scheme: the compensated scheme finds ill-conditioned roots about as accurately as double allows."
      BMPY_URL("polynomial_roots"));
   m.def("polynomial_roots_aberth", [](std::vector<double> a, std::string const& polish) {
      if (a.empty())
         throw nb::value_error("polynomial_roots_aberth: no coefficients");
      solver solve = select_polish(polish, "polynomial_roots_aberth", &aberth<bm::tools::compensated_polish>,
                                   &aberth<bm::tools::plain_polish>);
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = solve(a);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"), nb::arg("polish") = "compensated",
      "The roots by the Aberth-Ehrlich iteration alone, the fallback of polynomial_roots, for comparison; "
      "coefficients in increasing order. polish is 'compensated' (the default, as in polynomial_roots) or 'plain', "
      "and evaluates the polynomial for the Newton corrections and the stopping test by the compensated Horner scheme "
      "or by Horner's scheme. Unlike polynomial_roots, the roots are not polished afterwards."
      BMPY_URL("polynomial_roots"));
   m.def("polynomial_roots_companion_matrix", [](std::vector<double> a) {
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = bm::tools::polynomial_roots_companion_matrix(a);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"),
      "The roots as the eigenvalues of the companion matrix, by the QR algorithm of Aurentz, Mach, Vandebril and "
      "Watkins; coefficients in increasing order." BMPY_URL("polynomial_roots"));
}

}  // namespace bmpy
