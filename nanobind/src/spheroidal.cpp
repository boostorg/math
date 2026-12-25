// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#include <boost/math/special_functions/spheroidal.hpp>

#include "bindings.hpp"
#include "macros.hpp"

// A function of (n, m, c, x), and its derivative in x.
#define BMPY_SPHEROIDAL(fn, x, doc)                                                                                     \
   bmpy::def_vec<Int<unsigned>, Int<unsigned>, Real, Real>(                                                             \
       m, #fn, []<class T>(unsigned n, unsigned mm, T c, T x0) { return bm::fn(n, mm, c, x0); }, {"n", "m", "c", x},    \
       doc BMPY_URL("spheroidal"));                                                                                     \
   bmpy::def_vec<Int<unsigned>, Int<unsigned>, Real, Real>(                                                             \
       m, #fn "_prime", []<class T>(unsigned n, unsigned mm, T c, T x0) {                                               \
          return derivative<T>([&](T* d) { return bm::fn(n, mm, c, x0, d); });                                          \
       }, {"n", "m", "c", x}, "The derivative of " #fn " in " x "." BMPY_URL("spheroidal"))

#define BMPY_SPHEROIDAL_METHOD(fn, x, doc)                                                                              \
   bmpy::def_method_vec(cls, #fn, x, [](const W& w, double x0) { return w.fn(x0); }, doc);                              \
   bmpy::def_method_vec(cls, #fn "_prime", x, [](const W& w, double x0) {                                               \
      return bmpy::derivative<double>([&](double* d) { return w.fn(x0, d); });                                          \
   }, "The derivative of " #fn " in " x ".")

namespace {

template <class W>
void bind_wave(nanobind::module_& m, char const* name, char const* doc) {
   nanobind::class_<W> cls(m, name, doc);
   cls.def(nanobind::init<unsigned, unsigned, double>(), nanobind::arg("n"), nanobind::arg("m"), nanobind::arg("c"));
   cls.def_prop_ro("eigenvalue", &W::eigenvalue, "The eigenvalue λ_n^m.");
   BMPY_SPHEROIDAL_METHOD(angular, "eta", "The angular function Ps_n^m(η).");
   BMPY_SPHEROIDAL_METHOD(radial_1, "xi", "The radial function of the first kind.");
   BMPY_SPHEROIDAL_METHOD(radial_2, "xi", "The radial function of the second kind.");
}

}  // namespace

void bmpy::bind_spheroidal(nb::module_& m) {
   char const* doc = "The free functions of one (n, m, c), faster at many arguments: the eigenvalue and expansion "
                     "coefficients are computed once." BMPY_URL("spheroidal");
   bind_wave<bm::prolate_spheroidal<double>>(m, "prolate_spheroidal", doc);
   bind_wave<bm::oblate_spheroidal<double>>(m, "oblate_spheroidal", doc);
   bmpy::def_vec<Int<unsigned>, Int<unsigned>, Real>(
       m, "prolate_spheroidal_eigenvalue",
       []<class T>(unsigned n, unsigned mm, T c) { return bm::prolate_spheroidal_eigenvalue(n, mm, c); }, {"n", "m", "c"},
       "DLMF's eigenvalue λ_n^m(c²); scipy.special.pro_cv(m, n, c) is this plus c²." BMPY_URL("spheroidal"));
   bmpy::def_vec<Int<unsigned>, Int<unsigned>, Real>(
       m, "oblate_spheroidal_eigenvalue",
       []<class T>(unsigned n, unsigned mm, T c) { return bm::oblate_spheroidal_eigenvalue(n, mm, c); }, {"n", "m", "c"},
       "DLMF's eigenvalue λ_n^m(−c²); scipy.special.obl_cv(m, n, c) is this minus c²." BMPY_URL("spheroidal"));
   BMPY_SPHEROIDAL(prolate_spheroidal_angular, "eta", "Ps_n^m(η, c²), normalized as in DLMF 30.4.");
   BMPY_SPHEROIDAL(oblate_spheroidal_angular, "eta", "Ps_n^m(η, −c²), normalized as in DLMF 30.4.");
   BMPY_SPHEROIDAL(prolate_spheroidal_radial_1, "xi", "R_mn⁽¹⁾(c, ξ), ξ ≥ 1; as scipy.special.pro_rad1(m, n, c, ξ)[0].");
   BMPY_SPHEROIDAL(prolate_spheroidal_radial_2, "xi", "R_mn⁽²⁾(c, ξ), ξ > 1; as scipy.special.pro_rad2(m, n, c, ξ)[0].");
   BMPY_SPHEROIDAL(oblate_spheroidal_radial_1, "xi", "R_mn⁽¹⁾(−ic, iξ), ξ ≥ 0; as scipy.special.obl_rad1(m, n, c, ξ)[0].");
   BMPY_SPHEROIDAL(oblate_spheroidal_radial_2, "xi", "R_mn⁽²⁾(−ic, iξ), ξ ≥ 0; as scipy.special.obl_rad2(m, n, c, ξ)[0].");
}
