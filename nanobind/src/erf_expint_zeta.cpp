// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt

#include <boost/math/special_functions/erf.hpp>
#include <boost/math/special_functions/expint.hpp>
#include <boost/math/special_functions/fresnel.hpp>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/special_functions/owens_t.hpp>
#include <boost/math/special_functions/lambert_w.hpp>

#include <nanobind/stl/complex.h>

#include <complex>

#include "bindings.hpp"
#include "macros.hpp"

void bmpy::bind_erf_expint_zeta(nb::module_& m) {
   BMPY_R1(erf, "z", "The error function erf(z) = (2/√π) ∫₀^z e^(−t²) dt." BMPY_URL("sf_erf/error_function"));
   BMPY_R1(erfc, "z", "The complementary error function erfc(z) = 1 − erf(z), computed directly."
      BMPY_URL("sf_erf/error_function"));
   BMPY_R1(erf_inv, "p", "The z with erf(z) = p, for p in [−1, 1]." BMPY_URL("sf_erf/error_inv"));
   BMPY_R1(erfc_inv, "q", "The z with erfc(z) = q, for q in [0, 2]." BMPY_URL("sf_erf/error_inv"));
   BMPY_R1(fresnel_c, "x", "The Fresnel integral C(x) = ∫₀^x cos(πt²/2) dt; as scipy.special.fresnel(x)[1]." BMPY_URL("fresnel"));
   BMPY_R1(fresnel_s, "x", "The Fresnel integral S(x) = ∫₀^x sin(πt²/2) dt; as scipy.special.fresnel(x)[0]." BMPY_URL("fresnel"));
   BMPY_R1(fresnel_cis, "x", "C(x) + i S(x) = ∫₀^x e^(iπt²/2) dt, complex." BMPY_URL("fresnel"));
   BMPY_R1(expint, "z", "The exponential integral Ei(z); as scipy.special.expi(z)." BMPY_URL("expint/expint_i"));
   BMPY_I1R1(expint, unsigned, "n", "z", "The exponential integral Eₙ(z) = ∫₁^∞ e^(−zt)/tⁿ dt; as scipy.special.expn(n, z)."
      BMPY_URL("expint/expint_n"));
   BMPY_R1(zeta, "s", "The Riemann zeta function ζ(s) = Σ_{k≥1} k^(−s), continued to s ≠ 1." BMPY_URL("zetas/zeta"));
   // the complex overload comes first: the vectorized one takes any object and rejects complex numbers
   using C = std::complex<double>;
   m.def("hurwitz_zeta", [](nb::handle s, nb::handle a) {
      if (!PyComplex_Check(s.ptr()) && !PyComplex_Check(a.ptr()))
         throw nb::next_overload();
      return bm::hurwitz_zeta(nb::cast<C>(s), nb::cast<C>(a));
   }, nb::arg("s"), nb::arg("a"), nb::sig("def hurwitz_zeta(s: complex, a: complex, /) -> complex"));
   BMPY_R2(hurwitz_zeta, "s", "a", "The Hurwitz zeta function ζ(s, a) = Σ_{k≥0} (a + k)^(−s), continued to s ≠ 1, for a > 0;\n"
      "as scipy.special.zeta(s, a). Complex s and a, with Re a > 0, give a complex result." BMPY_URL("hurwitz_zeta"));
   m.def("hurwitz_zeta_1p", [](C eps, C a) { return bm::hurwitz_zeta_1p(eps, a); }, nb::arg("eps"), nb::arg("a"),
      "ζ(1 + eps, a), complex, with the offset eps from the pole given exactly." BMPY_URL("hurwitz_zeta"));
   BMPY_R2(owens_t, "h", "a", "Owen's T function T(h, a) = (1/2π) ∫₀^a e^(−h²(1+x²)/2)/(1 + x²) dx." BMPY_URL("owens_t"));
   BMPY_R1(lambert_w0, "z", "The principal branch W₀ of the Lambert W function, W(z) e^W(z) = z, for z >= −1/e; W₀ >= −1."
      BMPY_URL("lambert_w"));
   BMPY_R1(lambert_wm1, "z", "The branch W₋₁ of the Lambert W function, for −1/e <= z < 0; W₋₁ <= −1." BMPY_URL("lambert_w"));
   BMPY_R1(lambert_w0_prime, "z", "W₀′(z) = W₀(z)/(z (1 + W₀(z)))." BMPY_URL("lambert_w"));
   BMPY_R1(lambert_wm1_prime, "z", "W₋₁′(z) = W₋₁(z)/(z (1 + W₋₁(z)))." BMPY_URL("lambert_w"));
}
