//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// The generic header (hurwitz_zeta.hpp). Writes the ulps heatmaps of the Hurwitz zeta function in double, with three slices, and
// in float with the first of them:
//   hurwitz_real:   zeta(s, a) for real s in [-10, 30] and real a in [0.01, 100] (a on a logarithmic axis);
//   hurwitz_a1:     |zeta(s, 1)| for s = x + i y, x in [-10, 30], y in [-30, 30];
//   hurwitz_a_cplx: |zeta(s, a)| with a = 0.3125 + 0.8125 i over the same rectangle of s.
// Near the zeros the relative error is unbounded, and the maps show it. The points where the function returns NaN (it refuses the
// points whose estimated error is above 1e-10, see hurwitz_zeta.hpp) are drawn in green by the heatmap and counted in its summary.
//
// The reference is the Euler-Maclaurin formula in 50 decimal digits (70 terms summed, the Bernoulli series to 1e-60), written below with
// the generic arithmetic of Boost.Multiprecision: it shares the formula with the header, and no arithmetic, no precision and no
// code with it (the values of a are exact binary fractions, so that the double and the reference are the same number). Compile with -DHZ_REF_CHECK to get a program that prints the reference at the points that it reads, to compare it
// with another evaluation of the function.
// Requires lodepng: link lodepng.cpp and put lodepng.h on the include path.

#define BOOST_MATH_USE_LODEPNG
#include <complex>
#include <iomanip>
#include <iostream>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/math/tools/ulps_heatmap.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

using boost::math::tools::ulps_heatmap;
using PreciseReal = boost::multiprecision::cpp_bin_float_50;
using PreciseComplex = boost::multiprecision::cpp_complex_50;
using CoarseReal = double;

// zeta(s, a) for Re a > 0 and s != 1 by the Euler-Maclaurin formula with 70 terms summed.
PreciseComplex hurwitz_reference(const PreciseComplex& s, const PreciseComplex& a)
{
   const int n = 70;
   PreciseComplex sum = 0;
   for (int k = 0; k < n; ++k)
   {
      sum += exp(-s * log(a + PreciseComplex(k)));
   }
   const PreciseComplex w = a + PreciseComplex(n);
   const PreciseComplex wms = exp(-s * log(w));
   sum += w * wms / (s - PreciseComplex(1)) + wms / PreciseComplex(2);
   PreciseComplex poch = s;
   PreciseComplex wodd = PreciseComplex(1) / w;
   const PreciseComplex winv2 = wodd * wodd;
   PreciseReal fact = 1;
   for (int j = 1; j < 150; ++j)
   {
      fact *= PreciseReal((2 * j - 1) * (2 * j));
      const PreciseComplex term = boost::math::bernoulli_b2n<PreciseReal>(j) / fact * poch * wms * wodd;
      sum += term;
      if (abs(term) < PreciseReal("1e-60") * abs(sum))
      {
         break;
      }
      poch *= (s + PreciseComplex(2 * j - 1)) * (s + PreciseComplex(2 * j));
      wodd *= winv2;
   }
   return sum;
}

template <class CR, class Fine, class Coarse>
void write_all(Fine precise, Coarse coarse, CR x0, CR x1, CR y0, CR y1, bool logx, const std::string& name, const std::string& title, const std::string& xl, const std::string& yl)
{
   auto h = ulps_heatmap<Fine, PreciseReal, CR>(precise, x0, x1, y0, y1, 400, 300, logx, false);
   h.add_fn(coarse);
   std::cout << name << "\n" << h.summary() << std::flush;
   h.x_label(xl).y_label(yl).title(title);
   h.log_scale(false).write_ulps(name + "_ulps.svg");
   h.log_scale(true).write_ulps(name + "_ulps_log.svg");
   h.log_scale(false).write_ulps_envelope(name + "_ulps_envelope.svg");
}

#ifdef HZ_REF_CHECK
#include <cstdio>
int main(int, char** argv)
{
   std::FILE* f = std::fopen(argv[1], "r");
   double sr, si, ar, ai;
   while (std::fscanf(f, "%lf %lf %lf %lf", &sr, &si, &ar, &ai) == 4)
   {
      const PreciseComplex z = hurwitz_reference(PreciseComplex(PreciseReal(sr), PreciseReal(si)), PreciseComplex(PreciseReal(ar), PreciseReal(ai)));
      std::cout << std::setprecision(50) << z.real() << " " << z.imag() << "\n";
   }
}
#else
int main()
{
   {
      auto precise = [](const PreciseReal& a, const PreciseReal& s) {
         return hurwitz_reference(PreciseComplex(s, 0), PreciseComplex(a, 0)).real();
      };
      auto coarse = [](CoarseReal a, CoarseReal s) { return boost::math::hurwitz_zeta(s, a, boost::math::policies::make_policy(boost::math::policies::evaluation_error<boost::math::policies::ignore_error>(), boost::math::policies::domain_error<boost::math::policies::ignore_error>(), boost::math::policies::pole_error<boost::math::policies::ignore_error>(), boost::math::policies::overflow_error<boost::math::policies::ignore_error>(), boost::math::policies::underflow_error<boost::math::policies::ignore_error>())); };
      write_all<double>(precise, coarse, 0.01, 100.0, -10.0, 30.0, true, "hurwitz_real", "zeta(s, a), real s and a, double: error in ulps", "a", "s");
   }
   {
      auto precise = [](const PreciseReal& x, const PreciseReal& y) {
         return abs(hurwitz_reference(PreciseComplex(x, y), PreciseComplex(1, 0)));
      };
      auto coarse = [](CoarseReal x, CoarseReal y) {
         const auto pol = boost::math::policies::make_policy(boost::math::policies::evaluation_error<boost::math::policies::ignore_error>(), boost::math::policies::domain_error<boost::math::policies::ignore_error>(), boost::math::policies::pole_error<boost::math::policies::ignore_error>(), boost::math::policies::overflow_error<boost::math::policies::ignore_error>(), boost::math::policies::underflow_error<boost::math::policies::ignore_error>());
         return std::abs(boost::math::hurwitz_zeta(std::complex<double>(x, y), std::complex<double>(1.0, 0.0), pol));
      };
      write_all<double>(precise, coarse, -10.0, 30.0, -30.0, 30.0, false, "hurwitz_a1", "|zeta(s, 1)|, s = x + i y, double: error in ulps", "Re s", "Im s");
   }
   {
      auto precise = [](const PreciseReal& x, const PreciseReal& y) {
         return abs(hurwitz_reference(PreciseComplex(x, y), PreciseComplex(PreciseReal("0.3125"), PreciseReal("0.8125"))));
      };
      auto coarse = [](CoarseReal x, CoarseReal y) {
         const auto pol = boost::math::policies::make_policy(boost::math::policies::evaluation_error<boost::math::policies::ignore_error>(), boost::math::policies::domain_error<boost::math::policies::ignore_error>(), boost::math::policies::pole_error<boost::math::policies::ignore_error>(), boost::math::policies::overflow_error<boost::math::policies::ignore_error>(), boost::math::policies::underflow_error<boost::math::policies::ignore_error>());
         return std::abs(boost::math::hurwitz_zeta(std::complex<double>(x, y), std::complex<double>(0.3125, 0.8125), pol));
      };
      write_all<double>(precise, coarse, -10.0, 30.0, -30.0, 30.0, false, "hurwitz_a_cplx", "|zeta(s, 0.3125 + 0.8125i)|, s = x + i y, double: error in ulps", "Re s", "Im s");
   }
   {
      auto precise = [](const PreciseReal& a, const PreciseReal& s) {
         return hurwitz_reference(PreciseComplex(s, 0), PreciseComplex(a, 0)).real();
      };
      auto coarse = [](float a, float s) { return boost::math::hurwitz_zeta(s, a, boost::math::policies::make_policy(boost::math::policies::evaluation_error<boost::math::policies::ignore_error>(), boost::math::policies::domain_error<boost::math::policies::ignore_error>(), boost::math::policies::pole_error<boost::math::policies::ignore_error>(), boost::math::policies::overflow_error<boost::math::policies::ignore_error>(), boost::math::policies::underflow_error<boost::math::policies::ignore_error>())); };
      write_all<float>(precise, coarse, 0.01f, 100.0f, -10.0f, 30.0f, true, "hurwitz_real_float", "zeta(s, a), real s and a, float: error in ulps", "a", "s");
   }
}
#endif
