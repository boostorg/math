//  Copyright Nick Thompson 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// logcdf for the distributions whose cdf is a regularised incomplete gamma or beta function, and the normal:
// these use lgamma_p/lgamma_q and libeta/libetac, so they stay finite and accurate deep in the tails, where
// log(cdf) underflows to -infinity. References: mpmath at 80 digits, printed to 40 for 128-bit long double, at
// the double values of the arguments, each tail computed directly and the larger one's log through log1p.

#include "math_unit_test.hpp"
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/binomial.hpp>
#include <boost/math/distributions/cauchy.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/extreme_value.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <boost/math/distributions/gamma.hpp>
#include <boost/math/distributions/inverse_chi_squared.hpp>
#include <boost/math/distributions/inverse_gamma.hpp>
#include <boost/math/distributions/laplace.hpp>
#include <boost/math/distributions/logistic.hpp>
#include <boost/math/distributions/negative_binomial.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/pareto.hpp>
#include <boost/math/distributions/poisson.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/distributions/weibull.hpp>
#include <cmath>

using namespace boost::math;

// Some references (log(1 - tiny)) are below the range of T, where long double is double.
template <class T>
void compare(T got, long double expected, long double condition = 1)
{
   if (std::abs(expected) < (std::numeric_limits<T>::min)())
   {
      CHECK_LE(std::abs(got), (std::numeric_limits<T>::min)());
   }
   else if (std::numeric_limits<T>::digits > std::numeric_limits<double>::digits && std::abs(expected) < std::numeric_limits<T>::epsilon())
   {
      // log(1 - P) = -P for a tiny tail P, so the error is that of gamma_p/ibeta deep in the tail, which in
      // 80 and 128-bit long double reaches ~1000 ulps.
      CHECK_ULP_CLOSE(static_cast<T>(expected), got, static_cast<unsigned>((std::max)(2048.0L, 4 * condition)));
   }
   else
   {
      // ibeta's own error is the limit at large parameters (82 ulps for beta(200, 300) at 0.01).
      CHECK_ULP_CLOSE(static_cast<T>(expected), got, static_cast<unsigned>((std::max)(128.0L, 4 * condition)));
   }
}

// One tail is log1p(-exp(L)) of the other's log L. Where exp(L) is tiny, that multiplies the error in L
// by |L|, so the tolerance follows that condition number:
template <class Dist, class T>
void check(Dist const& dist, T x, long double log_p, long double log_q)
{
   compare(logcdf(dist, x), log_p, std::fabs(log_p) < 0.5L ? std::fabs(log_q) : 1);
   compare(logcdf(complement(dist, x)), log_q, std::fabs(log_q) < 0.5L ? std::fabs(log_p) : 1);
}

template <class T>
void test_logcdf()
{
   check(gamma_distribution<T>(3, 2), T(1e-5), -38.4099811558181071937949822254812246044L, -2.083325520848958844599724448666888704154e-17L);
   check(gamma_distribution<T>(3, 2), T(5), -0.7848527198374080791887526789161297924804L, -0.6091496281277140941072272253454719338665L);
   check(gamma_distribution<T>(3, 2), T(2000), -2.543060483631175388867961841076222370909e-429L, -986.8756366239270061386403350088440606221L);
   check(chi_squared_distribution<T>(4), T(1e-200), -923.113478739298109571247753439954693873L, -1.249999999999999955250655997706899390637e-401L);
   check(chi_squared_distribution<T>(4), T(3), -0.8160504531201044357014920530998701328173L, -0.5837092681258449348164727882319889285499L);
   check(chi_squared_distribution<T>(4), T(3000), -5.428224956160711803218770091166157414999e-649L, -1492.686113168366538045818027026630735541L);
   check(poisson_distribution<T>(3), T(0), -3.0L, -0.05106918094270158653872374052225925040403L);
   check(poisson_distribution<T>(3), T(2), -0.8599338365037292291676975035850500324873L, -0.5502424967772210739746239648958146543321L);
   check(poisson_distribution<T>(3), T(300), -2.241714473901493972281266342976153989923e-475L, -1092.920678208931809905521913588722779425L);
   check(poisson_distribution<T>(1000), T(10), -946.0168196296327941947927036687836193172L, -1.412913085111672570692003173433196756301e-411L);
   check(inverse_gamma_distribution<T>(3, 2), T(0.001), -1985.490342261642280711390591284337689917L, -5.158227394204309104543078555545342025769e-863L);
   check(inverse_gamma_distribution<T>(3, 2), T(1), -0.3905620875658996253992406667738123604744L, -1.129101649750928642851458680739580923656L);
   check(inverse_gamma_distribution<T>(3, 2), T(1e200), -1.333333333333333454400844483291894024106e-600L, -1381.263373723975629392555020442155780733L);
   check(inverse_chi_squared_distribution<T>(4, 1), T(0.001), -1992.398597665416224978057585027971434536L, -5.155648281795474993741236214897568167919e-866L);
   check(inverse_chi_squared_distribution<T>(4, 1), T(0.5), -2.390562087565899625399240666773812360474L, -0.0960464646835615600303621221018613777488L);
   check(inverse_chi_squared_distribution<T>(4, 1), T(1e100), -1.999999999999999936388435560960329330067e-200L, -459.8238714182491915259868410349345007929L);
   check(beta_distribution<T>(2, 3), T(1e-200), -919.242277728390218642183579717199461896L, -5.999999999999999785203148788993117075057e-400L);
   check(beta_distribution<T>(2, 3), T(0.3), -1.054691101610181603246491925280495985446L, -0.4281709456438023306957306177940229395512L);
   check(beta_distribution<T>(2, 3), T(0.999999), -3.999997000345067637136471505133501476859e-18L, -40.06023806268694597164937815153169172127L);
   check(beta_distribution<T>(200, 300), T(0.01), -591.3421539316795129251336275659566742894L, -1.525336387634633744977167522063499563125e-257L);
   check(beta_distribution<T>(200, 300), T(0.4), -0.6883017062147303609057176958307249733836L, -0.6980162478923903525229536515796548666059L);
   check(beta_distribution<T>(200, 300), T(0.99), -2.754801960637096324366520479106238786735e-457L, -1051.268041941874049727730852801512754922L);
   check(binomial_distribution<T>(1000, 0.5), T(10), -639.2090519107084677186820095331484419643L, -2.483338791489635329496411692609225536818e-278L);
   check(binomial_distribution<T>(1000, 0.5), T(500), -0.6682350621326347656354844687758574554535L, -0.7186958030550969098247646442306168424813L);
   check(binomial_distribution<T>(1000, 0.5), T(990), -2.503319603882796982500653673088143766104e-280L, -643.8062083457074886731345211669864578298L);
   check(negative_binomial_distribution<T>(5, 0.5), T(3), -1.012577951326306538013447410200529629507L, -0.4514272436728001412729246055446626679721L);
   check(negative_binomial_distribution<T>(5, 0.5), T(2000), -1.830934139019977188922228120403794231405e-592L, -1362.525548757380464465430200340333535489L);
   check(fisher_f_distribution<T>(5, 7), T(1e-100), -574.1019093019765557361639405185045065192L, -4.684990774515470876061643685681347995374e-250L);
   check(fisher_f_distribution<T>(5, 7), T(1), -0.6564178625060657254346602263095448269658L, -0.7312771498375994711240725311825173468129L);
   check(fisher_f_distribution<T>(5, 7), T(1e100), -2.519700478313008342266150540721178897428e-349L, -802.6780574182750595910799873265228880996L);
   check(students_t_distribution<T>(5), T(-1e70), -803.6545263121025131443400282712354083919L, -9.490167245562357338012859910823596491189e-350L);
   check(students_t_distribution<T>(5), T(-1.5), -2.333540917368008583533202342985570491282L, -0.101979393788242724150847655148827902832L);
   check(students_t_distribution<T>(5), T(1e-9), -0.6931471798007319300604456897198997608536L, -0.6931471813191586893504235090284194356903L);
   check(students_t_distribution<T>(5), T(1e70), -9.490167245562357338012859910823596491189e-350L, -803.6545263121025131443400282712354083919L);
   check(students_t_distribution<T>(1e12), T(-40), -804.6084413729540376061252065587134160101L, -3.655895883611449397336474100007682207859e-350L);
   check(students_t_distribution<T>(1e12), T(40), -3.655895883611449397336474100007682207859e-350L, -804.6084413729540376061252065587134160101L);
   // |x| > sqrt(max) in double, where df / x^2 may underflow:
   check(students_t_distribution<T>(1), T(-1e200), -461.6617484846585369474748405007362614333L, -3.183098861837906811720139504195578159356e-201L);
   check(students_t_distribution<T>(2.5), T(-1e160), -921.3634587421731073387873653405855378588L, -7.193397190831722297482216141085036842542e-401L);
   check(students_t_distribution<T>(7), T(-1e155), -2493.42162960194500325806622545904493395L, -1.320520676354676868206420818690757852191e-1083L);
   check(students_t_distribution<T>(0.5), T(-1e300), -346.5250100798783758198490653831970251013L, -3.207009754142228919211973798954086743678e-151L);
   compare(logcdf(students_t_distribution<T>(1e300), T(-1e200)), -1.151292546497022901892142285621235491416e+302L);
   check(students_t_distribution<T>(1e300), T(-40), -804.6084420137537881666068329186099362001L, -3.655893540915029703748985802688283665054e-350L);
   // erfc is replaced by lgamma_q at |x| = 26.6 in double, and 106.6 in 80 and 128-bit long double:
   check(normal_distribution<T>(0, 1), T(-107), -5730.091854692475239023735140461900044998L, -2.836133751848002929004138231468209251659e-2489L);
   check(normal_distribution<T>(0, 1), T(-106), -5623.582466607167088709356783368771203194L, -5.118777173812741410833258528109200694525e-2443L);
   check(normal_distribution<T>(0, 1), T(-38.5), -745.695270290411081329610250352042399256L, -1.408182463170517461770099630245198387354e-324L);
   check(normal_distribution<T>(0, 1), T(-38), -726.5572160188201300965035175171332508453L, -2.885428360068784308350970481566904094662e-316L);
   check(normal_distribution<T>(0, 1), T(-27), -368.716142468656352574140103019270579194L, -7.389481006885018257517944005216002239903e-161L);
   check(normal_distribution<T>(0, 1), T(-26), -342.1785089299278316893200157637452212348L, -2.476063315503389285786930595570606815842e-149L);
   check(normal_distribution<T>(0, 1), T(-1), -1.841021645009263505770783073232529021548L, -0.1727537790234498895264831735208007300094L);
   check(normal_distribution<T>(0, 1), T(0), -0.6931471805599453094172321214581765680755L, -0.6931471805599453094172321214581765680755L);
   check(normal_distribution<T>(0, 1), T(10), -7.619853024160526065973372282679363267661e-24L, -53.23128515051247057834702735413120987892L);
   check(normal_distribution<T>(0, 1), T(100), -1.344179076744198305073080167135252846623e-2174L, -5005.52420869420508862630245733002553134L);
   check(normal_distribution<T>(5, 2), T(-200), -5258.673896490584616523039273318911506163L, -1.537958531053308376217165653920102191236e-2284L);
   check(normal_distribution<T>(5, 2), T(4.5), -0.9130617648111350551662139587607870202104L, -0.5129840754094304321281509323411794042759L);
   compare(logcdf(normal_distribution<T>(0, 1), T(-1e10)), -50000000000000000023.94478946314512958197L);
}

// At an infinite x, the log of the tail that vanishes is an exact -infinity, which goes to the overflow
// policy, and the log of the other tail is zero:
template <template <class, class> class Distribution, class T>
void test_infinite_x()
{
   using Dist = Distribution<T, boost::math::policies::policy<>>;
   using Quiet = Distribution<T, boost::math::policies::policy<boost::math::policies::overflow_error<boost::math::policies::ignore_error>>>;
   const T inf = std::numeric_limits<T>::infinity();
   CHECK_EQUAL(boost::math::logcdf(Dist(), inf), T(0));
   CHECK_EQUAL(boost::math::logcdf(boost::math::complement(Dist(), -inf)), T(0));
   CHECK_EQUAL(boost::math::logcdf(Quiet(), -inf), -inf);
   CHECK_EQUAL(boost::math::logcdf(boost::math::complement(Quiet(), inf)), -inf);
   CHECK_THROW(boost::math::logcdf(Dist(), -inf), std::overflow_error);
   CHECK_THROW(boost::math::logcdf(boost::math::complement(Dist(), inf)), std::overflow_error);
}

template <class T, class Arg>
void test_mixed_args_for()
{
   const normal_distribution<T> norm;
   compare(logcdf(norm, Arg(-40)), -804.6084420137537881666068329186099362001L);
   compare(logcdf(complement(norm, Arg(40))), -804.6084420137537881666068329186099362001L);
   compare(logcdf(norm, Arg(-200)), -20006.2172808981904020931021903081381725L);
   compare(logcdf(complement(norm, Arg(200))), -20006.2172808981904020931021903081381725L);
   compare(logpdf(norm, Arg(-40)), -800.9189385332046727417803297364056176399L);

   const laplace_distribution<T> lap;
   compare(logcdf(lap, Arg(-1000)), -1000.693147180559945309417232121458176568L);
   compare(logcdf(complement(lap, Arg(1000))), -1000.693147180559945309417232121458176568L);
   compare(logpdf(lap, Arg(-1000)), -1000.693147180559945309417232121458176568L);

   // cauchy_distribution has no logcdf or logpdf overload; verify generic fallback for both
   // same-type and mixed-type arguments without infinite recursion:
   const cauchy_distribution<T> cauchy;
   compare(logcdf(cauchy, Arg(-1)), -1.386294361119890618834464242916353136151L);
   compare(logcdf(complement(cauchy, Arg(-1))), -0.2876820724517809274392190059938274315035L);
   compare(logpdf(cauchy, Arg(-1)), -1.837877066409345483560659472811235279723L);
}

template <class T>
void test_mixed_args()
{
   test_mixed_args_for<T, int>();
   test_mixed_args_for<T, float>();
   test_mixed_args_for<T, double>();
   test_mixed_args_for<T, long double>();
}

void test_mixed_args_overflow()
{
   using ThrowPolicy = boost::math::policies::policy<boost::math::policies::overflow_error<boost::math::policies::throw_on_error>>;
   const float finf = std::numeric_limits<float>::infinity();
   const double dinf = std::numeric_limits<double>::infinity();

   // The normal distribution returns -infinity whatever the policy, also when a finite x overflows:
   const normal_distribution<double, ThrowPolicy> norm;
   CHECK_EQUAL(logcdf(norm, -finf), -dinf);
   CHECK_EQUAL(logcdf(complement(norm, finf)), -dinf);
   CHECK_EQUAL(logcdf(norm, -1e200), -dinf);
   CHECK_EQUAL(logcdf(complement(norm, 1e200)), -dinf);
   CHECK_EQUAL(logcdf(norm, finf), 0.0);
   CHECK_EQUAL(logcdf(complement(norm, -finf)), 0.0);

   CHECK_THROW(logcdf(laplace_distribution<double, ThrowPolicy>(), -finf), std::overflow_error);
   CHECK_THROW(logcdf(complement(laplace_distribution<double, ThrowPolicy>(), finf)), std::overflow_error);
}

int main()
{
   // Python decimal at 100 digits, using the exact float inputs.
   const pareto_distribution<float> pareto(1.0f, 0.1f);
   CHECK_EQUAL(logcdf(pareto, 1.0f), -(std::numeric_limits<float>::infinity)());
   CHECK_EQUAL(logcdf(pareto, 0.5f), -(std::numeric_limits<float>::infinity)());
   CHECK_ULP_CLOSE(-11.5128145312930245762f, logcdf(pareto, 1.000100016593933f), 2);
   CHECK_ULP_CLOSE(-18.2449702965367327377f, logcdf(pareto, 1.00000011920928955078125f), 2);
   CHECK_ULP_CLOSE(-17.5518231815418868047f, logcdf(pareto, 1.0000002384185791015625f), 2);
   // Python decimal at 160 digits for the subnormal shape.
   if (std::numeric_limits<float>::has_denorm == std::denorm_present)
      CHECK_ULP_CLOSE(-119.2213151159152350346f,
         logcdf(pareto_distribution<float>(1.0f, (std::numeric_limits<float>::denorm_min)()), 1.00000011920928955078125f), 2);
   const pareto_distribution<double> near(1.0, 0.1);
   CHECK_ULP_CLOSE(-38.3462384821112018403, logcdf(near, 1.0000000000000002220446049250313080847263336181640625), 2);
   CHECK_ULP_CLOSE(-2.7035551918624045205, logcdf(near, 1.9999999999999997779553950749686919152736663818359375), 3);
   CHECK_ULP_CLOSE(-2.7035551918624043658, logcdf(near, 2.0), 3);
   const pareto_distribution<double> middle(1.0, 2.0);
   CHECK_ULP_CLOSE(-0.6931471805599454867, logcdf(middle, 1.41421356237309492343001693370752036571502685546875), 3);
   CHECK_ULP_CLOSE(-0.6931471805599448587, logcdf(middle, 1.414213562373095367519226783770136535167694091796875), 3);
   CHECK_ULP_CLOSE(-0.00000100000050000033333358, logcdf(pareto_distribution<double>(1.0, 3.0), 100.0), 3);

   test_logcdf<double>();
   test_logcdf<long double>();
   test_infinite_x<boost::math::extreme_value_distribution, double>();
   test_infinite_x<boost::math::laplace_distribution, double>();
   test_infinite_x<boost::math::logistic_distribution, double>();
   // Mixed-argument forwarding regression tests:
   normal_distribution<double> d;
   compare(logcdf(d, -40), -804.6084420137537881666068329186099362001L);
   compare(logcdf(complement(d, 40)), -804.6084420137537881666068329186099362001L);
   test_mixed_args<float>();
   test_mixed_args<double>();
   test_mixed_args<long double>();
   test_mixed_args_overflow();
   // The Weibull pdf vanishes at 0 for shape > 1:
   CHECK_THROW(boost::math::logpdf(boost::math::weibull_distribution<double>(2), 0.0), std::overflow_error);
   return boost::math::test::report_errors();
}
