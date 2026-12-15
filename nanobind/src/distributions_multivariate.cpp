// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// The multivariate distributions, whose variates are 1-D arrays, and the Kullback-Leibler divergence of two
// distributions of one family. Bound after the classes the divergence takes.

#include <boost/math/distributions/kullback_leibler_divergence.hpp>

#include <nanobind/stl/vector.h>

#include <string>
#include <span>
#include <vector>

#include "bindings.hpp"
#include "distributions.hpp"

namespace bm = boost::math;
namespace nb = nanobind;
using nb::arg;
using bmpy::array_to_vector;
using bmpy::call_scalar;
using bmpy::vector_to_array;
using pol = bmpy::dist_policy;

namespace {

constexpr char const* kl_name = "kullback_leibler_divergence";

template <template <class, class> class... D>
void def_kl(nb::module_& m, char const* doc) {
   (m.def(kl_name, [](const D<double, pol>& p, const D<double, pol>& q) {
      return call_scalar(kl_name, [&] { return bm::kullback_leibler_divergence(p, q); });
   }, arg("p"), arg("q"), doc), ...);
}

// pdf and logpdf at one point, a 1-D array.
template <class D>
void def_densities(nb::class_<D>& c) {
   c.def("pdf", [](const D& d, nb::handle x) {
      return call_scalar("pdf", [&, v = array_to_vector(x)] { return pdf(d, v); });
   }, arg("x"), "The probability density at the point x, a 1-D array.");
   c.def("logpdf", [](const D& d, nb::handle x) {
      return call_scalar("logpdf", [&, v = array_to_vector(x)] { return logpdf(d, v); });
   }, arg("x"), "The logarithm of the probability density at the point x, a 1-D array.");
   c.def("entropy", [](const D& d) { return entropy(d); }, "The differential entropy, in nats.");
}

}  // namespace

// One distribution, not a batch of them: array_to_vector would flatten a matrix.
static std::vector<double> one_dimensional(nb::handle x) {
   if (nb::cast<int>(bmpy::numpy().attr("ndim")(x)) != 1)
      throw nb::value_error("categorical_distribution: the weights must be 1-D");
   return array_to_vector(x);
}

// The C++ distribution is a view; this owns what it views. Moving the vector keeps its storage, copying would not.
struct categorical {
   using view = bm::categorical_distribution<double, pol>;
   std::vector<double> weights;
   view dist;
   explicit categorical(std::vector<double> v) : weights(std::move(v)), dist(std::span<const double>(weights)) {}
   categorical(categorical&&) = default;
   categorical(const categorical&) = delete;
};

void bmpy::bind_distributions_multivariate(nb::module_& m) {
   {
      using D = bm::dirichlet_distribution<double, pol>;
      nb::class_<D> c(m, "dirichlet_distribution",
                     "Dirichlet distribution on the simplex: pdf proportional to prod_i x[i]^(concentration[i] - 1)." BMPY_DIST_URL("dirichlet_dist"));
      c.def(bmpy::init<const std::vector<double>&>(), arg("concentration"));
      def_densities(c);
      c.def("mean", [](const D& d) { return vector_to_array(mean(d)); });
      c.def("variance", [](const D& d) { return vector_to_array(variance(d)); });
      bmpy::add_dist_params(c, {BMPY_PARAM("concentration", concentration)});
   }
   def_kl<bm::bernoulli_distribution, bm::beta_distribution, bm::binomial_distribution, bm::cauchy_distribution,
          bm::chi_squared_distribution, bm::continuous_bernoulli_distribution, bm::dirichlet_distribution,
          bm::exponential_distribution, bm::extreme_value_distribution, bm::gamma_distribution, bm::geometric_distribution,
          bm::inverse_gamma_distribution, bm::laplace_distribution, bm::lognormal_distribution,
          bm::normal_distribution, bm::pareto_distribution, bm::poisson_distribution, bm::rayleigh_distribution,
          bm::uniform_distribution>(m,
      "The Kullback-Leibler divergence KL(p || q) of two distributions of one family, in nats, from its closed form. "
      "An infinite divergence is an overflow error." BMPY_URL("dist_ref/kl_divergence"));
   {
      using D = categorical;
      nb::class_<D> c(m, "categorical_distribution",
                     "Categorical distribution of k = 0, ..., n - 1 with probabilities proportional to the weights, a 1-D array; "
                     "for logits, the weights are softmax(logits)." BMPY_DIST_URL("categorical_dist"));
      c.def("__init__", [](D* self, nb::handle weights) { new (self) D(one_dimensional(weights)); }, arg("weights"));
      def_method_vec(c, "pdf", "k", [](const D& d, double k) { return pdf(d.dist, k); });
      def_method_vec(c, "logpdf", "k", [](const D& d, double k) { return logpdf(d.dist, k); });
      def_method_vec(c, "cdf", "k", [](const D& d, double k) { return cdf(d.dist, k); });
      def_method_vec(c, "cdf_complement", "k", [](const D& d, double k) { return cdf(bm::complement(d.dist, k)); });
      def_method_vec(c, "quantile", "p", [](const D& d, double p) { return quantile(d.dist, p); });
      def_method_vec(c, "quantile_complement", "q", [](const D& d, double q) { return quantile(bm::complement(d.dist, q)); });
      c.def("mean", [](const D& d) { return mean(d.dist); });
      c.def("variance", [](const D& d) { return variance(d.dist); });
      c.def("mode", [](const D& d) { return mode(d.dist); });
      c.def("entropy", [](const D& d) { return entropy(d.dist); }, "The entropy, in nats.");
      c.def_prop_ro("weights", [](const D& d) { return d.weights; }, "The weights, as given.");
      c.def("__repr__", [](const D& d) { return "categorical_distribution(" + nb::cast<std::string>(nb::repr(nb::cast(d.weights))) + ")"; });
      m.def(kl_name, [](const D& p, const D& q) {
         return call_scalar(kl_name, [&] { return bm::kullback_leibler_divergence(p.dist, q.dist); });
      }, arg("p"), arg("q"));
   }
}
