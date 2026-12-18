//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/distributions/inverse_transform_sampler.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/distributions/inverse_transform_sampler.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

// A distribution of its own, as the header includes none: uniform on [0, 1].
struct unit_uniform
{
   using value_type = double;
};
inline double pdf(const unit_uniform&, double) { return 1; }
inline double cdf(const unit_uniform&, double x) { return x; }
inline double quantile(const unit_uniform&, double p) { return p; }
inline double cdf(const boost::math::complemented2_type<unit_uniform, double>& c) { return 1 - c.param; }
inline double quantile(const boost::math::complemented2_type<unit_uniform, double>& c) { return 1 - c.param; }

struct counter
{
   using result_type = std::uint64_t;
   static constexpr result_type min() { return 0; }
   static constexpr result_type max() { return ~result_type(0); }
   result_type state = 0;
   result_type operator()() { return state += 0x9E3779B97F4A7C15u; }
};

void compile_and_link_test()
{
   const boost::math::inverse_transform_sampler<unit_uniform> sampler{ unit_uniform() };
   counter g;
   check_result<double>(sampler(g));
}
