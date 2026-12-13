//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header
// #includes all the files that it needs to.
//
#include <boost/math/interpolators/padua.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   using boost::math::interpolators::padua_family;
   const padua_family families[] = {padua_family::rotation_0, padua_family::rotation_90,
                                    padua_family::rotation_180, padua_family::rotation_270};
   for (padua_family family : families)
   {
      auto points = boost::math::interpolators::padua_points<double>(4, family);
      check_result<double>(points[0].x1);
      check_result<double>(points[0].weight);
      auto lebesgue = boost::math::interpolators::padua_lebesgue_weights<double>(4, family);
      check_result<double>(lebesgue[0]);
      std::vector<double> values(points.size(), 1.0);
      boost::math::interpolators::padua_interpolant<double> f(4, values, family);
      check_result<double>(f(0.25, -0.5));
      check_result<int>(static_cast<int>(f.degree()));
   }
   std::vector<float> fvalues(15, 1.0f);
   boost::math::interpolators::padua_interpolant<float> g(4, fvalues);
   check_result<float>(g(0.25f, -0.5f));
   auto fpoints = boost::math::interpolators::padua_points<float>(4);
   check_result<float>(fpoints[0].weight);
   auto flebesgue = boost::math::interpolators::padua_lebesgue_weights<float>(4);
   check_result<float>(flebesgue[0]);
}
