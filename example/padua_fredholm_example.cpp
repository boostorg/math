//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Fredholm integral equation of the second kind on the rectangle R = [0, 1] x [0, 2],
//
//    u(x) - lambda * integral over R of K(x, y) u(y) dy = g(x),   K(x, y) = exp(x1 y1 + x2 y2),
//
// with g chosen so that the solution is u(x) = exp(x1 + x2). The Padua points of degree n are the nodes of the
// Nystrom method, padua_lebesgue_weights gives the weights of the integral, and padua_interpolant extends the
// solution from the nodes to the whole rectangle, for a range of n.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <vector>
#include <boost/math/interpolators/padua.hpp>
#include <boost/math/tools/detail/linear_algebra/lu.hpp>

using boost::math::interpolators::padua_family;
using boost::math::interpolators::padua_interpolant;
using boost::math::interpolators::padua_lebesgue_weights;
using boost::math::interpolators::padua_points;
using boost::math::interpolators::padua_rectangle;

int main()
{
   const double lambda = 0.5;
   const padua_rectangle<double> rect{0.0, 1.0, 0.0, 2.0};

   auto u_exact = [](double x1, double x2) { return std::exp(x1 + x2); };
   auto g = [&](double x1, double x2) {
      const double i1 = (std::exp(x1 + 1.0) - 1.0) / (x1 + 1.0);
      const double i2 = (std::exp(2.0 * (x2 + 1.0)) - 1.0) / (x2 + 1.0);
      return u_exact(x1, x2) - lambda * i1 * i2;
   };

   // The error falls faster than any power of 1 / n, until it meets the rounding error.
   std::cout << " n  nodes  error at the nodes  relative error of the interpolant on a 21 x 21 grid\n";
   double worst_node = 0, worst_grid = 0;
   for (unsigned n = 4; n <= 24; n += 4)
   {
      const auto nodes = padua_points<double>(n, padua_family::rotation_0, rect);
      const auto w = padua_lebesgue_weights<double>(n, padua_family::rotation_0, rect);
      const std::size_t m = nodes.size();

      std::vector<double> a(m * m), u(m), colmax(m);
      std::vector<std::size_t> piv(m);
      for (std::size_t i = 0; i < m; ++i)
      {
         for (std::size_t j = 0; j < m; ++j)
         {
            const double k = std::exp(nodes[i].x1 * nodes[j].x1 + nodes[i].x2 * nodes[j].x2);
            a[i * m + j] = (i == j ? 1.0 : 0.0) - lambda * k * w[j];
         }
         u[i] = g(nodes[i].x1, nodes[i].x2);
      }
      if (!boost::math::tools::detail::lu_factor(a, piv, colmax, m))
      {
         std::cout << "1 / lambda is an eigenvalue of the discrete operator\n";
         return 1;
      }
      boost::math::tools::detail::lu_solve(a, piv, m, u);

      worst_node = 0;
      for (std::size_t i = 0; i < m; ++i)
      {
         worst_node = std::max(worst_node, std::abs(u[i] - u_exact(nodes[i].x1, nodes[i].x2)));
      }

      const padua_interpolant<double> f(n, u, padua_family::rotation_0, rect);
      worst_grid = 0;
      for (int i = 0; i <= 20; ++i)
      {
         for (int j = 0; j <= 20; ++j)
         {
            const double x1 = i / 20.0, x2 = 2.0 * j / 20.0;
            worst_grid = std::max(worst_grid, std::abs(f(x1, x2) - u_exact(x1, x2)) / u_exact(x1, x2));
         }
      }
      std::cout << std::setw(2) << n << std::setw(7) << m << std::setw(20) << worst_node << "  " << worst_grid << "\n";
   }
   return (worst_node < 1e-11 && worst_grid < 1e-11) ? 0 : 1;
}
