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
// solution from the nodes to the whole rectangle.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>
#include <boost/math/interpolators/padua.hpp>

using boost::math::interpolators::padua_family;
using boost::math::interpolators::padua_interpolant;
using boost::math::interpolators::padua_lebesgue_weights;
using boost::math::interpolators::padua_points;
using boost::math::interpolators::padua_rectangle;

std::vector<double> solve(std::vector<double> a, std::vector<double> b)
{
   const std::size_t m = b.size();
   for (std::size_t c = 0; c < m; ++c)
   {
      std::size_t p = c;
      for (std::size_t r = c + 1; r < m; ++r)
      {
         if (std::abs(a[r * m + c]) > std::abs(a[p * m + c]))
         {
            p = r;
         }
      }
      for (std::size_t k = 0; k < m; ++k)
      {
         std::swap(a[c * m + k], a[p * m + k]);
      }
      std::swap(b[c], b[p]);
      for (std::size_t r = c + 1; r < m; ++r)
      {
         const double f = a[r * m + c] / a[c * m + c];
         for (std::size_t k = c; k < m; ++k)
         {
            a[r * m + k] -= f * a[c * m + k];
         }
         b[r] -= f * b[c];
      }
   }
   for (std::size_t c = m; c-- > 0;)
   {
      for (std::size_t k = c + 1; k < m; ++k)
      {
         b[c] -= a[c * m + k] * b[k];
      }
      b[c] /= a[c * m + c];
   }
   return b;
}

int main()
{
   const double lambda = 0.5;
   const padua_rectangle<double> rect{0.0, 1.0, 0.0, 2.0};
   const unsigned n = 16;

   const auto nodes = padua_points<double>(n, padua_family::rotation_0, rect);
   const auto w = padua_lebesgue_weights<double>(n, padua_family::rotation_0, rect);
   const std::size_t m = nodes.size();

   auto u_exact = [](double x1, double x2) { return std::exp(x1 + x2); };
   auto g = [&](double x1, double x2) {
      const double i1 = (std::exp(x1 + 1.0) - 1.0) / (x1 + 1.0);
      const double i2 = (std::exp(2.0 * (x2 + 1.0)) - 1.0) / (x2 + 1.0);
      return u_exact(x1, x2) - lambda * i1 * i2;
   };

   std::vector<double> a(m * m), rhs(m);
   for (std::size_t i = 0; i < m; ++i)
   {
      for (std::size_t j = 0; j < m; ++j)
      {
         const double k = std::exp(nodes[i].x1 * nodes[j].x1 + nodes[i].x2 * nodes[j].x2);
         a[i * m + j] = (i == j ? 1.0 : 0.0) - lambda * k * w[j];
      }
      rhs[i] = g(nodes[i].x1, nodes[i].x2);
   }
   const std::vector<double> u = solve(a, rhs);

   double worst_node = 0;
   for (std::size_t i = 0; i < m; ++i)
   {
      worst_node = std::max(worst_node, std::abs(u[i] - u_exact(nodes[i].x1, nodes[i].x2)));
   }

   const padua_interpolant<double> f(n, u, padua_family::rotation_0, rect);
   double worst_grid = 0;
   for (int i = 0; i <= 20; ++i)
   {
      for (int j = 0; j <= 20; ++j)
      {
         const double x1 = i / 20.0, x2 = 2.0 * j / 20.0;
         worst_grid = std::max(worst_grid, std::abs(f(x1, x2) - u_exact(x1, x2)) / u_exact(x1, x2));
      }
   }

   std::cout << "nodes: " << m << "\n";
   std::cout << "largest error at the nodes: " << worst_node << "\n";
   std::cout << "largest relative error of the interpolant on a 21 x 21 grid: " << worst_grid << "\n";
   return (worst_node < 1e-8 && worst_grid < 1e-8) ? 0 : 1;
}
