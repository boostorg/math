///////////////////////////////////////////////////////////////////////////////
//  Copyright 2014 Anton Bikineev
//  Copyright 2014 Christopher Kormanyos
//  Copyright 2014 John Maddock
//  Copyright 2014 Paul Bristow
//  Distributed under the Boost
//  Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
#ifndef BOOST_MATH_HYPERGEOMETRIC_ASYM_HPP
#define BOOST_MATH_HYPERGEOMETRIC_ASYM_HPP

#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/hypergeometric_2F0.hpp>

#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable:4127)
#endif

  BOOST_MATH_NAMESPACE_BEGIN

  namespace detail {

     // Sign of tgamma(x), zero at the poles:
     template <class T>
     inline int hypergeometric_1F1_gamma_sign(const T& x)
     {
        BOOST_MATH_STD_USING
        if (x > 0)
           return 1;
        const T f = floor(x);
        return f == x ? 0 : fmod(f, T(2)) != 0 ? -1 : 1;
     }

     //
     // Asymptotic series based on https://dlmf.nist.gov/13.7#E1
     //
     // Note that a and b must not be negative integers, in addition
     // we require z > 0 and so apply Kummer's relation for z < 0.
     //
     template <class T, class Policy>
     inline T hypergeometric_1F1_asym_large_z_series(T a, const T& b, T z, const Policy& pol, long long& log_scaling, bool& failed)
     {
        BOOST_MATH_STD_USING
        static const char* function = "boost::math::hypergeometric_1F1_asym_large_z_series<%1%>(%1%, %1%, %1%)";
        T prefix;
        long long e;
        int s;
        // b - a, which after Kummer's relation is the a we were given:
        T b_minus_a = b - a;
        if (z < 0)
        {
           std::swap(a, b_minus_a);
           z = -z;
           prefix = 1;
        }
        else
        {
           e = z >= static_cast<T>((std::numeric_limits<long long>::max)()) ? (std::numeric_limits<long long>::max)() : lltrunc(z, pol);
           log_scaling += e;
           if (z - e > tools::log_max_value<T>())
           {
              // The result has the sign of tgamma(b) / tgamma(a), neither is at a pole here:
              prefix = policies::raise_overflow_error<T, Policy>(function, nullptr, pol);
              return hypergeometric_1F1_gamma_sign(a) * hypergeometric_1F1_gamma_sign(b) < 0 ? T(-prefix) : prefix;
           }
           prefix = exp(z - e);
        }
        if ((a > 0) && (b > 1) && (fabs(b_minus_a) < 50) && (fabs(b_minus_a) * (std::max)(T(fabs(log(z))), T(fabs(log((std::max)(a, b))))) < tools::log_max_value<T>() / 2))
        {
           // Not through lgamma, which loses log(gamma) epsilon:
           prefix *= pow(z, -b_minus_a) / BOOST_MATH_NAMESPACE::tgamma_delta_ratio(a, b_minus_a, pol);
        }
        else if ((fabs(a) < 10) && (fabs(b) < 10))
        {
           prefix *= pow(z, a - b) * BOOST_MATH_NAMESPACE::tgamma(b, pol) / BOOST_MATH_NAMESPACE::tgamma(a, pol);
        }
        else
        {
           T t = log(z) * (a - b);
           e = lltrunc(t, pol);
           log_scaling += e;
           prefix *= exp(t - e);

           t = BOOST_MATH_NAMESPACE::lgamma(b, &s, pol);
           e = lltrunc(t, pol);
           log_scaling += e;
           prefix *= s * exp(t - e);

           t = BOOST_MATH_NAMESPACE::lgamma(a, &s, pol);
           e = lltrunc(t, pol);
           log_scaling -= e;
           prefix /= s * exp(t - e);
        }
        //
        // Checked 2F0:
        //
        unsigned k = 0;
        T a1_poch(1 - a);
        T a2_poch(b_minus_a);
        T z_mult(1 / z);
        T sum = 0;
        T abs_sum = 0;
        T term = 1;
        T last_term = 0;
        do
        {
           sum += term;
           last_term = term;
           abs_sum += fabs(sum);
           term *= a1_poch * a2_poch * z_mult;
           term /= ++k;
           a1_poch += 1;
           a2_poch += 1;
           if (fabs(sum) * BOOST_MATH_NAMESPACE::policies::get_epsilon<T, Policy>() > fabs(term))
              break;
           //
           // Give up if cancellation has destroyed all the digits, or the series is too slow
           // or divergent, and let the caller try another method:
           //
           if((fabs(sum) / abs_sum < BOOST_MATH_NAMESPACE::policies::get_epsilon<T, Policy>())
              || (k > BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>())
              || ((k > 10) && (fabs(term) > fabs(last_term))))
           {
              failed = true;
              return 0;
           }
        } while (true);

        return prefix * sum;
     }


  // experimental range
  template <class T, class Policy>
  inline bool hypergeometric_1F1_asym_region(const T& a, const T& b, const T& z, const Policy&)
  {
    BOOST_MATH_STD_USING
    int half_digits = policies::digits<T, Policy>() / 2;
    bool in_region = false;

    if (fabs(a) < 0.001f)
       return false; // Haven't been able to make this work, why not?  TODO!

    //
    // We use the following heuristic, if after we have had half_digits terms
    // of the 2F0 series, we require terms to be decreasing in size by a factor
    // of at least 0.7.  Assuming the earlier terms were converging much faster
    // than this, then this should be enough to achieve convergence before the
    // series shoots off to infinity.
    //
    if (z > 0)
    {
       T one_minus_a = 1 - a;
       T b_minus_a = b - a;
       if (fabs((one_minus_a + half_digits) * (b_minus_a + half_digits) / (half_digits * z)) < 0.7)
       {
          in_region = true;
          //
          // double check that we are not divergent at the start if a,b < 0:
          //
          if ((one_minus_a < 0) || (b_minus_a < 0))
          {
             if (fabs(one_minus_a * b_minus_a / z) > 0.5)
                in_region = false;
          }
       }
    }
    else if (fabs((1 - (b - a) + half_digits) * (a + half_digits) / (half_digits * z)) < 0.7)
    {
       if ((floor(b - a) == (b - a)) && (b - a < 0))
          return false;  // Can't have a negative integer b-a.
       in_region = true;
       //
       // double check that we are not divergent at the start if a,b < 0:
       //
       T a1 = 1 - (b - a);
       if ((a1 < 0) || (a < 0))
       {
          if (fabs(a1 * a / z) > 0.5)
             in_region = false;
       }
    }
    //
    // Check for a and b negative integers as these aren't supported by the approximation:
    //
    if (in_region)
    {
       if ((a < 0) && (floor(a) == a))
          in_region = false;
       if ((b < 0) && (floor(b) == b))
          in_region = false;
       if (fabs(z) < 40)
          in_region = false;
    }
    return in_region;
  }

  } BOOST_MATH_NAMESPACE_END

#ifdef _MSC_VER
#pragma warning(pop)
#endif

#endif // BOOST_MATH_HYPERGEOMETRIC_ASYM_HPP
