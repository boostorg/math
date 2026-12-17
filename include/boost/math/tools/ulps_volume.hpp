//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Three-dimensional ulps plots: the error of a function f(x, y, z) of three variables over a box,
// as volumes for a volume renderer. The 3D analogue of boost/math/tools/ulps_heatmap.hpp.
//
// The quantities are the two of ulps_heatmap, and the relative error over the condition number:
//   ulps:          max(1/2, |ulps|).
//   ulps_envelope: max(1, |ulps|/max(1/2, cond/2)), cond = |x f_x/f| + |y f_y/f| + |z f_z/f|.
//   error_over_cond: max(1/2, |relative error|/(epsilon max(1, cond))).
// f is sampled at the cell centres only. The condition numbers come from finite differences of the
// reference values along the grid lines, and local differences where those can't be trusted.
//
// Cells are classified as in ulps_plot.hpp (detail::ulps_class). A bug (NaN, a spurious overflow, a mishandled
// out-of-range value) is stored as 1/epsilon: no correct digits. Cells with nothing to measure (the true value is
// undefined, or out of range and handled correctly) are NaN, which volume renderers draw as transparent.
//
// The volumes are std::mdspans, so this header requires C++23.

#ifndef BOOST_MATH_TOOLS_ULPS_VOLUME_HPP
#define BOOST_MATH_TOOLS_ULPS_VOLUME_HPP
#if __has_include(<version>)
#include <version>
#endif
#ifndef __cpp_lib_mdspan
#error "The header <boost/math/tools/ulps_volume.hpp> requires std::mdspan (C++23)."
#endif
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <mdspan>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#endif
#include <boost/math/tools/ulps_heatmap.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace tools {

template<class F, typename PreciseReal, typename CoarseReal>
class ulps_volume {
public:
    // Samples f at the cell centres of an n[0] x n[1] x n[2] grid on the box [min, max]. A logarithmic axis is
    // sampled evenly in log and requires a positive minimum. hi_acc_impl(x, y, z) takes PreciseReal arguments
    // and must be safe to call from several threads (0 means all of the hardware's).
    ulps_volume(F hi_acc_impl, std::array<CoarseReal, 3> const & min, std::array<CoarseReal, 3> const & max,
                std::array<std::size_t, 3> const & n = {64, 64, 64},
                std::array<bool, 3> const & log_axis = {false, false, false}, unsigned threads = 0);

    // Computes the error of the implementation g(x, y, z), which takes CoarseReal arguments and must be thread safe.
    template<class G>
    ulps_volume& add_fn(G g, std::string const & label = "");

    // Element [i, j, k] is the quantity at (abscissas(0)[i], abscissas(1)[j], abscissas(2)[k]), for the function
    // added at position fn. The views are valid until the next add_fn.
    using view = std::mdspan<float const, std::dextents<std::size_t, 3>>;

    view ulps(std::size_t fn = 0) const { return view(volumes_.at(fn).stored[0].data(), n_); }

    view ulps_envelope(std::size_t fn = 0) const { return view(volumes_.at(fn).stored[1].data(), n_); }

    view error_over_cond(std::size_t fn = 0) const { return view(volumes_.at(fn).stored[2].data(), n_); }

    std::vector<CoarseReal> const & abscissas(std::size_t axis) const { return xs_.at(axis); }

    // For each function, counts of cells without a value and outside 1/2 ulp and the envelope,
    // and the worst errors and where they occur.
    std::string summary() const;

private:
    struct volume
    {
        std::string label;
        // C order: cell (i, j, k) is at (i*n[1] + j)*n[2] + k.
        std::vector<double> ulps;
        std::vector<double> ulps_envelope;
        std::vector<detail::ulps_class> state;
        // |ulps|, |ulps|/envelope and the error over the condition number, as described at the top of this file:
        std::array<std::vector<float>, 3> stored;
    };

    std::array<std::size_t, 3> index(std::size_t c) const
    {
        return {c/(n_[1]*n_[2]), (c/n_[2]) % n_[1], c % n_[2]};
    }

    std::array<std::vector<CoarseReal>, 3> xs_;
    std::array<std::size_t, 3> n_;
    std::vector<PreciseReal> precise_;
    std::vector<double> envelope_;
    std::vector<volume> volumes_;
    unsigned threads_;
};

template<class F, typename PreciseReal, typename CoarseReal>
ulps_volume<F, PreciseReal, CoarseReal>::ulps_volume(F hi_acc_impl, std::array<CoarseReal, 3> const & min,
             std::array<CoarseReal, 3> const & max, std::array<std::size_t, 3> const & n,
             std::array<bool, 3> const & log_axis, unsigned threads)
    : n_(n), threads_(threads)
{
    static_assert(std::numeric_limits<PreciseReal>::digits10 >= std::numeric_limits<CoarseReal>::digits10, "PreciseReal must have higher precision that CoarseReal");
    std::array<std::vector<PreciseReal>, 3> px;
    for (std::size_t a = 0; a < 3; ++a)
    {
        if (!(min[a] < max[a]))
        {
            throw std::domain_error("Require min < max on every axis.");
        }
        if (log_axis[a] && !(min[a] > 0))
        {
            throw std::domain_error("A logarithmic axis requires a positive minimum.");
        }
        if (n[a] < 2)
        {
            throw std::domain_error("The volume must have at least 2 cells along every axis.");
        }
        xs_[a] = detail::heatmap_abscissas(min[a], max[a], n[a], log_axis[a]);
        px[a].assign(xs_[a].begin(), xs_[a].end());
    }
    auto reference = [&](PreciseReal const & x, PreciseReal const & y, PreciseReal const & z) {
        try
        {
            return static_cast<PreciseReal>(hi_acc_impl(x, y, z));
        }
        catch (...)
        {
            return std::numeric_limits<PreciseReal>::quiet_NaN();
        }
    };
    std::size_t const cells = n[0]*n[1]*n[2];
    precise_.resize(cells);
    detail::parallel_for(n[0]*n[1], threads_, [&](std::size_t r) {
        for (std::size_t k = 0; k < n[2]; ++k)
        {
            precise_[r*n[2] + k] = reference(px[0][r/n[1]], px[1][r % n[1]], px[2][k]);
        }
    });
    // The condition number is the sum of the three partial ones, each from finite differences along its grid lines:
    std::vector<PreciseReal> cond(cells, PreciseReal(0));
    for (std::size_t a = 0; a < 3; ++a)
    {
        std::size_t const stride = a == 0 ? n[1]*n[2] : (a == 1 ? n[2] : 1);
        detail::parallel_for(cells/n[a], threads_, [&](std::size_t m) {
            using std::abs;
            using std::isfinite;
            std::size_t const start = (m/stride)*stride*n[a] + m % stride;
            std::vector<PreciseReal> line(n[a]);
            for (std::size_t p = 0; p < n[a]; ++p)
            {
                line[p] = precise_[start + p*stride];
            }
            std::vector<PreciseReal> d(n[a]);
            std::vector<unsigned char> trusted(n[a]);
            detail::grid_derivatives(px[a].data(), line.data(), 1, n[a], d.data(), trusted.data());
            for (std::size_t p = 0; p < n[a]; ++p)
            {
                std::size_t const c = start + p*stride;
                PreciseReal const & fc = line[p];
                if (!isfinite(fc))
                {
                    cond[c] = std::numeric_limits<PreciseReal>::quiet_NaN();
                    continue;
                }
                if (trusted[p])
                {
                    cond[c] += abs(px[a][p]*d[p]/fc);
                    continue;
                }
                std::array<std::size_t, 3> const ijk = index(c);
                cond[c] += detail::local_condition_number([&](PreciseReal const & t) {
                    return reference(a == 0 ? t : px[0][ijk[0]], a == 1 ? t : px[1][ijk[1]], a == 2 ? t : px[2][ijk[2]]);
                }, px[a][p], fc);
            }
        });
    }
    // As in ulps_plot, the envelope never drops below the 1/2 ulp of correct rounding:
    envelope_.resize(cells);
    std::transform(cond.begin(), cond.end(), envelope_.begin(), [](PreciseReal const & c) {
        using std::isnan;
        return isnan(c) ? std::numeric_limits<double>::quiet_NaN() : (std::max)(0.5, static_cast<double>(c/2));
    });
}

template<class F, typename PreciseReal, typename CoarseReal>
template<class G>
ulps_volume<F, PreciseReal, CoarseReal>& ulps_volume<F, PreciseReal, CoarseReal>::add_fn(G g, std::string const & label)
{
    std::size_t const cells = precise_.size();
    volume v;
    v.label = label;
    v.ulps.assign(cells, std::numeric_limits<double>::quiet_NaN());
    v.ulps_envelope.assign(cells, std::numeric_limits<double>::quiet_NaN());
    v.state.assign(cells, detail::ulps_class::ok);
    for (std::vector<float> & values : v.stored)
    {
        values.assign(cells, std::numeric_limits<float>::quiet_NaN());
    }
    // No correct digits:
    double const worst = (std::min)(1/static_cast<double>(std::numeric_limits<CoarseReal>::epsilon()), static_cast<double>((std::numeric_limits<float>::max)()));
    // The envelope is NaN where the condition number could not be estimated, and stays so here:
    auto clamped = [worst](double value, double floor) {
        return static_cast<float>(std::isnan(value) ? value : (std::min)((std::max)(std::abs(value), floor), worst));
    };
    detail::parallel_for(n_[0]*n_[1], threads_, [&](std::size_t r) {
        using std::abs;
        using std::nextafter;
        for (std::size_t k = 0; k < n_[2]; ++k)
        {
            std::size_t const c = r*n_[2] + k;
            PreciseReal const & f = precise_[c];
            CoarseReal w = 0;
            v.state[c] = detail::classify_result<CoarseReal>(f, [&]() { return g(xs_[0][r/n_[1]], xs_[1][r % n_[1]], xs_[2][k]); }, w);
            if (v.state[c] == detail::ulps_class::ok)
            {
                // The same ulp distance as ulps_plot:
                CoarseReal absf = static_cast<CoarseReal>(abs(f));
                PreciseReal dist = static_cast<PreciseReal>(nextafter(absf, (std::numeric_limits<CoarseReal>::max)()) - absf);
                v.ulps[c] = static_cast<double>((static_cast<PreciseReal>(w) - f)/dist);
                v.ulps_envelope[c] = v.ulps[c]/envelope_[c];
                // The envelope is max(1, cond)/2:
                double const error_over_cond = static_cast<double>((static_cast<PreciseReal>(w) - f)/f)/(2*envelope_[c]*static_cast<double>(std::numeric_limits<CoarseReal>::epsilon()));
                v.stored[0][c] = clamped(v.ulps[c], 0.5);
                v.stored[1][c] = clamped(v.ulps_envelope[c], 1);
                v.stored[2][c] = clamped(error_over_cond, 0.5);
            }
            else if (v.state[c] == detail::ulps_class::failed || v.state[c] == detail::ulps_class::spurious_overflow || v.state[c] == detail::ulps_class::mishandled)
            {
                v.stored[0][c] = v.stored[1][c] = v.stored[2][c] = static_cast<float>(worst);
            }
        }
    });
    volumes_.push_back(std::move(v));
    return *this;
}

template<class F, typename PreciseReal, typename CoarseReal>
std::string ulps_volume<F, PreciseReal, CoarseReal>::summary() const
{
    std::ostringstream os;
    auto location = [&](std::size_t c) {
        std::array<std::size_t, 3> const ijk = index(c);
        std::ostringstream at;
        at << std::setprecision(std::numeric_limits<CoarseReal>::max_digits10)
           << "(" << xs_[0][ijk[0]] << ", " << xs_[1][ijk[1]] << ", " << xs_[2][ijk[2]] << ")";
        return at.str();
    };
    for (volume const & v : volumes_)
    {
        using detail::ulps_class;
        std::size_t counts[7] = {0, 0, 0, 0, 0, 0, 0};
        std::size_t first[7] = {0, 0, 0, 0, 0, 0, 0};
        std::size_t over_half = 0;
        std::size_t over_envelope = 0;
        // One past the end until an ok cell (for the ratio, one with an envelope) is found:
        std::size_t worst_ulps = v.state.size();
        std::size_t worst_ratio = v.state.size();
        for (std::size_t c = 0; c < v.state.size(); ++c)
        {
            std::size_t s = static_cast<std::size_t>(v.state[c]);
            if (counts[s]++ == 0) { first[s] = c; }
            if (v.state[c] != ulps_class::ok) { continue; }
            if (std::abs(v.ulps[c]) > 0.5) { ++over_half; }
            if (std::abs(v.ulps_envelope[c]) > 1) { ++over_envelope; }
            if (worst_ulps == v.state.size() || std::abs(v.ulps[c]) > std::abs(v.ulps[worst_ulps])) { worst_ulps = c; }
            if (!std::isnan(v.ulps_envelope[c]) && (worst_ratio == v.state.size() || std::abs(v.ulps_envelope[c]) > std::abs(v.ulps_envelope[worst_ratio]))) { worst_ratio = c; }
        }
        if (!v.label.empty())
        {
            os << v.label << ": ";
        }
        os << v.state.size() << " cells: ok=" << counts[0] << " undefined=" << counts[1] << " overflow_handled=" << counts[2]
           << " underflow_handled=" << counts[3] << " nan_or_domain_error=" << counts[4] << " spurious_overflow=" << counts[5]
           << " mishandled=" << counts[6] << " over_half_ulp=" << over_half << " over_envelope=" << over_envelope << "\n";
        char const * names[7] = {"", "", "", "", "NaN or domain error", "Spurious overflow", "Mishandled out-of-range result"};
        for (std::size_t s = 4; s < 7; ++s)
        {
            if (counts[s] > 0)
            {
                os << "  " << names[s] << ": first at " << location(first[s]) << "\n";
            }
        }
        if (worst_ulps < v.state.size())
        {
            os << "  Worst ulps:          " << std::setprecision(4) << v.ulps[worst_ulps] << " at " << location(worst_ulps) << "\n";
        }
        if (worst_ratio < v.state.size())
        {
            os << "  Worst ulps/envelope: " << std::setprecision(4) << v.ulps_envelope[worst_ratio] << " at " << location(worst_ratio) << "\n";
        }
    }
    return os.str();
}

} BOOST_MATH_NAMESPACE_END
#endif // BOOST_MATH_TOOLS_ULPS_VOLUME_HPP
