//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/common/points_in_double.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/common/points_in_double.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/common/points_in_double.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin-eau claire

/**
 \file bertini2/nag_algorithms/common/points_in_double.hpp

 \brief Double-precision copies of a set of points, to rule out pairs that are certainly farther apart
 than a threshold before measuring their distance at the points' own precision.

 The midpath check and the grouping of same endpoints compare every pair of points: N(N-1)/2 pairs,
 524,000 for 1024 paths.  In multiple precision each comparison formed the difference as a new vector
 and took its infinity norm with an abs that allocates, and nearly every pair is far apart.  Measured in
 double first, a far-apart pair costs a few hardware operations, and only a pair that might be within
 the threshold is measured as before.  The verdicts are the ones the multiple-precision measurement
 gives, because a pair is ruled out only when its distance exceeds the threshold by far more than
 rounding to double can account for.
*/

#ifndef BERTINI_NAG_ALGORITHMS_POINTS_IN_DOUBLE_HPP
#define BERTINI_NAG_ALGORITHMS_POINTS_IN_DOUBLE_HPP

#include "bertini2/eigen_extensions.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace bertini {
namespace algorithm {

/**
 \class PointsInDouble

 \brief Double-precision copies of points and of their infinity norms, for ruling out pairs that are
 certainly farther apart than a threshold.

 The bound behind CertainlyFartherThan: rounding a point's coordinates to double moves each by at most
 a few units of roundoff u = 2^-53 times its size, and the double difference and abs add a few more
 times the difference; so the double distance D and the distance at any higher precision differ by
 less than 8 u (|a| + |b| + D), with |a|, |b| the points' infinity norms.  A pair is ruled out only when
 D > 2 threshold + 1e-12 (|a| + |b|) + 1e-300 (the last for coordinates that underflow double), which
 leaves a margin of more than a thousand times that.  A point any of whose coordinates or norm is not a
 finite double (beyond double's range) is never ruled out against anything.
*/
class PointsInDouble
{
public:
    /**
    \brief Copy points to double.

    \tparam GetPoint A callable taking an index and returning a pointer to that point (a Vec of complex
    numbers of any precision), or nullptr for a point that takes no part.
    \param count The number of points.
    \param get_point Returns the point with a given index, or nullptr.
    */
    template<typename GetPoint>
    PointsInDouble(std::size_t count, GetPoint get_point) : points_(count), norms_(count, 0), usable_(count, 0)
    {
        for (std::size_t ii = 0; ii < count; ++ii)
        {
            auto const* point = get_point(ii);
            if (!point)
                continue;
            auto& copy = points_[ii];
            copy.resize(point->size());
            bool finite = true;
            double norm = 0;
            for (Eigen::Index k = 0; k < point->size(); ++k)
            {
                copy(k) = complex_dbl((*point)(k));
                const double re = copy(k).real(), im = copy(k).imag();
                finite = finite && std::isfinite(re) && std::isfinite(im);
                norm = std::max(norm, std::abs(copy(k)));
            }
            norms_[ii] = norm;
            usable_[ii] = finite && std::isfinite(norm);
        }
    }

    /**
    \brief Whether the infinity norm of the difference of points ii and jj certainly exceeds threshold,
    whatever the precision it is measured at.  False means "measure it", not "they are close".

    \param ii One point's index.
    \param jj The other's.
    \param threshold The distance to compare with; a non-finite threshold rules nothing out.
    \return true only if the distance exceeds the threshold by far more than rounding to double explains.
    */
    bool CertainlyFartherThan(std::size_t ii, std::size_t jj, double threshold) const
    {
        if (!usable_[ii] || !usable_[jj] || !std::isfinite(threshold))
            return false;
        auto const& a = points_[ii];
        auto const& b = points_[jj];
        if (a.size() != b.size())
            return false;
        double distance = 0;
        for (Eigen::Index k = 0; k < a.size(); ++k)
            distance = std::max(distance, std::abs(a(k) - b(k)));
        return distance > 2 * threshold + 1e-12 * (norms_[ii] + norms_[jj]) + 1e-300;
    }

    /// \brief The infinity norm of point ii in double (0 for a point that takes no part).
    /// \param ii The point's index.
    /// \return Its infinity norm, as computed from its double copy.
    double Norm(std::size_t ii) const { return norms_[ii]; }

private:
    std::vector<Vec<complex_dbl>> points_;  ///< The points, rounded to double.
    std::vector<double> norms_;             ///< Their infinity norms, from the double copies.
    std::vector<char> usable_;              ///< Whether a point takes part and every value is a finite double.
};

} // namespace algorithm
} // namespace bertini

#endif
