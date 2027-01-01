//This file is part of Bertini 2.
//
//include/bertini2/nag_algorithms/midpath_check.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//include/bertini2/nag_algorithms/midpath_check.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with include/bertini2/nag_algorithms/midpath_check.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file include/bertini2/nag_algorithms/midpath_check.hpp

\brief Provides the check for path crossings at the endgame boundary.

This essentially amounts to being certain that no two points are the same.
*/


#pragma once

#include <utility>
#include <vector>

#include "bertini2/nag_algorithms/common/config.hpp"
#include "bertini2/nag_algorithms/common/indices_by_label.hpp"
#include "bertini2/nag_algorithms/common/points_in_double.hpp"
#include "bertini2/nag_algorithms/zero_dim_metadata.hpp"

namespace bertini{
    namespace algorithm{


        /**
         \brief A track to the endgame boundary that a midpath check found at the same point as
         another: its index, and whether it is to be tracked again.

         Two tracks that began at the same start point and end at the same boundary point are no
         crossing to track again; two that began at different start points are.
         */
        struct CrossedPath{

            using PathIndT = unsigned long long;  ///< Integer type indexing paths.

            /**
            \brief Record a path crossing.
            \param index The index of this path.
            \param same_start Whether the two paths share the same starting point.
            */
            CrossedPath(PathIndT index, bool same_start)
                : index_(index), is_to_be_tracked_again_(!same_start)
            {}


            /// \return The index of this path.
            PathIndT Index() const
            {
                return index_;
            }

            /**
            \brief Take another crossing into account: it makes this path to be tracked again
            unless the two paths began at the same start point.
            \param same_start Whether the crossing path shares the same starting point.
            */
            void NoteCrossing(bool same_start)
            {
                is_to_be_tracked_again_ = is_to_be_tracked_again_ || !same_start;
            }

            /// \return Whether this path is to be tracked again.
            bool IsToBeTrackedAgain() const
            {
                return is_to_be_tracked_again_;
            }


        private:
            PathIndT index_;
            bool is_to_be_tracked_again_;


        }; //re: struct CrossedPath


        /**
        \brief One midpath check: which of the tracks to the endgame boundary ended at the same point
        as another.

        Every pair of tracks that succeeded along one homotopy is compared, relative to the size of the first point of
        the pair, against `settings.same_point_tolerance`, which should be relaxed compared to the
        tracking tolerance the points were computed to.  The check holds nothing between calls: the
        solve tracks the crossed paths again, calls it again on what that gave, and writes each
        path's MidpathMetaData from what the calls returned.

        \param boundary_points Each path's point at the endgame boundary, in the solver's internal coordinates.
        \param metadata Each path's metadata; a track takes part when its `pre_endgame.success_code` is Success.
        \param start_system Where the paths started: `StartPoint<ComplexT>(index)` gives each path's start point.
        \param settings The tolerance two points are the same within.
        \param homotopy_of_path For each path, the homotopy it was tracked along, as any label.  Two
        tracks along different homotopies are not compared, and their pair is not walked: they may pass
        through one point without either having left its path.  Empty, the default, when every path had
        the same homotopy.
        \return The crossed paths, in the order they were found; empty when no two tracks ended at the same point.
        */
        template<typename ComplexT, typename StartSystemT>
        std::vector<CrossedPath> PostProcessMidpath(SolnCont<Vec<ComplexT>> const& boundary_points,
                                                    SolnCont<ZeroDimMetaData<ComplexT>> const& metadata,
                                                    StartSystemT const& start_system,
                                                    MidpathConfig const& settings,
                                                    std::vector<std::size_t> const& homotopy_of_path = {})
        {
            using PathIndT = CrossedPath::PathIndT;
            auto const& same_point_tolerance = settings.same_point_tolerance;
            auto const took_part = [&metadata](PathIndT ii)
            {
                return metadata[ii].pre_endgame.success_code == SuccessCode::Success;
            };

            std::vector<CrossedPath> crossed_paths;

            // Every pair of one homotopy is compared.  Most are far apart, and in double that is cheap to see; only a
            // pair that might be within the tolerance is measured at the points' precision, so the
            // verdicts are those of measuring every pair at the points' precision (PointsInDouble).
            const PointsInDouble in_double(boundary_points.size(), [&boundary_points, &took_part](std::size_t ii)
                { return took_part(ii) ? &boundary_points[ii] : nullptr; });

            // Only the pairs of one homotopy are walked, in the order of the double loop over all pairs
            // that skips the others, so the crossed paths are found in the same order (IndicesByLabel).
            const IndicesByLabel paths_by_homotopy(boundary_points.size(), homotopy_of_path);

            for (PathIndT ii = 0; ii < boundary_points.size(); ++ii)
            {
                if (!took_part(ii))
                    continue;

                const Vec<ComplexT>& solution_ii = boundary_points[ii];
                const auto start_ii = start_system.template StartPoint<ComplexT>(ii);
                const auto norm_ii = solution_ii.template lpNorm<Eigen::Infinity>();
                const double screen_threshold = static_cast<double>(same_point_tolerance) * in_double.Norm(ii);

                paths_by_homotopy.ForEachLaterIndexWithTheSameLabel(ii, [&](PathIndT jj)
                {
                    if (!took_part(jj))
                        return;
                    if (in_double.CertainlyFartherThan(ii, jj, screen_threshold))
                        return;

                    const Vec<ComplexT>& solution_jj = boundary_points[jj];
                    const Vec<ComplexT> diff_sol = solution_ii - solution_jj;

                    if ((diff_sol.template lpNorm<Eigen::Infinity>()/norm_ii) < same_point_tolerance)
                    {
                        bool i_already_stored = false;
                        bool j_already_stored = false;
                        // Check if start points are the same

                        const auto start_jj = start_system.template StartPoint<ComplexT>(jj);
                        auto diff_start = start_ii - start_jj;
                        // same_start is true when the two paths *began at the same start point*
                        // (their start points differ by less than the tolerance).  That governs
                        // whether this coincidence is a genuine path crossing worth re-tracking:
                        // CrossedPath is to be tracked again when !same_start, so two *distinct* starts that
                        // have collided (same_start == false) get re-tracked, while two paths
                        // that legitimately share a start point do not.  NOTE: this comparison
                        // was historically inverted (>), which flipped that and meant genuine
                        // crossings were never re-tracked.
                        //
                        // Relative to the start point's size, as the endpoints above are compared
                        // (b2#649).  Written multiplied out, so two equal start points at the origin
                        // of an unpatched system are the same, rather than 0/0.
                        bool same_start = (diff_start.template lpNorm<Eigen::Infinity>()
                                           <= same_point_tolerance * start_ii.template lpNorm<Eigen::Infinity>());


                        // Check if path has already been stored in crossed_paths
                        for(auto& v : crossed_paths)
                        {
                            if(v.Index() == ii)
                            {
                                i_already_stored = true;
                                v.NoteCrossing(same_start);
                            }
                            if(v.Index() == jj)
                            {
                                j_already_stored = true;
                                v.NoteCrossing(same_start);
                            }
                        }

                        // If not already stored, create CrossedPath object and add to crossed_paths
                        if(!i_already_stored)
                            crossed_paths.push_back(CrossedPath(ii, same_start));
                        if(!j_already_stored)
                            crossed_paths.push_back(CrossedPath(jj, same_start));
                    }
                });
            }
            return crossed_paths;
        }

    } // re: namespace algorithm
}// re: namespace bertini
