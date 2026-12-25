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

\brief Provides methods for checking for path crossings.

This essentially amounts to being certain that no two points are the same.
*/


#pragma once

#include "bertini2/nag_algorithms/common/config.hpp"
#include "bertini2/nag_algorithms/common/points_in_double.hpp"
#include "bertini2/detail/configured.hpp"

namespace bertini{
    namespace algorithm{


        /**
        \brief Detects whether any solution paths crossed during tracking, before the endgame.

        Compares the solution points at the endgame boundary (with a relaxed tolerance) and records
        the paths that coincide, so the caller can rerun the offending paths.

        \tparam RealT The real number type.
        \tparam ComplexT The complex number type.
        \tparam MetaDataType The per-path metadata type carried in the boundary data.
        */
        template<typename RealT, typename ComplexT, typename MetaDataType>
        struct MidpathChecker : public detail::Configured<MidPathConfig>
        {
            using MidPathConfT = MidPathConfig;                 ///< The configuration type this checker reads.
            using AlgConf = detail::Configured<MidPathConfig>;  ///< The Configured base alias.
            using BoundaryData = SolnCont< MetaDataType >;      ///< Container of solution data at the endgame boundary.
            using PathIndT = unsigned long long;                ///< Integer type indexing solution paths.


            MidpathChecker() = default;

            /**
            \brief Construct a MidpathChecker, given the system it is checking, and the tolerance which should be used to tell whether two points are the same.

            \note The tolerance should be *relaxed* compared to the tracking tolerance used to compute these points.
            */
            template<typename ...T>
            MidpathChecker( T const& ...config) : AlgConf(config...)
            {
                passed_ = true;
            }


            /**
             \struct CrossedPath

             Stores data for each path that crosses, including the index of the path, all paths that it crosses with, and whether it has the same
                starting point as a path it crosses with.
             */
            struct CrossedPath{

                /**
                \brief Record a path crossing.
                \param index The index of this path.
                \param crossed_with The index of a path it crosses with.
                \param same_start Whether the two paths share the same starting point.
                */
                CrossedPath(PathIndT index, PathIndT crossed_with, bool same_start)
                {
                    index_ = index;
                    crossed_with_.push_back( std::make_pair(crossed_with, same_start) );
                    rerun_ = !same_start;
                }


                /// \return The index of this path.
                PathIndT index() const
                {
                    return index_;
                }

                /**
                \brief Record an additional path that this one crosses with.
                \param crossed The (path index, same-start) pair to add.
                */
                void crossed_with(std::pair<PathIndT, bool> crossed)
                {
                    crossed_with_.push_back(crossed);
                }

                /**
                \brief Update whether this path needs rerunning, given another crossing.
                \param same_start Whether the crossing path shares the same starting point.
                */
                void rerun(bool same_start)
                {
                    rerun_ = rerun_ || !same_start;
                }

                /// \return Whether this path needs to be rerun.
                bool rerun() const
                {
                    return rerun_;
                }


            private:
                PathIndT index_;
                std::vector< std::pair<PathIndT, bool> > crossed_with_; // first is index of path crossed with, second is bool = true if had same starting point as crossed path
                bool rerun_;


            }; //re: struct CrossedPath



            /// \return True if no paths crossed (the check passed).
            bool Passed() const
            {
                return passed_;
            }


            /// \return The tolerance below which two points are considered the same.
            const auto& SamePointTol() const
            {
                return this->template Get<MidPathConfT>().same_point_tolerance;
            }

            /**
             \brief Checks the solution data at the endgame boundary to see if any paths have crossed during tracking before the endgame.

             \tparam StartSystemT The start system type.
             \param boundary_data Solution data at the endgame boundary.
             \param start_system The start system used for tracking.

             \returns True if no paths crossed during tracking, false otherwise.

            */
            template <typename StartSystemT>
            bool Check(BoundaryData const& boundary_data, StartSystemT const& start_system)
            {
                // Each Check is independent: the algorithm calls this repeatedly (once before any
                // resolve, then again after each MidpathResolve).  Reset the accumulated state so a
                // later call reports *this* call's crossings, not the union with prior calls.
                // Without this, passed_ (only ever set false below) would stay false forever once
                // any crossing was seen, and crossed_paths_ would grow without bound -- the resolve
                // loop in EGBoundaryAction would then never see a clean pass and would re-track
                // stale indices.
                passed_ = true;
                crossed_paths_.clear();

                // Every pair is compared.  Most are far apart, and in double that is cheap to see; only a
                // pair that might be within the tolerance is measured at the points' precision, exactly as
                // before, so the verdicts are unchanged (PointsInDouble).
                const PointsInDouble in_double(boundary_data.size(), [&boundary_data](std::size_t ii)
                    { return boundary_data[ii].success_code == SuccessCode::Success ? &boundary_data[ii].path_point : nullptr; });

                for (PathIndT ii = 0; ii < boundary_data.size(); ++ii)
                {
                    if ( boundary_data[ii].success_code != SuccessCode::Success)
                            continue;

                    const Vec<ComplexT>& solution_ii = boundary_data[ii].path_point;
                    const auto start_ii = start_system.template StartPoint<ComplexT>(ii);
                    const auto norm_ii = solution_ii.template lpNorm<Eigen::Infinity>();
                    const double screen_threshold = static_cast<double>(SamePointTol()) * in_double.Norm(ii);

                    for (PathIndT jj = ii+1; jj < boundary_data.size(); ++jj)
                    {
                        if ( boundary_data[jj].success_code != SuccessCode::Success)
                            continue;
                        if (in_double.CertainlyFartherThan(ii, jj, screen_threshold))
                            continue;

                        const Vec<ComplexT>& solution_jj = boundary_data[jj].path_point;
                        const Vec<ComplexT> diff_sol = solution_ii - solution_jj;

                        if ((diff_sol.template lpNorm<Eigen::Infinity>()/norm_ii) < SamePointTol())
                        {
                            bool i_already_stored = false;
                            bool j_already_stored = false;
                            // Check if start points are the same

                            const auto start_jj = start_system.template StartPoint<ComplexT>(jj);
                            auto diff_start = start_ii - start_jj;
                            // same_start is true when the two paths *began at the same start point*
                            // (their start points differ by less than the tolerance).  That governs
                            // whether this coincidence is a genuine path crossing worth re-tracking:
                            // CrossedPath sets rerun_ = !same_start, so two *distinct* starts that
                            // have collided (same_start == false) get re-tracked, while two paths
                            // that legitimately share a start point do not.  NOTE: this comparison
                            // was historically inverted (>), which flipped rerun and meant genuine
                            // crossings were never re-tracked.
                            //
                            // Relative to the start point's size, as the endpoints above are compared
                            // (b2#649).  Written multiplied out, so two equal start points at the origin
                            // of an unpatched system are the same, rather than 0/0.
                            bool same_start = (diff_start.template lpNorm<Eigen::Infinity>()
                                               <= SamePointTol() * start_ii.template lpNorm<Eigen::Infinity>());


                            // Check if path has already been stored in crossed_paths_
                            for(auto& v : crossed_paths_)
                            {
                                if(v.index() == ii)
                                {
                                    v.crossed_with(std::make_pair(jj,same_start));
                                    i_already_stored = true;
                                    v.rerun(same_start);
                                }
                                if(v.index() == jj)
                                {
                                    v.crossed_with(std::make_pair(ii,same_start));
                                    j_already_stored = true;
                                    v.rerun(same_start);
                                }
                            }

                            // If not already stored, create CrossedPath object and add to crossed_paths_
                            if(!i_already_stored)
                            {
                                CrossedPath tempPath(ii, jj, same_start);
                                crossed_paths_.push_back(tempPath);
                            }
                            if(!j_already_stored)
                            {
                                CrossedPath tempPath(jj, ii, same_start);
                                crossed_paths_.push_back(tempPath);
                            }

                            passed_ = false;

                        }
                    }
                }
                return passed_;
            };


            /// \return The list of paths found to have crossed.
            const std::vector<CrossedPath> GetCrossedPaths() const
            {
                return crossed_paths_;
            }



        private:

            std::vector<CrossedPath> crossed_paths_; // Data for all paths that crossed on last check
            bool passed_;  // Did the check pass?


        }; //re: struct MidpathChecker

    } // re: namespace algorithm
}// re: namespace bertini
