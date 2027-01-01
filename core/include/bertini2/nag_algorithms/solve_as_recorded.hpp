//This file is part of Bertini 2.
//
//solve_as_recorded.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//solve_as_recorded.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with solve_as_recorded.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file solve_as_recorded.hpp

\brief A recorded solve tracked again from its records: each path given its start point, its values
and its random stream key from the run's file (ADR-0088).
*/

#pragma once

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/records/what_each_path_runs_with.hpp"
#include "bertini2/system/start/user_start_system.hpp"

namespace bertini {
namespace algorithm {

/**
\brief Track a recorded solve again, as its run's file says each path runs with.

The caller builds the solver and gives it the run's settings: a solver of the recorded parameter
homotopy (`recorded->homotopy`) for a solve of one, and otherwise a solver of the recorded
homotopy and target.  It runs this under the recorded seed (ScopedSolveSeed), so a random gamma
is drawn again as it was, and with recording off.  Path `i` starts at the start point the path
table gives it, with its key when keys were assigned; a solve of a parameter homotopy with one start
and one target is solved as one, and a solve with values for each path gives each path its
homotopy's start values and target values.

\param solver The solver.
\param recorded What the run's file says of the parameter homotopy; null for a solve that is not of one.
\param table The run's path table.
\param start_points The run's start points (records::LoadStartPointsOfARun).
\param settings_per_path The settings some paths were recorded with.
\return What the solve computed.
*/
template <typename SolverT>
auto SolveAsRecorded(SolverT& solver, records::RecordedParameterHomotopy const* recorded, records::PathTable const& table,
                     start_system::UserStartSystem const& start_points, SettingsPerPath const& settings_per_path = {})
{
    auto solve_from = [&](auto const& points_given)
    {
        using PointsT = std::decay_t<decltype(points_given)>;
        using C = typename PointsT::value_type::Scalar;
        PointsT points;
        for (std::size_t path = 0; path < table.num_paths; ++path)
            points.push_back(points_given.at(table.StartPointOfPath(path)));
        StartSet<C> start{points, {}, {}, {}, table.random_stream_keys};
        // points that are an earlier run's solutions are said to be, as they were when recorded
        if (auto const earlier_run = records::RunWhoseSolutionsAreTheStartPoints(table))
        {
            start.run_id = *earlier_run;
            for (std::size_t path = 0; path < table.num_paths; ++path)
                start.indices.push_back(table.StartPointOfPath(path));
        }
        if (!recorded)
            return solver.Solve(start, settings_per_path);
        if (!recorded->is_a_solve_with_values_for_each_path)
        {
            auto const& [start_values, target_values] = recorded->homotopies.at(0);
            start.parameters = recorded->values.at(start_values);
            return solver.Solve(start, recorded->values.at(target_values), settings_per_path);
        }
        ParameterValuesPerPath start_of_each_path, target_of_each_path;
        for (std::size_t path = 0; path < table.num_paths; ++path)
        {
            auto const& [start_values, target_values] = recorded->homotopies.at(table.HomotopyOfPath(path));
            start_of_each_path.push_back(recorded->values.at(start_values));
            target_of_each_path.push_back(recorded->values.at(target_values));
        }
        return solver.Solve(start, start_of_each_path, target_of_each_path, settings_per_path);
    };
    return start_points.IsGivenInDouble() ? solve_from(start_points.PointsGivenInDouble())
                                          : solve_from(start_points.PointsGivenInMultiplePrecision());
}

} // namespace algorithm
} // namespace bertini
