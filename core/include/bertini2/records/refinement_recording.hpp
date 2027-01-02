//This file is part of Bertini 2.
//
//refinement_recording.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//refinement_recording.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with refinement_recording.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file refinement_recording.hpp

\brief Recording the refinement of a point (NewtonRefine) in the structured records directory.

A refinement is a run with one point, so what is known about paths holds for it: its point is
referenced as {run, 0}, a solve started from that point links back to it, and it links back to
the point it started from.  Newton's method draws nothing at random, and neither does Gauss-Newton's
on an overdetermined system, so the ask has no seed; its method says which of the two ran.
*/

#pragma once

#include <algorithm>
#include <string>
#include <vector>

#include <boost/json.hpp>

#include "bertini2/io/json_writer.hpp"
#include "bertini2/nag_algorithms/newton_refine.hpp"
#include "bertini2/records/records_directory.hpp"
#include "bertini2/records/producer.hpp"
#include "bertini2/records/solver_recording.hpp"
#include "bertini2/records/what_each_path_runs_with.hpp"

namespace bertini {
namespace records {

/**
\brief Record one refinement: what was asked, and everything about how it went.

\param out The records directory.
\param S The system refined against.
\param start The point the refinement started from.
\param tolerance The tolerance asked for.
\param max_iterations The iteration limit asked for.
\param time The path-variable value (recorded only when the system has a path variable).
\param result What NewtonRefine returned for these arguments.
\param start_ref Where `start` came from, as one reference of a path table's
       `start_points_came_from` says it ({"kind": "point_ref", "run", "index"}); empty when it
       came from outside the records, and then the filed start point is cited.
\return The run id.  Asking the same again records nothing new, and returns the same id.
*/
template <typename ComplexT>
std::string RecordRefinement(RecordsDirectory& out, System const& S, Vec<ComplexT> const& start,
                             NumErrorT tolerance, unsigned max_iterations, ComplexT const& time,
                             algorithm::NewtonRefineResult<ComplexT> const& result,
                             boost::json::object start_ref = {})
{
    auto const start_text = StartPointsAsJson(std::vector<Vec<ComplexT>>{start});
    auto const system_digest = S.ContentDigest().Hex();

    boost::json::object ask;
    ask["op"] = "refine";
    ask["method"] = result.least_squares ? "gauss_newton" : "newton";   // Gauss-Newton when overdetermined
    ask["computed_by"] = ComputedBy();
    ask["system"] = system_digest;
    ask["start"] = detail::Sha256(start_text).Hex();
    if (S.HavePathVariable())
        ask["time"] = EncodeComplexScalar(time);
    ask["tolerance"] = ExactDoubleText(tolerance);
    ask["max_iterations"] = static_cast<std::int64_t>(max_iterations);
    auto const run = detail::Sha256(boost::json::serialize(ask)).Hex().substr(0, 16);

    boost::json::array variables, user_variables;
    auto const& homogenizers = S.HomogenizingVariables();
    for (auto const& v : S.Variables())
    {
        variables.push_back(boost::json::value(v->name()));
        if (std::find(homogenizers.begin(), homogenizers.end(), v) == homogenizers.end())
            user_variables.push_back(boost::json::value(v->name()));
    }

    // the start point is filed before the run's file names it
    auto const start_id = out.PutDefinition(start_text, "start_points");
    if (start_ref.empty())
        start_ref = {{"kind", "given_ref"}, {"given", start_id}, {"index", 0}};

    // its path table: one path, from the one start point, which came from where start_ref says
    PathTable table;
    table.num_paths = 1;
    table.start_points = start_id;
    table.start_points_came_from = {{"kind", "point_refs"}, {"refs", boost::json::array{start_ref}}};
    bool const never_asked = out.EnsureRunFile(run,
        {{"kind", "header"}, {"schema", RecordSchemaVersion}, {"run", run}, {"ask", ask},
         {"producer", ProducerInfo()}, {"variables", variables}, {"variables_user", user_variables},
         {"lines_described_in", LinesDescriptionFileName}},
        PathTableLines(table));
    if (!never_asked && out.HasRun(run))
        return run;

    if (!out.HasDefinition(system_digest, "systems"))
        out.PutDefinition(SystemEncodingAsJson(S.CanonicalEncodingText(), system_digest, io::SystemPartsJson(S)),
                          "systems", system_digest);

    // the refinement's one row: what it computed, and its endpoint in the user's coordinates
    boost::json::object row;
    row["path_index"] = 0;
    row["status"] = CoarsePathStatus(result.code);
    row["success_code"] = CanonicalName(result.code);
    row["success_code_number"] = static_cast<std::int64_t>(result.code);
    row["endpoint"] = EncodePoint(result.point);
    row["endpoint_user"] = EncodePoint(homogenizers.empty() ? result.point : S.DehomogenizePoint(result.point));
    boost::json::array steps;
    for (auto const s : result.step_norms)
        steps.push_back(boost::json::value(ExactDoubleText(s)));
    row["step_norms"] = steps;
    row["accuracy_estimate_user_coords"] = ExactDoubleText(result.achieved);
    row["precision_digits"] = static_cast<std::int64_t>(result.precision);
    row["function_residual"] = ExactDoubleText(result.function_residual);
    boost::json::array fields, values;
    for (auto const& field : row)
    {
        fields.emplace_back(field.key());
        values.push_back(field.value());
    }
    out.EnsurePathsFile(run, {{"kind", "fields"}, {"schema", RecordSchemaVersion}, {"run", run},
                              {"rows", "refine"}, {"fields", fields}});
    out.AppendPathRow(run, values);

    out.Append({{"kind", "run"},
                {"schema", RecordSchemaVersion},
                {"when", TimeStampNow()},
                {"run", run},
                {"op", "refine"},
                {"producer", ProducerInfo()},
                {"ask", ask},
                {"target_digest", system_digest},
                {"variables", variables},
                {"variables_user", user_variables},
                {"num_paths", 1},
                {"start_points", start_id},
                {"run_file", RecordsDirectory::RunFileName(run)},
                {"paths_file", RecordsDirectory::PathsFileName(run)}});
    return run;
}

} // namespace records
} // namespace bertini
