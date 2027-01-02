//This file is part of Bertini 2.
//
//answers.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//answers.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with answers.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file answers.cpp

\brief The answers of a recorded solve: the thresholds as they are written, finding the answers that
count in a run's file, and the words that say what each line of a run's file holds.
*/

#include "bertini2/records/answers.hpp"
#include "bertini2/records/solver_recording.hpp"

namespace bertini {
namespace records {

namespace {

    /// Whether a line of a run's file is of a kind.
    bool IsOfKind(boost::json::object const& line, char const* kind)
    {
        auto const* k = line.if_contains("kind");
        return k && k->is_string() && k->get_string() == kind;
    }

    /// A kind of line and what its fields mean.
    boost::json::object Kind(char const* is, boost::json::object fields)
    {
        return {{"is", is}, {"fields", std::move(fields)}};
    }

} // unnamed namespace


boost::json::object ThresholdsAsJson(algorithm::PostProcessingConfig const& thresholds, double final_tolerance)
{
    return {{"final_tolerance", ExactDoubleText(final_tolerance)},
            {"same_point_tolerance_multiplier", ExactDoubleText(thresholds.same_point_tolerance_multiplier)},
            {"condition_number_threshold", ExactDoubleText(thresholds.condition_number_threshold)},
            {"endpoint_finite_threshold", ExactDoubleText(thresholds.endpoint_finite_threshold)},
            {"real_threshold", ExactDoubleText(thresholds.real_threshold)}};
}


std::optional<RecordedAnswers> LastAnswers(std::vector<boost::json::object> const& run_file)
{
    std::optional<std::size_t> last;
    for (std::size_t ii = 0; ii < run_file.size(); ++ii)
        if (IsOfKind(run_file[ii], AnswersLineKind))
            last = ii;
    if (!last)
        return std::nullopt;

    RecordedAnswers answers;
    answers.header = run_file[*last];
    auto const* num_targets = answers.header.if_contains("num_targets");
    if (!num_targets || !num_targets->is_number())
        return std::nullopt;
    auto const expected = boost::json::value_to<std::size_t>(*num_targets);
    for (std::size_t ii = *last + 1; ii < run_file.size() && answers.targets.size() < expected; ++ii)
        if (IsOfKind(run_file[ii], TargetLineKind))
            answers.targets.push_back(run_file[ii]);
    if (answers.targets.size() != expected)
        return std::nullopt;
    return answers;
}


boost::json::object WhatEachLineOfARunsFileSays()
{
    char const* const a_number = "Numbers are exact text: a double as %.17g decimal, nan, inf or -inf; a multiprecision "
                                 "number at its full digits; a complex number as [real, imaginary, digits].";
    return {
        {"numbers", a_number},
        {"header", Kind("the first line: what the file is, the ask, and who wrote it", {
            {"schema", "the record format"},
            {"run", "the run id: the first 16 hex digits of the SHA-256 of the ask's compact JSON text"},
            {"ask", "what was asked: the operation, everything its work runs with, and for a solve the seed"},
            {"producer", "the software that wrote the file"},
            {"variables", "the names of the solver's coordinates, in order"},
            {"variables_user", "the names of the user's coordinates, in order: a solution's point is in these"},
            {"start_system", "for a zero-dimensional solve of a system, the kind of start system it built: the target it tracked, the start system and the homotopy are built again from the ask's target, this kind and its seed, and none is filed"},
            {"tracked_target", "for a solve of a homotopy given as a system, the digest of the system the endpoints are judged against"},
            {"lines_described_in", "the file at the top of the records directory that says what every kind of line and every field means: this description"}})},
        {"gamma", Kind("gamma of a solve of a family's parameter homotopy", {
            {"as_stated", "none, random, or the stated number's canonical text"},
            {"value", "the number the solve used, as its canonical text"},
            {"value_exact", "its real and imaginary parts as exact decimals or fractions p/q"}})},
        {"parameter_values", Kind("one distinct set of parameter values some path starts or ends at", {
            {"place", "the set's place, counted from 0, by which other lines name it"},
            {"digest", "the SHA-256 of the values' canonical text"},
            {"values", "symbols: each parameter by name, as [real, imaginary] exact text; slices: each slice-valued parameter and its coefficients"}})},
        {"homotopy", Kind("one distinct pair of start values and target values some path runs between", {
            {"place", "the homotopy's place, counted from 0"},
            {"start_values", "the place of its start values"},
            {"target_values", "the place of its target values"},
            {"adaptive_precision_bounds", "the bounds worked out for it, at adaptive precision"}})},
        {"path_table", Kind("what each path runs with: its start point, its homotopy and its random stream key", {
            {"num_paths", "how many paths the run has"},
            {"start_points", "the definition under definitions/start_points/ holding the distinct start points, when the points are filed"},
            {"start_points_came_from", "start_system (the points of the start system the ask builds again, none filed), start_label (the start system's points, filed), given_ref (points the user gave), point_refs (one reference for each path), or solutions_of_a_run (the solutions of an earlier run, in its answers; with digits when its doubles were given as multiprecision numbers of that many digits)"},
            {"columns", "the entries of a row: start_point (its place among the start points, or its solution's index), homotopy, random_stream_key"},
            {"every_path", "when present, the whole table: each column as one number for every path, or index for each path's own index"},
            {"num_pieces", "otherwise, how many path_table_piece lines follow"}})},
        {"path_table_piece", Kind("some rows of the path table, in path order", {
            {"first_path", "the index of the path of the first row"},
            {"rows", "one row for each path, the entries of the columns"}})},
        {"midpath", Kind("the crossing check at the endgame boundary", {
            {"run", "the run id"},
            {"passed", "whether no crossing was left"},
            {"num_crossings_detected", "how many paths the first check flagged"},
            {"num_resolve_attempts", "how many rounds of tracking again there were"},
            {"crossed_path_indices", "the paths the first check flagged"},
            {"crossing_detected", "every path some check found at the same point as another"},
            {"num_times_tracked_again", "pairs [path, how many times it was tracked again]"},
            {"crossing_unresolved", "the paths the last check still found"}})},
        {"answers", Kind("the start of the answers, written when every path has finished and the checks have run; the last answers count", {
            {"run", "the run id"},
            {"thresholds", "the thresholds the verdicts used: the tolerance the endpoints were computed to, and the postprocessing settings"},
            {"num_paths", "how many paths the run has"},
            {"num_path_rows", "how many rows the paths file had when these answers were written: later rows are not answered by them"},
            {"paths_by_ending", "how many paths ended at a solution, at a nonsolution, at infinity, or failed"},
            {"num_solutions", "how many distinct finite solutions there are"},
            {"is_complete", "whether no path failed and no crossing was left unresolved"},
            {"num_targets", "how many target lines follow"}})},
        {"target", Kind("the solutions of one target, the targets in order of their first path", {
            {"place", "the target's place among the targets, counted from 0"},
            {"parameter_values", "the place of the target's values among the parameter_values lines; absent for a system with no parameters"},
            {"solutions", "each with index (its place among the run's solutions), point (in variables_user), multiplicity, is_real, "
                          "is_singular, condition_number_user_coords, accuracy_estimate_user_coords, paths (those that ended there, in "
                          "path order) and representative (the path whose endpoint is the point)"},
            {"paths_with_no_solution", "by how they ended: infinite and failed as lists of paths, nonsolution as groups of paths that "
                                       "ended at one point, each group's first path its representative"}})},
        {"fields", Kind("the first line of the paths file: what its rows are", {
            {"schema", "the record format"},
            {"run", "the run id"},
            {"rows", "path, for a row of each path of a solve, or refine, for the one row of a refinement"},
            {"fields", "the names of the fields of a row, in the order a row holds their values"}})},
        {"refinement_row", Kind("the one row of a refinement's paths file: what Newton's method, or Gauss-Newton's on an overdetermined system, computed from the one start point, the values in the order the file's first line names them", {
            {"path_index", "0, the refinement's one path"},
            {"status", "success, diverged or failed"},
            {"success_code", "how the refinement ended, by its fixed name"},
            {"success_code_number", "the same, as its number"},
            {"endpoint", "the refined point, in the solver's coordinates"},
            {"endpoint_user", "the refined point, in the user's coordinates"},
            {"step_norms", "the size of every step, in order"},
            {"accuracy_estimate_user_coords", "the size of the last step, but never less than the working precision can show; -1 when no step was taken"},
            {"precision_digits", "the digits every step was computed at"},
            {"function_residual", "the infinity norm of the system's functions at the refined point"}})},
        {"paths_file_row", Kind("a row of the paths file: what one path computed by itself, the values in the order the file's first line names them", {
            {"path_index", "the path's index"},
            {"status", "success, diverged or failed"},
            {"boundary_point", "the point at the endgame boundary, in the solver's coordinates"},
            {"endpoint", "the endpoint, in the solver's coordinates"},
            {"time_seconds", "the path's wall-clock time"},
            {"error_message", "the text of the arithmetic error that ended the path, empty otherwise"},
            {"pre_endgame.*", "every field of the track to the endgame boundary"},
            {"endgame.*", "every field of the endgame"}})}};
}

} // namespace records
} // namespace bertini
