//This file is part of Bertini 2.
//
//what_each_path_runs_with.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//what_each_path_runs_with.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with what_each_path_runs_with.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file what_each_path_runs_with.cpp

\brief Writing and reading the lines of a run's file that say what each path runs with.
*/

#include "bertini2/records/what_each_path_runs_with.hpp"
#include "bertini2/records/load_system.hpp"
#include "bertini2/records/answers.hpp"
#include "bertini2/records/solver_recording.hpp"
#include "bertini2/common/error.hpp"

#include <algorithm>
#include <functional>
#include <map>

namespace bertini {
namespace records {

namespace {

    /// The lines of a run's file of one kind, in file order.
    std::vector<boost::json::object const*> LinesOfKind(std::vector<boost::json::object> const& run_file, char const* kind)
    {
        std::vector<boost::json::object const*> lines;
        for (auto const& line : run_file)
            if (auto const* k = line.if_contains("kind"); k && k->is_string() && k->get_string() == kind)
                lines.push_back(&line);
        return lines;
    }

    /// A member of a line, or a ParseError that names it.
    boost::json::value const& Member(boost::json::object const& line, char const* name)
    {
        auto const* member = line.if_contains(name);
        if (!member)
            throw ParseError(std::string("a line of kind `") + std::string(line.at("kind").as_string())
                             + "` of a run's file has no `" + name + "`");
        return *member;
    }

    /// A count or an index held by a member of a line.
    std::size_t IndexMember(boost::json::object const& line, char const* name)
    {
        auto const& member = Member(line, name);
        if (!member.is_number())
            throw ParseError(std::string("the member `") + name + "` of a line of a run's file is a number");
        return member.to_number<std::size_t>();
    }

} // unnamed namespace


std::string GammaAsStated(Gamma const& gamma)
{
    if (gamma.IsNone())
        return "none";
    if (gamma.IsRandom())
        return "random";
    return gamma.StatedValue().CanonicalText();
}


Gamma GammaFromWhatWasStated(std::string const& as_stated)
{
    if (as_stated == "none")
        return Gamma::None();
    if (as_stated == "random")
        return Gamma::Random();
    return Gamma::Value(ExactNumber::FromCanonicalText(as_stated));
}


boost::json::object GammaLine(Gamma const& as_stated, std::optional<ExactNumber> const& value)
{
    boost::json::object line{{"kind", GammaLineKind}, {"as_stated", GammaAsStated(as_stated)}};
    if (value)
    {
        line["value"] = value->CanonicalText();
        auto const parts = value->ExactParts();
        line["value_exact"] = boost::json::array{boost::json::value(parts.first), boost::json::value(parts.second)};
    }
    return line;
}


boost::json::object ParameterValuesLine(std::size_t place, ParameterValues const& values, std::string const& digest_hex)
{
    return {{"kind", ParameterValuesLineKind},
            {"place", static_cast<std::uint64_t>(place)},
            {"digest", digest_hex},
            {"values", values.AsJson()}};
}


boost::json::object HomotopyLine(std::size_t place, std::size_t start_values, std::size_t target_values,
                                 boost::json::value const& adaptive_precision_bounds)
{
    boost::json::object line{{"kind", HomotopyLineKind},
                             {"place", static_cast<std::uint64_t>(place)},
                             {"start_values", static_cast<std::uint64_t>(start_values)},
                             {"target_values", static_cast<std::uint64_t>(target_values)}};
    if (!adaptive_precision_bounds.is_null())
        line["adaptive_precision_bounds"] = adaptive_precision_bounds;
    return line;
}


std::vector<boost::json::object> PathTableLines(PathTable const& table)
{
    // each column as a function of the path, in the order of `columns`
    std::vector<std::pair<std::string, std::function<std::uint64_t(std::size_t)>>> columns;
    columns.emplace_back("start_point", [&table](std::size_t path){ return table.StartPointOfPath(path); });
    if (table.is_of_a_parameter_homotopy)
        columns.emplace_back("homotopy", [&table](std::size_t path){ return table.HomotopyOfPath(path); });
    if (!table.random_stream_keys.empty())
        columns.emplace_back("random_stream_key", [&table](std::size_t path){ return table.random_stream_keys[path]; });

    boost::json::object first{{"kind", PathTableLineKind},
                              {"num_paths", static_cast<std::uint64_t>(table.num_paths)}};
    if (!table.start_points.empty())
        first["start_points"] = table.start_points;
    first["start_points_came_from"] = table.start_points_came_from;
    boost::json::array names;
    for (auto const& column : columns)
        names.emplace_back(column.first);
    first["columns"] = std::move(names);

    // a column is one number for every path, or each path's index, or neither
    boost::json::object every_path;
    bool is_said_in_one_line = true;
    for (auto const& [name, value] : columns)
    {
        bool is_the_index = true, is_one_number = true;
        for (std::size_t path = 0; path < table.num_paths && (is_the_index || is_one_number); ++path)
        {
            is_the_index = is_the_index && value(path) == path;
            is_one_number = is_one_number && value(path) == value(0);
        }
        if (is_the_index)
            every_path[name] = "index";
        else if (is_one_number)
            every_path[name] = value(0);
        else
            is_said_in_one_line = false;
    }

    std::vector<boost::json::object> lines;
    if (is_said_in_one_line)
    {
        first["every_path"] = std::move(every_path);
        lines.push_back(std::move(first));
        return lines;
    }

    auto const num_pieces = (table.num_paths + PathTableRowsInAPiece - 1) / PathTableRowsInAPiece;
    first["num_pieces"] = static_cast<std::uint64_t>(num_pieces);
    lines.push_back(std::move(first));
    for (std::size_t piece = 0; piece < num_pieces; ++piece)
    {
        auto const first_path = piece * PathTableRowsInAPiece;
        auto const end = std::min(table.num_paths, first_path + PathTableRowsInAPiece);
        boost::json::array rows;
        for (std::size_t path = first_path; path < end; ++path)
        {
            boost::json::array row;
            for (auto const& column : columns)
                row.emplace_back(column.second(path));
            rows.push_back(std::move(row));
        }
        lines.push_back({{"kind", PathTablePieceLineKind},
                         {"first_path", static_cast<std::uint64_t>(first_path)},
                         {"rows", std::move(rows)}});
    }
    return lines;
}


PathTable ReadPathTable(std::vector<boost::json::object> const& run_file)
{
    auto const firsts = LinesOfKind(run_file, PathTableLineKind);
    if (firsts.empty())
        throw ParseError("the run's file has no path table");
    auto const& first = *firsts.front();

    PathTable table;
    table.num_paths = IndexMember(first, "num_paths");
    if (auto const* start_points = first.if_contains("start_points"))
        table.start_points = std::string(start_points->as_string());
    table.start_points_came_from = Member(first, "start_points_came_from").as_object();

    std::vector<std::string> columns;
    for (auto const& name : Member(first, "columns").as_array())
        columns.emplace_back(name.as_string());
    table.is_of_a_parameter_homotopy = std::find(columns.begin(), columns.end(), "homotopy") != columns.end();
    bool const has_keys = std::find(columns.begin(), columns.end(), "random_stream_key") != columns.end();

    // every column of every path, filled from `every_path` or from the pieces
    std::map<std::string, std::vector<std::uint64_t>> values;
    for (auto const& name : columns)
        values[name].resize(table.num_paths);
    if (auto const* every_path = first.if_contains("every_path"))
    {
        for (auto const& name : columns)
        {
            auto const& said = every_path->as_object().at(name);
            for (std::size_t path = 0; path < table.num_paths; ++path)
                values[name][path] = said.is_string() ? path : said.to_number<std::uint64_t>();
        }
    }
    else
    {
        auto const num_pieces = IndexMember(first, "num_pieces");
        auto const pieces = LinesOfKind(run_file, PathTablePieceLineKind);
        if (pieces.size() < num_pieces)
            throw ParseError("the run's path table has " + std::to_string(num_pieces) + " pieces, and its file holds "
                             + std::to_string(pieces.size()));
        std::size_t num_rows_read = 0;
        for (std::size_t piece = 0; piece < num_pieces; ++piece)
        {
            auto const first_path = IndexMember(*pieces[piece], "first_path");
            auto const& rows = Member(*pieces[piece], "rows").as_array();
            for (std::size_t r = 0; r < rows.size(); ++r)
            {
                auto const path = first_path + r;
                if (path >= table.num_paths)
                    throw ParseError("the run's path table has a row for path " + std::to_string(path) + ", and the run "
                                     "has " + std::to_string(table.num_paths) + " paths");
                auto const& row = rows[r].as_array();
                if (row.size() != columns.size())
                    throw ParseError("a row of the run's path table has " + std::to_string(row.size())
                                     + " entries, and the table " + std::to_string(columns.size()) + " columns");
                for (std::size_t c = 0; c < columns.size(); ++c)
                    values[columns[c]][path] = row[c].to_number<std::uint64_t>();
                ++num_rows_read;
            }
        }
        if (num_rows_read != table.num_paths)
            throw ParseError("the run's path table has " + std::to_string(num_rows_read) + " rows for "
                             + std::to_string(table.num_paths) + " paths");
    }

    for (std::size_t path = 0; path < table.num_paths; ++path)
        if (values["start_point"][path] != path)
        {
            table.start_point_of_path.assign(values["start_point"].begin(), values["start_point"].end());
            break;
        }
    if (table.is_of_a_parameter_homotopy)
        for (std::size_t path = 0; path < table.num_paths; ++path)
            if (values["homotopy"][path] != 0)
            {
                table.homotopy_of_path.assign(values["homotopy"].begin(), values["homotopy"].end());
                break;
            }
    if (has_keys)
        table.random_stream_keys = values["random_stream_key"];
    return table;
}


std::optional<std::string> RunWhoseSolutionsAreTheStartPoints(PathTable const& table)
{
    auto const* kind = table.start_points_came_from.if_contains("kind");
    if (!kind || !kind->is_string() || kind->get_string() != "solutions_of_a_run")
        return std::nullopt;
    return std::string(table.start_points_came_from.at("run").as_string());
}


std::shared_ptr<start_system::UserStartSystem> SolutionsOfARunAsGiven(RecordsDirectory const& directory,
                                                                      std::string const& run_id,
                                                                      std::optional<unsigned> digits, System const& target)
{
    auto const run_file = directory.RunFile(run_id);
    if (run_file.empty())
        throw InvalidArgument("the paths of this run start at the solutions of run " + run_id + ", and that run's "
                              "file is not in the records directory " + directory.Root().string()
                              + ": put it back to track the run again");
    auto const answers = LastAnswers(run_file);
    if (!answers)
        throw InvalidArgument("the paths of this run start at the solutions of run " + run_id + ", and that run's "
                              "file holds no answers");
    std::map<std::size_t, boost::json::array const*> point_of_solution;
    for (auto const& target_line : answers->targets)
        for (auto const& solution : target_line.at("solutions").as_array())
            point_of_solution[boost::json::value_to<std::size_t>(solution.at("index"))] = &solution.at("point").as_array();
    for (auto const& [index, point] : point_of_solution)
        if (index >= point_of_solution.size())
            throw ParseError("the answers of run " + run_id + " do not number their solutions 0, 1, 2, and so on");

    bool const is_recorded_in_double = run_file.front().at("ask").as_object().at("tracker").as_string() == "double";
    if (!digits)
    {
        auto const as_recorded = [&](auto zero)
        {
            using C = decltype(zero);
            SampCont<C> points;
            for (auto const& [index, point] : point_of_solution)
                points.push_back(DecodePoint<C>(*point));
            return std::make_shared<start_system::UserStartSystem>(target, points);
        };
        return is_recorded_in_double ? as_recorded(complex_dbl{}) : as_recorded(complex_mp{});
    }
    if (!is_recorded_in_double)
        throw ParseError("the solutions of run " + run_id + " are multiprecision numbers, and a later run says they were "
                         "given to it as doubles made multiprecision");
    // doubles made multiprecision numbers at the digits they were given at, as a number made from a
    // double at the default precision is
    ScopedDefaultPrecision const at_the_digits_given(*digits);
    SampCont<complex_mp> points;
    for (auto const& [index, point] : point_of_solution)
    {
        auto const in_double = DecodePoint<complex_dbl>(*point);
        Vec<complex_mp> given(in_double.size());
        for (Eigen::Index ii = 0; ii < in_double.size(); ++ii)
            given(ii) = complex_mp(in_double(ii).real(), in_double(ii).imag());
        points.push_back(given);
    }
    return std::make_shared<start_system::UserStartSystem>(target, points);
}


std::shared_ptr<start_system::UserStartSystem> LoadStartPointsOfARun(RecordsDirectory const& directory,
                                                                     PathTable const& table, System const& target)
{
    if (auto const* kind = table.start_points_came_from.if_contains("kind"); kind && kind->is_string() && kind->get_string() == "start_system")
        throw InvalidArgument("the paths of this run start at the points of the start system its ask builds again, and "
                              "none is filed: track it again with a ZeroDimSolver made from its target, its kind of "
                              "start system and its settings, under its seed");
    auto const earlier_run = RunWhoseSolutionsAreTheStartPoints(table);
    if (!earlier_run)
        return LoadStartPoints(directory, table.start_points, target);
    std::optional<unsigned> digits;
    if (auto const* said = table.start_points_came_from.if_contains("digits"))
        digits = boost::json::value_to<unsigned>(*said);
    return SolutionsOfARunAsGiven(directory, *earlier_run, digits, target);
}


RecordedParameterHomotopy ReadRecordedParameterHomotopy(RecordsDirectory const& directory,
                                                        std::vector<boost::json::object> const& run_file)
{
    auto const headers = LinesOfKind(run_file, "header");
    if (headers.empty())
        throw ParseError("the run's file has no header");
    auto const& ask = Member(*headers.front(), "ask").as_object();
    auto const* digest = ask.if_contains("parameter_homotopy");
    if (!digest)
        throw ParseError("the run is not a solve of a family's parameter homotopy: its ask has no `parameter_homotopy`");

    auto const gammas = LinesOfKind(run_file, GammaLineKind);
    if (gammas.empty())
        throw ParseError("the run's file does not say gamma");
    auto const& gamma_line = *gammas.front();
    auto const as_stated = GammaFromWhatWasStated(std::string(Member(gamma_line, "as_stated").as_string()));
    std::optional<ExactNumber> gamma_value;
    if (auto const* value = gamma_line.if_contains("value"))
        gamma_value = ExactNumber::FromCanonicalText(std::string(value->as_string()));

    RecordedParameterHomotopy recorded{LoadParameterHomotopy(directory, std::string(digest->as_string()), as_stated),
                                       gamma_value, {}, {}, ask.contains("values_of_each_path")};
    auto const& family = recorded.homotopy.Family();
    for (auto const* line : LinesOfKind(run_file, ParameterValuesLineKind))
    {
        if (IndexMember(*line, "place") != recorded.values.size())
            throw ParseError("the sets of parameter values in a run's file are in the order of their places");
        recorded.values.push_back(ParameterValues::FromJson(Member(*line, "values").as_object(), family));
        if (recorded.values.back().ContentDigest().Hex() != std::string(Member(*line, "digest").as_string()))
            throw ParseError("the set of parameter values at place " + std::to_string(recorded.values.size() - 1)
                             + " of a run's file reads back with another digest than it was written with");
    }
    for (auto const* line : LinesOfKind(run_file, HomotopyLineKind))
    {
        if (IndexMember(*line, "place") != recorded.homotopies.size())
            throw ParseError("the homotopies in a run's file are in the order of their places");
        auto const start = IndexMember(*line, "start_values"), target = IndexMember(*line, "target_values");
        if (start >= recorded.values.size() || target >= recorded.values.size())
            throw ParseError("a homotopy in a run's file names a set of parameter values the file does not hold");
        recorded.homotopies.emplace_back(start, target);
    }
    return recorded;
}

} // namespace records
} // namespace bertini
