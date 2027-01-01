//This file is part of Bertini 2.
//
//what_each_path_runs_with.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//what_each_path_runs_with.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with what_each_path_runs_with.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file what_each_path_runs_with.hpp

\brief The lines of a run's file, after its header, that say what each path of a solve runs with
(`b2rec/2`): gamma, the distinct sets of parameter values, the distinct homotopies and the path
table.  They are written before the first path runs, so any path can be tracked again from the
records alone (ADR-0088), and read back to track it again.

A solve of a family's parameter homotopy writes all four kinds.  Any other solve writes only the
path table, which has no column of homotopies.
*/

#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <boost/json.hpp>

#include "bertini2/records/records_directory.hpp"
#include "bertini2/system/exact_number.hpp"
#include "bertini2/system/gamma.hpp"
#include "bertini2/system/parameter_homotopy.hpp"
#include "bertini2/system/parameter_values.hpp"

namespace bertini {
namespace records {

/// \brief The kind of the line that says gamma, as stated and its value.
constexpr char GammaLineKind[] = "gamma";
/// \brief The kind of a line that holds one distinct set of parameter values.
constexpr char ParameterValuesLineKind[] = "parameter_values";
/// \brief The kind of a line that says one distinct homotopy: a pair of start values and target values.
constexpr char HomotopyLineKind[] = "homotopy";
/// \brief The kind of the first line of the path table.
constexpr char PathTableLineKind[] = "path_table";
/// \brief The kind of a line that holds some rows of the path table.
constexpr char PathTablePieceLineKind[] = "path_table_piece";
/// \brief The most rows of the path table one line holds.
constexpr std::size_t PathTableRowsInAPiece = 4096;

/**
\brief Gamma as it was stated: `none`, `random`, or for a stated number its canonical text
(ExactNumber::CanonicalText).  What a solve's ask holds in its slot `gamma`.
\param gamma The gamma.
\return The text.
*/
std::string GammaAsStated(Gamma const& gamma);

/**
\brief The gamma that GammaAsStated wrote.
\param as_stated The text.
\return `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.
\throws ParseError if the text is none of these.
*/
Gamma GammaFromWhatWasStated(std::string const& as_stated);

/**
\brief The line that says gamma: `{"kind":"gamma","as_stated":...}`, and when there is a value (a
stated one, or one drawn for the solve) `value`, its canonical text, and `value_exact`, its real
and imaginary parts as ExactNumber::ExactParts writes them.
\param as_stated The gamma the homotopy was built with.
\param value The number the solve used; empty for `Gamma::None()`.
\return The line.
*/
boost::json::object GammaLine(Gamma const& as_stated, std::optional<ExactNumber> const& value);

/**
\brief The line that holds one distinct set of parameter values:
`{"kind":"parameter_values","place":i,"digest":...,"values":...}`, where `digest` is the
ContentDigest() of the values, as hex, and `values` is ParameterValues::AsJson().
\param place The set's place in the run's list of sets, counted from 0.
\param values The values.
\param digest_hex Their ContentDigest(), as hex.
\return The line.
*/
boost::json::object ParameterValuesLine(std::size_t place, ParameterValues const& values, std::string const& digest_hex);

/**
\brief The line that says one distinct homotopy:
`{"kind":"homotopy","place":h,"start_values":i,"target_values":j}`, with
`adaptive_precision_bounds` when the solve is at adaptive precision.
\param place The homotopy's place in the run's list of homotopies, counted from 0.
\param start_values The place of its start values in the run's list of sets.
\param target_values The place of its target values.
\param adaptive_precision_bounds The bounds worked out for it, as the records write them; null at fixed precision.
\return The line.
*/
boost::json::object HomotopyLine(std::size_t place, std::size_t start_values, std::size_t target_values,
                                 boost::json::value const& adaptive_precision_bounds);

/**
\brief The path table of a run: what each path starts from, the homotopy it runs on, and its key.
*/
struct PathTable
{
    std::size_t num_paths = 0;                        ///< How many paths the run has.
    std::string start_points;                         ///< The definition under `start_points/` that holds the run's start points.
    boost::json::object start_points_came_from;       ///< Where the start points came from: `{"kind":"start_label"}`, `{"kind":"given_ref","given":...}` or `{"kind":"point_refs","refs":[...]}`.
    bool is_of_a_parameter_homotopy = false;          ///< Whether the run is a solve of a family's parameter homotopy, whose table has a column of homotopies.
    std::vector<std::size_t> start_point_of_path;     ///< Each path's start point, its place among the run's start points; empty when path `i` starts at point `i`.
    std::vector<std::size_t> homotopy_of_path;        ///< Each path's homotopy, its place among the run's homotopies; empty when every path runs on homotopy 0.
    std::vector<std::uint64_t> random_stream_keys;    ///< Each path's random stream key; empty when no key was assigned and each path's key is its index.

    /// \brief A path's start point.
    /// \param path The path's index.
    /// \return Its place among the run's start points.
    std::size_t StartPointOfPath(std::size_t path) const { return start_point_of_path.empty() ? path : start_point_of_path[path]; }
    /// \brief A path's homotopy.
    /// \param path The path's index.
    /// \return Its place among the run's homotopies.
    std::size_t HomotopyOfPath(std::size_t path) const { return homotopy_of_path.empty() ? 0 : homotopy_of_path[path]; }
};

/**
\brief The lines of a path table.

The first, `{"kind":"path_table",...}`, holds `num_paths`, `start_points`,
`start_points_came_from`, and `columns`, the names of a row's entries: `start_point`, then
`homotopy` for a solve of a parameter homotopy, then `random_stream_key` when keys were assigned.
When every column is, for every path, either one number or the path's index, that line says so
with `every_path`, an object that gives each column the number or the word `index`, and is the
whole table: so a solve of one start and one target whose path `i` starts at point `i` says it in
one line.  Otherwise it holds `num_pieces`, and that many lines
`{"kind":"path_table_piece","first_path":p,"rows":[[...],...]}` follow, each of at most
PathTableRowsInAPiece rows, in path order.

\param table The table.
\return The lines.
*/
std::vector<boost::json::object> PathTableLines(PathTable const& table);

/**
\brief Read the path table of a run from the lines of its file.
\param run_file The lines of the run's file (RecordsDirectory::RunFile).
\return The table.
\throws ParseError if the file has no path table, or the table is not whole.
*/
PathTable ReadPathTable(std::vector<boost::json::object> const& run_file);

/**
\brief What the run's file of a solve of a family's parameter homotopy says each path runs with,
beside the path table, with the parameter homotopy made again from its definition.
*/
struct RecordedParameterHomotopy
{
    ParameterHomotopy homotopy;                                    ///< The parameter homotopy, made again (LoadParameterHomotopy) with gamma as stated: no start and target, and a random gamma not given its value.
    std::optional<ExactNumber> gamma_value;                        ///< The gamma the solve used, stated or drawn; empty for `Gamma::None()`.
    std::vector<ParameterValues> values;                           ///< The distinct sets of parameter values, in their places.
    std::vector<std::pair<std::size_t, std::size_t>> homotopies;   ///< For each distinct homotopy, the places of its start values and its target values.
    bool is_a_solve_with_values_for_each_path = false;             ///< Whether the solve gave each path its own values (its ask has `values_of_each_path`), rather than one start and one target for all.
};

/**
\brief Read what the run's file of a solve of a family's parameter homotopy says, and make the
parameter homotopy again from its definition in the directory.
\param directory The records directory.
\param run_file The lines of the run's file (RecordsDirectory::RunFile).
\return What the file says.
\throws ParseError if the run is not a solve of a parameter homotopy, or a line is missing or
        does not have its shape; and as LoadParameterHomotopy does.
*/
RecordedParameterHomotopy ReadRecordedParameterHomotopy(RecordsDirectory const& directory,
                                                        std::vector<boost::json::object> const& run_file);

} // namespace records
} // namespace bertini
