//This file is part of Bertini 2.
//
//answers.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//answers.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with answers.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file answers.hpp

\brief The answers of a recorded solve, the third part of its record (`b2rec/2`): the lines appended to
the run's file when every path has finished and the checks have run.

A header line, `{"kind":"answers",...}`, says the thresholds the verdicts used, how many paths ended
each way, how many solutions there are, whether the solve is complete, and how many target lines
follow it.  Then one line for each target, `{"kind":"target",...}`, holds that target's solutions in
the user's coordinates and its paths that gave no solution.  They are plain JSON, written so that a
reader without bertini2 can use them, and a file at the top of the records directory, which the header
of every run's file names, says what every kind of line and every field is (WhatEachLineOfARunsFileSays,
LinesDescriptionFileName).  A run's file with no answers is a run that did not
finish; when answers are appended again, the last ones count.

What is cheap to work out from what the run's file and its paths file hold is not in the answers;
what is costly is: the grouping of the endpoints into solutions.
*/

#pragma once

#include <optional>
#include <string>
#include <vector>

#include <boost/json.hpp>

#include "bertini2/nag_algorithms/common/config.hpp"

namespace bertini {
namespace records {

/// \brief The kind of the header line of a run's answers.
constexpr char AnswersLineKind[] = "answers";
/// \brief The kind of the line of a run's answers that holds one target's solutions.
constexpr char TargetLineKind[] = "target";

/**
\brief The thresholds the verdicts of a solve used, as its answers write them: every field of the
postprocessing config and the tolerance the endpoints were computed to, each as exact text
(ExactDoubleText).
\param thresholds The postprocessing config.
\param final_tolerance The tolerance the endpoints were computed to (the endgame's `final_tolerance`).
\return `{"final_tolerance", "same_point_tolerance_multiplier", "condition_number_threshold",
"endpoint_finite_threshold", "real_threshold"}`.
*/
boost::json::object ThresholdsAsJson(algorithm::PostProcessingConfig const& thresholds, double final_tolerance);

/**
\brief The last answers in a run's file: its last `answers` line and the target lines after it.
*/
struct RecordedAnswers
{
    boost::json::object header;                 ///< The `answers` line.
    std::vector<boost::json::object> targets;   ///< The `target` lines that follow it, in order.
};

/**
\brief The answers that count in a run's file: the last `answers` line and the `num_targets` target
lines after it.
\param run_file The lines of the run's file (RecordsDirectory::RunFile).
\return The answers; empty when the file has none, or when the last ones are not whole (a kill while
they were written), since answers older than the last were written for other rows.
*/
std::optional<RecordedAnswers> LastAnswers(std::vector<boost::json::object> const& run_file);

/**
\brief What every kind of line of a run's file, and every field of each, means, in words, so that a
run's files explain themselves to a reader without bertini2.  It also says what the paths file's lines
hold.  It is written once for a records directory, in the file LinesDescriptionFileName at its top,
which the header of every run's file names in `lines_described_in`.
\return An object with `numbers`, how numbers are written, one member for each kind of line, and one
for the paths file's rows.
*/
boost::json::object WhatEachLineOfARunsFileSays();

} // namespace records
} // namespace bertini
