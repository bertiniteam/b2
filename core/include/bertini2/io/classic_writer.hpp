//This file is part of Bertini 2.
//
//Bertini 2 is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//Bertini 2 is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with Bertini 2. If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2026 by Bertini2 developers
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file classic_writer.hpp

\brief Emit a System as the INPUT section of a Bertini 1 *classic* input file, and a whole file
from a system and settings.

The classic parser (io/parsing) reads Bertini 1 input files; this is its inverse.  Emitting a
`CONFIG ... END;\nINPUT ... END;` file lets the *same* problem be run in Bertini 1 for
cross-validation -- e.g. to check whether a path-crossing or a root count reproduces across
implementations (modulo each one's random start system).

The emitted text is round-trip-safe: parsing it back with bertini::System's classic constructor
yields an equivalent system.
*/

#pragma once

#include "bertini2/system/system.hpp"
#include "bertini2/function_tree/find.hpp"
#include "bertini2/io/classic_settings.hpp"

#include <ostream>
#include <sstream>
#include <iomanip>
#include <string>
#include <vector>

namespace bertini{
    namespace classic{

        /**
        \brief Emit the INPUT-section body of a system in classic syntax: the variable groups, any
        named subexpressions (as `name = expr;` subfunctions, defined before the functions that use
        them), and the functions (`function f0,f1,...;` then `f0 = ...;`).

        The system is written in user coordinates (ADR-0096): its variable groups in the order they
        were declared, so the text parses back with the same variable ordering, and its functions as
        the user wrote them.  A homogenized system is written as it was before homogenizing, without
        its homogenizing variables, and a patch is not written: both belong to the internal
        coordinates a solver works in, which classic syntax does not express.  Parsing the text back
        gives the system in user coordinates; `System::CanonicalEncodingText` keeps the internal form.

        No `INPUT`/`END;` wrapper -- ClassicInputFile adds that.  Functions are named `f0, f1, ...`
        positionally (Bertini 2 functions carry no user name after parsing).

        \throws InvalidOperation if functions were added after the system was homogenized, so that
        its form in user coordinates is not known.  \see System::NaturalFunctionsInUserCoordinates.
        */
        inline void EmitSystem(std::ostream& out, System const& sys)
        {
            auto const functions = sys.NaturalFunctionsInUserCoordinates();

            auto emit_group = [&out](char const* keyword, VariableGroup const& grp){
                out << keyword << " ";
                for (size_t i = 0; i < grp.size(); ++i)
                    out << (i ? ", " : "") << *grp[i];
                out << ";\n";
            };
            size_t affine = 0, projective = 0, ungrouped = 0;
            for (auto const kind : sys.VariableGroupDeclarationOrder())
                switch (kind)
                {
                    case VariableGroupType::Affine:
                        emit_group("variable_group", sys.VariableGroups()[affine++]); break;
                    case VariableGroupType::Homogeneous:
                        emit_group("hom_variable_group", sys.HomVariableGroups()[projective++]); break;
                    case VariableGroupType::Ungrouped:
                        out << "variable " << *sys.UngroupedVariables()[ungrouped++] << ";\n"; break;
                }

            // a homotopy is a system too: its path variable must be declared, or the functions that
            // use it do not parse back and the file does not round-trip (b2#366)
            if (sys.HavePathVariable())
                out << "pathvariable " << *sys.GetPathVariable() << ";\n";


            // Named subexpressions are not stored separately; they are discovered inside the function
            // trees (nested ones included).  Emit each as `name = expr;` before the functions, the way
            // the classic parser expects a subfunction to be defined ahead of its use.
            {
                std::vector<std::shared_ptr<const node::Node>> roots(functions.begin(), functions.end());
                for (auto const& ne : node::Find<node::NamedExpression>(roots))
                    out << ne->name() << " = " << ne->EntryNode() << ";\n";
            }

            out << "function ";
            for (size_t i = 0; i < functions.size(); ++i)
                out << (i ? ", " : "") << "f" << i;
            out << ";\n";
            for (size_t i = 0; i < functions.size(); ++i)
                out << "f" << i << " = " << functions[i] << ";\n";
        }

        /// \brief The INPUT-section body as a string.  \see EmitSystem.
        inline std::string SystemToClassic(System const& sys)
        {
            std::ostringstream ss;
            EmitSystem(ss, sys);
            return ss.str();
        }


        /**
        \brief Write the two settings of a classic file that are its system's: the coefficient bound
        and the degree bound, which adaptive precision reads.

        A system that is not polynomial has no degree bound, and asking for one throws.  The
        setting is then left out, with a comment saying why, rather than given a made-up number:
        "this is what Bertini 1 would read, if it could" is still a useful thing to look at.
        \param w The writer.
        \param sys The system the file solves, in user coordinates.
        */
        inline void WriteSystemBounds(ClassicSettingsWriter& w, System const& sys)
        {
            using N = ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>;
            w(N::coefficient_bound, static_cast<double>(sys.CoefficientBound<complex_dbl>()));
            if (sys.IsPolynomial())
                w(N::degree_bound, static_cast<double>(sys.DegreeBound()));
            else
                w.Comment(std::string(N::degree_bound) + ": omitted -- this system is not polynomial, so it has none");
        }

        /// \cond
        namespace detail_writer {
            template<typename HolderT, typename... ConfigTs>
            void WriteConfigsOf(ClassicSettingsWriter& w, HolderT const& holder, bertini::detail::TypeList<ConfigTs...>)
            {
                // the fixed precision is written by the solver, which knows what it means for its kind
                auto write = [&](auto const& config){
                    if constexpr (!std::is_same<std::decay_t<decltype(config)>, tracking::FixedPrecisionConfig>::value)
                        WriteClassic(w, config);
                };
                (write(holder.template Get<ConfigTs>()), ...);
            }
        }
        /// \endcond

        /**
        \brief A solver's settings as a classic `CONFIG` body: every setting of its own, its
        tracker's and its endgame's configs that has a classic name, and the choices its types make
        (`tracktype`, `mptype`, `endgamenum`).

        Written from the configs the solver holds, never from numbers typed in here, so the text
        describes the solve the solver would run (#613).  Settings with no classic name are not
        written; the coefficient and degree bounds are the system's (`ClassicInputFile`).

        \param solver A zero-dimensional solver (a `HomotopySolver`).
        \return The settings, one `name: value;` to a line, with no `CONFIG`/`END;` around them.
        */
        template<typename SolverT>
        std::string SolverToClassicConfig(SolverT const& solver)
        {
            using TrackerT = typename SolverT::TrackerT;
            using EndgameT = typename SolverT::EndgameT;
            using TrackerTraitsT = tracking::TrackerTraits<TrackerT>;

            std::ostringstream out;
            ClassicSettingsWriter w(out);

            w.Comment("what is solved, and how");
            WriteClassic(w, algorithm::classic::AlgoChoice::ZeroDim);
            WriteClassic(w, TrackerTraitsT::IsAdaptivePrec ? tracking::PrecisionType::Adaptive
                            : std::is_same<typename TrackerTraitsT::BaseComplexT, complex_dbl>::value
                                ? tracking::PrecisionType::Fixed
                                : tracking::PrecisionType::FixedMultiple);
            std::string const endgame_name = endgame::AlgoTraits<EndgameT>::kRecordName;
            if (endgame_name == "powerseries")
                WriteClassic(w, algorithm::classic::EndgameChoiceConfig{algorithm::classic::EndgameChoice::PowerSeries});
            else if (endgame_name == "cauchy")
                WriteClassic(w, algorithm::classic::EndgameChoiceConfig{algorithm::classic::EndgameChoice::Cauchy});
            else
                throw std::invalid_argument("SolverToClassicConfig: the endgame '" + endgame_name
                                            + "' has no classic endgamenum");

            w.Comment("the solve's");
            detail_writer::WriteConfigsOf(w, solver, typename SolverT::Config::UsedConfigs{});
            w.Comment("the tracker's");
            detail_writer::WriteConfigsOf(w, solver.GetTracker(), typename TrackerTraitsT::NeededConfigs{});
            // A fixed-multiple solve runs at its tracker's precision, or, unset (0), at the solve's
            // initial precision.  A double-precision solve has no precision to choose.
            if constexpr (!TrackerTraitsT::IsAdaptivePrec
                          && !std::is_same<typename TrackerTraitsT::BaseComplexT, complex_dbl>::value)
            {
                tracking::FixedPrecisionConfig fixed = solver.GetTracker().template Get<tracking::FixedPrecisionConfig>();
                if (fixed.precision == 0)
                    fixed.precision = solver.template Get<algorithm::ZeroDimConfig>().initial_precision;
                WriteClassic(w, fixed);
            }
            w.Comment("the endgame's");
            detail_writer::WriteConfigsOf(w, solver.GetEndgame(), typename endgame::AlgoTraits<EndgameT>::NeededConfigs{});
            return out.str();
        }

        /**
        \brief A whole Bertini 1 classic input file: `CONFIG ... END;` then `INPUT ... END;`.

        The settings come from whoever holds them -- a solver writes its own
        (`SolverToClassicConfig`) -- and are never typed in here.  The system's coefficient and
        degree bounds are added to them, since they belong to the file's system
        (`WriteSystemBounds`).
        \param sys The system, written in user coordinates.  \see EmitSystem.
        \param settings Classic settings, one `name: value;` to a line, such as
        `SolverToClassicConfig` writes; empty for Bertini 1's defaults.
        \return The text of the file.
        */
        inline std::string ClassicInputFile(System const& sys, std::string const& settings)
        {
            std::ostringstream out;
            out << "CONFIG\n" << settings;
            if (!settings.empty() && settings.back() != '\n')
                out << "\n";
            ClassicSettingsWriter w(out);
            WriteSystemBounds(w, sys);
            out << "END;\n\nINPUT\n";
            EmitSystem(out, sys);
            out << "END;\n";
            return out.str();
        }
    } // namespace classic
} // namespace bertini
