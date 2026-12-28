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

\brief Emit a System (and, with a config, a whole solve) as a Bertini 1 *classic* input file.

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
#include "bertini2/trackers/config.hpp"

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

        No `INPUT`/`END;` wrapper -- WriteClassicInput adds that.  Functions are named `f0, f1, ...`
        positionally (Bertini 2 functions carry no user name after parsing).

        A system's parameters are written as a `parameter` declaration with no defining line, which
        parses back as the same parameters.

        \throws InvalidOperation if functions were added after the system was homogenized, so that
        its form in user coordinates is not known.  \see System::NaturalFunctionsInUserCoordinates.
        \throws InvalidOperation if a parameter of the system has a value, which classic text
        cannot say.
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

            // A parameter is declared and never defined, which is how Bertini 1 writes the
            // parameters of a parameter homotopy, and how the parser reads one back.  Classic text
            // has no place for a parameter's value, so a system some of whose parameters have
            // values is not written: what would parse back is the family, not this member.
            if (sys.NumParameters() > 0)
            {
                for (auto const& p : sys.Parameters())
                    if (sys.HasParameterValue(p))
                        throw InvalidOperation("classic text cannot say that the parameter '" + p->name()
                            + "' has a value: it has no place for one.  Write the system as it was before "
                              "its parameters were given values");
                emit_group("parameter", sys.Parameters());
            }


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
        \brief Tracking / precision settings to emit in the CONFIG section, in Bertini 1 terms.

        Defaults mirror Bertini 2's defaults for an adaptive zero-dim solve, so the emitted file runs
        the *same* problem with the *same* knobs in Bertini 1 (the random start system aside).
        */
        struct ClassicWriteOptions
        {
            int           tracktype              = 0;      ///< 0 = zero-dimensional solve
            int           mptype                 = 2;      ///< 0 double, 1 fixed-multiple, 2 adaptive
            int           odepredictor           = 5;      ///< 5 = RKF45 (the Bertini 2 default)
            double        tracktolbeforeeg        = 1e-5;  ///< Newton tolerance before the endgame
            double        tracktolduringeg        = 1e-6;  ///< Newton tolerance during the endgame
            double        finaltol                = 1e-11; ///< final tracking tolerance
            // step-size cadence -- governs how aggressively a path may take a big step (i.e. jump),
            // so it must be controlled for a fair crossing-rate comparison against Bertini 1.
            double        maxstepsize             = 0.1;   ///< MaxStepSize (B2 SteppingConfig default 1/10)
            double        stepsuccessfactor       = 2.0;   ///< StepSuccessFactor (B2 default 2)
            double        stepfailfactor          = 0.5;   ///< StepFailFactor (B2 default 1/2)
            unsigned      stepsforincrease         = 5;     ///< StepsForIncrease (B2 default 5)
            unsigned long maxnumbersteps          = 100000;///< MaxNumberSteps (B2 default 1e5)
            unsigned      maxnewtonits             = 2;     ///< MaxNewtonIts (B2 default 2)
            unsigned      maxcrossedpathresolves   = 2;     ///< endgame-boundary crossed-path re-track attempts
        };

        /**
        \brief Map a Bertini 2 `Predictor` to its Bertini 1 classic `odepredictor` integer.

        The inverse of the classic settings parser's predictor table (`settings_parsers/tracking.hpp`).
        `HeunEuler` has no classic number; it is emitted as `1` (Heun), its nearest classic relative.
        */
        inline int PredictorToClassic(tracking::Predictor p)
        {
            using P = tracking::Predictor;
            switch (p)
            {
                case P::Constant:          return -1;
                case P::Euler:             return 0;
                case P::Heun:              return 1;
                case P::RK4:               return 2;
                case P::HeunEuler:         return 1;
                case P::RKNorsett34:       return 4;
                case P::RKF45:             return 5;
                case P::RKCashKarp45:      return 6;
                case P::RKDormandPrince56: return 7;
                case P::RKVerner67:        return 8;
            }
            return 5; // RKF45 -- the Bertini 2 default, a safe fallback
        }

        /**
        \brief Emit the CONFIG-section body (no CONFIG/END wrapper).  The AMP coefficient/degree
        bounds are derived from the system; the rest come from `opt`.
        */
        inline void EmitConfig(std::ostream& out, System const& sys, ClassicWriteOptions const& opt)
        {
            auto num = [](double v){ std::ostringstream s; s << std::setprecision(15) << v; return s.str(); };
            out << "tracktype: "              << opt.tracktype              << ";\n";
            out << "mptype: "                 << opt.mptype                 << ";\n";
            out << "odepredictor: "           << opt.odepredictor           << ";\n";
            out << "tracktolbeforeeg: "       << num(opt.tracktolbeforeeg)  << ";\n";
            out << "tracktolduringeg: "       << num(opt.tracktolduringeg)  << ";\n";
            out << "finaltol: "               << num(opt.finaltol)          << ";\n";
            out << "maxstepsize: "            << num(opt.maxstepsize)       << ";\n";
            out << "stepsuccessfactor: "      << num(opt.stepsuccessfactor) << ";\n";
            out << "stepfailfactor: "         << num(opt.stepfailfactor)    << ";\n";
            out << "stepsforincrease: "       << opt.stepsforincrease       << ";\n";
            out << "maxnumbersteps: "         << opt.maxnumbersteps         << ";\n";
            out << "maxnewtonits: "           << opt.maxnewtonits           << ";\n";
            out << "maxcrossedpathresolves: " << opt.maxcrossedpathresolves << ";\n";
            out << "coefficientbound: "       << num(static_cast<double>(sys.CoefficientBound<complex_dbl>())) << ";\n";
            // A system that is not a polynomial one has no degree bound, and asking for one now
            // throws.  Write the file anyway -- "this is what Bertini 1 would eat, if it could
            // eat it" is a useful thing to look at -- but say why the setting is absent instead
            // of inventing a number.  `%` is a comment in this format, and our own parser strips
            // comments, so the file still reads back into b2.
            if (sys.IsPolynomial())
                out << "degreebound: "        << sys.DegreeBound()          << ";\n";
            else
                out << "% degreebound: omitted -- this system is not polynomial, so it has none\n";
        }

        /// \brief Write a complete Bertini 1 classic input file: `CONFIG ... END;\nINPUT ... END;`.
        inline void WriteClassicInput(std::ostream& out, System const& sys,
                                      ClassicWriteOptions const& opt = ClassicWriteOptions{})
        {
            out << "CONFIG\n";
            EmitConfig(out, sys, opt);
            out << "END;\n\nINPUT\n";
            EmitSystem(out, sys);
            out << "END;\n";
        }

        /// \brief The complete classic input file as a string.  \see WriteClassicInput.
        inline std::string SystemToClassicFile(System const& sys,
                                               ClassicWriteOptions const& opt = ClassicWriteOptions{})
        {
            std::ostringstream ss;
            WriteClassicInput(ss, sys, opt);
            return ss.str();
        }

    } // namespace classic
} // namespace bertini
