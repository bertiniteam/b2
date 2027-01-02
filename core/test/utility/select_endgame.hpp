//This file is part of Bertini 2.
//
//test/utility/select_endgame.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/utility/select_endgame.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/utility/select_endgame.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2026 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file select_endgame.hpp

\brief Select the endgame a solver runs, in a test: its setting ZeroDimConfig::endgame.
*/

#pragma once

#include "bertini2/nag_algorithms/common/config.hpp"

namespace bertini { namespace testing {

/**
\brief Set \p solver's setting ZeroDimConfig::endgame to \p which, leaving its other settings as
they are.

\param solver A HomotopySolver or ZeroDimSolver.
\param which The endgame its paths are to be finished with.
*/
template<typename SolverT>
void SelectTheEndgame(SolverT& solver, algorithm::Endgame which)
{
    auto zero_dim = solver.template Get<algorithm::ZeroDimConfig>();
    zero_dim.endgame = which;
    solver.Set(zero_dim);
}

}} // namespaces
