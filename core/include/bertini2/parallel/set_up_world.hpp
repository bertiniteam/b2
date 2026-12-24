//This file is part of Bertini 2.
//
//bertini2/parallel/set_up_world.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel/set_up_world.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel/set_up_world.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.



/**
\file bertini2/parallel/set_up_world.hpp

\brief How a program -- the CLI, the Python module -- chooses its parallel environment (#620).

A program built with MPI links `bertini2_mpi`, which holds set_up_world_mpi.cpp; one built without
compiles set_up_world_serial.cpp.  So no source depends on a
compile definition, and the core library has no MPI in it either way.
*/

#pragma once

namespace bertini {
namespace parallel {

/// \brief With MPI, make this program's world the MPI world (parallel::mpi::Register); without, nothing.
void SetUpWorld();

} // namespace parallel
} // namespace bertini
