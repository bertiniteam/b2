//This file is part of Bertini 2.
//
//src/parallel/set_up_world_mpi.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/parallel/set_up_world_mpi.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/parallel/set_up_world_mpi.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.



/**
\file src/parallel/set_up_world_mpi.cpp

\brief A program built with MPI (#620): its world is the MPI world.
*/

#include "bertini2/parallel/set_up_world.hpp"
#include "bertini2/parallel/mpi_process_group.hpp"

namespace bertini {
namespace parallel {

void SetUpWorld()
{
    mpi::Register();
}

} // namespace parallel
} // namespace bertini
