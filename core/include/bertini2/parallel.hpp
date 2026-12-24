//This file is part of Bertini 2.
//
//bertini2/parallel.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file bertini2/parallel.hpp

\brief Collective include file for parallelism in Bertini2.
*/

#include "bertini2/parallel/initialize_finalize.hpp"
#include "bertini2/parallel/path_result.hpp"

// The shared-memory thread pool is MPI-independent (pure std::thread); it backs both the
// standalone threaded solve and the MPI+threads hybrid, so it is always available.
#include "bertini2/parallel/thread_pool.hpp"

// The processes of a solve, and the manager/worker rounds over them (#620).  No MPI: that is in
// `bertini2_mpi` (bertini2/parallel/mpi_process_group.hpp).
#include "bertini2/parallel/process_group.hpp"
#include "bertini2/parallel/manager.hpp"
#include "bertini2/parallel/worker.hpp"
