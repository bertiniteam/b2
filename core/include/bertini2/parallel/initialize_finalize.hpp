//This file is part of Bertini 2.
//
//bertini2/parallel/initialize_finalize.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel/initialize_finalize.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel/initialize_finalize.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file bertini2/parallel/initialize_finalize.hpp

\brief Provides the free initialization and finalization routines for Bertini2.
*/


#pragma once

#include <iostream>

#include "bertini2/logging.hpp"
#include "bertini2/io/splash.hpp"

namespace bertini{

    namespace parallel{

    /// \brief Start the program's parallel environment: with MPI, MPI itself and the world group;
    /// without, nothing.  Does nothing if mpi4py or another library already started MPI.
    void Initialize();
    /// \brief End the program's parallel environment.
    void Finalize();

    /// \brief The functions that start and end MPI, which `bertini2_mpi` registers.
    using StartStopFn = void (*)();
    /**
    \brief Register what Initialize and Finalize do (called by `bertini2_mpi`).
    \param initialize Starts MPI and installs the world group.
    \param finalize Ends MPI.
    */
    void SetInitializeFinalize(StartStopFn initialize, StartStopFn finalize);

    // The program's world, as parallel::World() reports it: 0 and 1 when there is no MPI.  An
    // algorithm asks the ProcessGroup it was given instead (#620).
    /// \brief This process's rank in the program's world.
    int  Rank();
    /// \brief The number of processes in the program's world.
    int  Size();
    /// \brief Query whether this process is the world's manager (rank 0).
    bool IsManager();   // true iff Rank() == 0
    /// \brief Query whether this process is a worker of the world (rank != 0).
    bool IsWorker();    // true iff Rank() != 0

    }

    namespace serial{
        /// \brief Finalize the serial environment (no-op counterpart to the parallel version).
        void Finalize();
        /// \brief Initialize the serial environment (no-op counterpart to the parallel version).
        void Initialize();
    }
}
