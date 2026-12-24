//This file is part of Bertini 2.
//
//bertini2/parallel/mpi_process_group.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel/mpi_process_group.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel/mpi_process_group.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.



/**
\file bertini2/parallel/mpi_process_group.hpp

\brief The MPI process group, in the `bertini2_mpi` library (#620).

The only header of b2 that includes MPI.  Include it only from a program or library that links
`bertini2_mpi`: the CLI's MPI registration, an MPI test.  Everything else uses
bertini2/parallel/process_group.hpp.
*/

#pragma once

#include "bertini2/parallel/process_group.hpp"
#include "bertini2/parallel/mpi_include.hpp"

namespace bertini {
namespace parallel {

/**
\brief The processes of an MPI communicator, as a ProcessGroup.

Made with a communicator, the group talks through it and does not own it: the caller keeps it alive
for as long as the group is used.  Made with Duplicate, the group talks through a private copy,
which it frees: the solve's messages can then never match messages of the caller's own on the
communicator, whatever their tags.
*/
class MpiProcessGroup : public ProcessGroup
{
public:
    /// \brief The group of the processes of \p comm.
    /// \param comm The communicator; any, not only the world.
    explicit MpiProcessGroup(MPI_Comm comm) : comm_(comm) {}

    /// \brief The group of the processes of \p comm, talking through a private duplicate of it.
    /// Collective over \p comm.
    /// \param comm The communicator to duplicate.
    static std::shared_ptr<MpiProcessGroup> Duplicate(MPI_Comm comm);

    ~MpiProcessGroup() override;
    MpiProcessGroup(MpiProcessGroup const&) = delete;
    MpiProcessGroup& operator=(MpiProcessGroup const&) = delete;

    /// \brief The communicator the group talks through.
    MPI_Comm Communicator() const { return comm_; }

    int Rank() const override;
    int Size() const override;
    std::string LibraryVersion() const override;
    void BroadcastBytes(std::string& bytes, int root) override;
    void SendBytes(int dest, int tag, std::string const& bytes) override;
    void ReceiveBytes(int source, int tag, std::string& bytes) override;
    int ReceiveBytesFromAny(int tag, std::string& bytes) override;
    bool HasMessage(int source, int tag) override;
    bool AllTrue(bool mine) override;
    void Abort(int code) override;

private:
    MPI_Comm comm_;
    bool owned_ = false;   ///< Whether comm_ is a duplicate this group frees.
};

namespace mpi {

/**
\brief Make this program's parallel environment MPI: parallel::Initialize and Finalize start and
end MPI, parallel::World is the MPI world, and parallel::GroupFromFortranHandle makes groups of
mpi4py communicators.  Call once, before parallel::Initialize.
*/
void Register();

} // namespace mpi

} // namespace parallel
} // namespace bertini
