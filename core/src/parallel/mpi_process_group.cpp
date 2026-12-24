//This file is part of Bertini 2.
//
//src/parallel/mpi_process_group.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/parallel/mpi_process_group.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/parallel/mpi_process_group.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.



/**
\file src/parallel/mpi_process_group.cpp

\brief The MPI process group (#620): the one place b2 calls MPI.  Built into `bertini2_mpi`.
*/

#include "bertini2/parallel/mpi_process_group.hpp"
#include "bertini2/parallel/initialize_finalize.hpp"

#include <memory>

namespace bertini {
namespace parallel {

namespace {

bool MpiIsRunning()
{
    int initialized = 0, finalized = 0;
    MPI_Initialized(&initialized);
    MPI_Finalized(&finalized);
    return initialized && !finalized;
}

void ReceiveProbed(MPI_Comm comm, MPI_Status const& probed, std::string& bytes)
{
    int count = 0;
    MPI_Get_count(&probed, MPI_BYTE, &count);
    bytes.assign(static_cast<std::size_t>(count), '\0');
    MPI_Status status;
    MPI_Recv(bytes.data(), count, MPI_BYTE, probed.MPI_SOURCE, probed.MPI_TAG, comm, &status);
}

} // namespace


std::shared_ptr<MpiProcessGroup> MpiProcessGroup::Duplicate(MPI_Comm comm)
{
    MPI_Comm copy = MPI_COMM_NULL;
    MPI_Comm_dup(comm, &copy);
    auto group = std::make_shared<MpiProcessGroup>(copy);
    group->owned_ = true;
    return group;
}

// Every rank drops its group when its solve ends, so the free, collective, is called by all.
MpiProcessGroup::~MpiProcessGroup()
{
    if (owned_ && MpiIsRunning())
        MPI_Comm_free(&comm_);
}

// Before MPI starts (or after it ends) the world is one process, as it is without MPI: the CLI
// prints its splash, and Python asks bertini.parallel.rank(), before or without MPI_Init.
int MpiProcessGroup::Rank() const
{
    if (!MpiIsRunning())
        return 0;
    int rank = 0;
    MPI_Comm_rank(comm_, &rank);
    return rank;
}

int MpiProcessGroup::Size() const
{
    if (!MpiIsRunning())
        return 1;
    int size = 1;
    MPI_Comm_size(comm_, &size);
    return size;
}

std::string MpiProcessGroup::LibraryVersion() const
{
    char version[MPI_MAX_LIBRARY_VERSION_STRING];
    int length = 0;
    MPI_Get_library_version(version, &length);
    return std::string(version, static_cast<std::size_t>(length));
}

void MpiProcessGroup::BroadcastBytes(std::string& bytes, int root)
{
    int length = static_cast<int>(bytes.size());
    MPI_Bcast(&length, 1, MPI_INT, root, comm_);
    bytes.resize(static_cast<std::size_t>(length));
    MPI_Bcast(bytes.data(), length, MPI_CHAR, root, comm_);
}

void MpiProcessGroup::SendBytes(int dest, int tag, std::string const& bytes)
{
    MPI_Send(bytes.data(), static_cast<int>(bytes.size()), MPI_BYTE, dest, tag, comm_);
}

// Probe, then receive what was probed: the size is known before the receive, and with
// MPI_ANY_SOURCE the receive takes the very message whose size was read.
void MpiProcessGroup::ReceiveBytes(int source, int tag, std::string& bytes)
{
    MPI_Status probed;
    MPI_Probe(source, tag, comm_, &probed);
    ReceiveProbed(comm_, probed, bytes);
}

int MpiProcessGroup::ReceiveBytesFromAny(int tag, std::string& bytes)
{
    MPI_Status probed;
    MPI_Probe(MPI_ANY_SOURCE, tag, comm_, &probed);
    ReceiveProbed(comm_, probed, bytes);
    return probed.MPI_SOURCE;
}

bool MpiProcessGroup::HasMessage(int source, int tag)
{
    int arrived = 0;
    MPI_Status status;
    MPI_Iprobe(source, tag, comm_, &arrived, &status);
    return arrived != 0;
}

bool MpiProcessGroup::AllTrue(bool mine)
{
    int here = mine ? 1 : 0, everywhere = 0;
    MPI_Allreduce(&here, &everywhere, 1, MPI_INT, MPI_LAND, comm_);
    return everywhere != 0;
}

void MpiProcessGroup::Abort(int code)
{
    MPI_Abort(comm_, code);
}


namespace mpi {

namespace {

void Initialize()
{
    // mpi4py, or another library, may already have started MPI.
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized)
    {
        // MPI_THREAD_FUNNELED: all MPI calls occur on the main thread only.
        // Worker threads communicate via local queues; they never call MPI.
        int provided = 0;
        MPI_Init_thread(nullptr, nullptr, MPI_THREAD_FUNNELED, &provided);
    }
}

void Finalize()
{
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized)
        MPI_Finalize();
}

std::shared_ptr<ProcessGroup> FromFortranHandle(int fortran_handle)
{
    // A private duplicate: the caller's communicator may carry messages of its own (#620).
    return MpiProcessGroup::Duplicate(MPI_Comm_f2c(static_cast<MPI_Fint>(fortran_handle)));
}

} // namespace

void Register()
{
    SetInitializeFinalize(&Initialize, &Finalize);
    SetGroupFromFortranHandle(&FromFortranHandle);
    SetWorld(std::make_shared<MpiProcessGroup>(MPI_COMM_WORLD));
}

} // namespace mpi

} // namespace parallel
} // namespace bertini
