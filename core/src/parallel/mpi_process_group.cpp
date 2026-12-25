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
#include "bertini2/common/error.hpp"

#include <memory>
#include <string>

namespace bertini {
namespace parallel {

namespace {

// Every MPI call is checked.  Where MPI aborts on an error (its default, and so in the CLI) this
// never sees one; but mpi4py makes its communicators return errors, and a duplicate of one
// inherits that.  Unchecked, a failed MPI_Comm_dup left MPI_COMM_NULL, whose size read as the 1
// it started at, and that rank ran the whole solve alone while the others waited for it (#635).
void Check(int code, char const* call)
{
    if (code == MPI_SUCCESS)
        return;
    char text[MPI_MAX_ERROR_STRING];
    int length = 0;
    std::string what = MPI_Error_string(code, text, &length) == MPI_SUCCESS
        ? std::string(text, static_cast<std::size_t>(length))
        : "error code " + std::to_string(code);
    int world_rank = -1;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    throw Error(std::string(call) + " failed on world rank " + std::to_string(world_rank) + ": " + what);
}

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
    Check(MPI_Get_count(&probed, MPI_BYTE, &count), "MPI_Get_count");
    bytes.assign(static_cast<std::size_t>(count), '\0');
    MPI_Status status;
    Check(MPI_Recv(bytes.data(), count, MPI_BYTE, probed.MPI_SOURCE, probed.MPI_TAG, comm, &status), "MPI_Recv");
}

} // namespace


std::shared_ptr<MpiProcessGroup> MpiProcessGroup::Duplicate(MPI_Comm comm)
{
    MPI_Comm copy = MPI_COMM_NULL;
    Check(MPI_Comm_dup(comm, &copy), "MPI_Comm_dup");
    auto group = std::make_shared<MpiProcessGroup>(copy);
    group->owned_ = true;
    return group;
}

// Every rank drops its group when its solve ends, so the free, collective, is called by all.
MpiProcessGroup::~MpiProcessGroup()
{
    if (owned_ && comm_ != MPI_COMM_NULL && MpiIsRunning())
        MPI_Comm_free(&comm_);
}

// Before MPI starts (or after it ends) the world is one process, as it is without MPI: the CLI
// prints its splash, and Python asks bertini.parallel.rank(), before or without MPI_Init.
int MpiProcessGroup::Rank() const
{
    if (!MpiIsRunning())
        return 0;
    int rank = 0;
    Check(MPI_Comm_rank(comm_, &rank), "MPI_Comm_rank");
    return rank;
}

int MpiProcessGroup::Size() const
{
    if (!MpiIsRunning())
        return 1;
    int size = 1;
    Check(MPI_Comm_size(comm_, &size), "MPI_Comm_size");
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
    Check(MPI_Bcast(&length, 1, MPI_INT, root, comm_), "MPI_Bcast");
    bytes.resize(static_cast<std::size_t>(length));
    Check(MPI_Bcast(bytes.data(), length, MPI_CHAR, root, comm_), "MPI_Bcast");
}

void MpiProcessGroup::SendBytes(int dest, int tag, std::string const& bytes)
{
    Check(MPI_Send(bytes.data(), static_cast<int>(bytes.size()), MPI_BYTE, dest, tag, comm_), "MPI_Send");
}

// Probe, then receive what was probed: the size is known before the receive, and with
// MPI_ANY_SOURCE the receive takes the very message whose size was read.
void MpiProcessGroup::ReceiveBytes(int source, int tag, std::string& bytes)
{
    MPI_Status probed;
    Check(MPI_Probe(source, tag, comm_, &probed), "MPI_Probe");
    ReceiveProbed(comm_, probed, bytes);
}

int MpiProcessGroup::ReceiveBytesFromAny(int tag, std::string& bytes)
{
    MPI_Status probed;
    Check(MPI_Probe(MPI_ANY_SOURCE, tag, comm_, &probed), "MPI_Probe");
    ReceiveProbed(comm_, probed, bytes);
    return probed.MPI_SOURCE;
}

bool MpiProcessGroup::HasMessage(int source, int tag)
{
    int arrived = 0;
    MPI_Status status;
    Check(MPI_Iprobe(source, tag, comm_, &arrived, &status), "MPI_Iprobe");
    return arrived != 0;
}

bool MpiProcessGroup::AllTrue(bool mine)
{
    int here = mine ? 1 : 0, everywhere = 0;
    Check(MPI_Allreduce(&here, &everywhere, 1, MPI_INT, MPI_LAND, comm_), "MPI_Allreduce");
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
