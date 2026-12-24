//This file is part of Bertini 2.
//
//src/parallel/process_group.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//src/parallel/process_group.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with src/parallel/process_group.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.



/**
\file src/parallel/process_group.cpp

\brief The single-process group, and the program's world (#620).  No MPI here: the MPI group is
in `bertini2_mpi`, which registers itself through SetWorld and SetGroupFromFortranHandle.
*/

#include "bertini2/parallel/process_group.hpp"

#include "bertini2/common/error.hpp"

#include <cstdlib>
#include <mutex>

namespace bertini {
namespace parallel {

namespace {

std::mutex& WorldMutex()
{
    static std::mutex m;
    return m;
}

std::shared_ptr<ProcessGroup>& WorldSlot()
{
    static std::shared_ptr<ProcessGroup> world = std::make_shared<SingleProcessGroup>();
    return world;
}

GroupFromFortranHandleFn& FortranMakerSlot()
{
    static GroupFromFortranHandleFn maker = nullptr;
    return maker;
}

[[noreturn]] void NoOtherProcess()
{
    throw InvalidOperation("a group of one process has no other process to send to or receive from");
}

} // namespace


std::string SingleProcessGroup::LibraryVersion() const
{
    return "not available (serial build)";
}

void SingleProcessGroup::SendBytes(int, int, std::string const&) { NoOtherProcess(); }
void SingleProcessGroup::ReceiveBytes(int, int, std::string&) { NoOtherProcess(); }
int SingleProcessGroup::ReceiveBytesFromAny(int, std::string&) { NoOtherProcess(); }

void SingleProcessGroup::Abort(int code)
{
    std::exit(code);
}


ProcessGroup& World()
{
    std::lock_guard<std::mutex> lock(WorldMutex());
    return *WorldSlot();
}

void SetWorld(std::shared_ptr<ProcessGroup> world)
{
    std::lock_guard<std::mutex> lock(WorldMutex());
    WorldSlot() = world ? std::move(world) : std::make_shared<SingleProcessGroup>();
}


std::shared_ptr<ProcessGroup> GroupFromFortranHandle(int fortran_handle)
{
    auto const maker = FortranMakerSlot();
    if (!maker)
        throw InvalidOperation("a solve on an MPI communicator needs a bertini2 built with MPI; this build has none.  "
                               "Build bertini2 from source against the same MPI that mpi4py uses.");
    return maker(fortran_handle);
}

void SetGroupFromFortranHandle(GroupFromFortranHandleFn maker)
{
    FortranMakerSlot() = maker;
}

bool HaveMpi()
{
    return FortranMakerSlot() != nullptr;
}

} // namespace parallel
} // namespace bertini
