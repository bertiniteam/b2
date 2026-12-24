//This file is part of Bertini 2.
//
//bertini2/parallel/process_group.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel/process_group.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel/process_group.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team

/**
\file bertini2/parallel/process_group.hpp

\brief The processes that cooperate on one solve, and how they talk (#620).

A ProcessGroup is a set of processes, numbered 0 to Size()-1, that can broadcast, send and
receive.  Rank 0 of a group is its manager.  An algorithm that runs on several processes is
written against this interface only: it asks its group for its rank, its size and who is in
charge, and never the whole MPI world, so a solve can run on any group of processes, for instance
on each part of a split world at once.

This header includes no MPI.  The MPI implementation, MpiProcessGroup, lives in the separate
`bertini2_mpi` library (bertini2/parallel/mpi_process_group.hpp), so the core library, the Python
bindings and the tests compile to the same code with or without MPI, and turning MPI on builds
only that library.  A one-process run uses SingleProcessGroup.

Writing a distributed algorithm: use the typed members -- Broadcast, Send, Receive,
ReceiveFromAny, AllTrue -- which serialize any Boost-serializable value; and the manager/worker
rounds of bertini2/parallel/manager.hpp and worker.hpp for a pool of independent tasks.  Raw MPI
belongs only in `bertini2_mpi`'s sources.
*/

#pragma once

#include <memory>
#include <sstream>
#include <string>

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>

namespace bertini {
namespace parallel {


/**
\brief The processes that cooperate on one solve.

The pure virtual members are the few byte-level operations an implementation provides; the
typed members on top of them are what algorithms call.  Every operation is collective or
point-to-point exactly as its MPI namesake.  Members are called from one thread per process (the
MPI_THREAD_FUNNELED model): a threaded worker forwards its threads' results from its main thread.
*/
class ProcessGroup
{
public:
    virtual ~ProcessGroup() = default;

    /// \brief This process's number in the group, from 0 to Size()-1.
    virtual int Rank() const = 0;

    /// \brief The number of processes in the group.
    virtual int Size() const = 0;

    /// \brief Whether this process is the group's manager, its rank 0.
    bool IsManager() const { return Rank() == 0; }

    /// \brief A description of the message-passing library behind the group, for the splash screen.
    virtual std::string LibraryVersion() const = 0;

    /// \brief Collective: every process ends with \p root's \p bytes.
    /// \param bytes On \p root, what is sent; elsewhere, overwritten with it.
    /// \param root The rank whose bytes everyone receives.
    virtual void BroadcastBytes(std::string& bytes, int root) = 0;

    /// \brief Send \p bytes to process \p dest, with message tag \p tag.
    /// \param dest The receiving rank.
    /// \param tag Distinguishes kinds of message between the same two processes.
    /// \param bytes The message.
    virtual void SendBytes(int dest, int tag, std::string const& bytes) = 0;

    /// \brief Receive the next message with tag \p tag from process \p source.
    /// \param source The sending rank.
    /// \param tag The message tag.
    /// \param bytes Overwritten with the message.
    virtual void ReceiveBytes(int source, int tag, std::string& bytes) = 0;

    /// \brief Receive the next message with tag \p tag from any process.
    /// \param tag The message tag.
    /// \param bytes Overwritten with the message.
    /// \return The rank it came from.
    virtual int ReceiveBytesFromAny(int tag, std::string& bytes) = 0;

    /// \brief Without waiting: whether a message with tag \p tag from process \p source has arrived.
    /// \param source The sending rank.
    /// \param tag The message tag.
    virtual bool HasMessage(int source, int tag) = 0;

    /// \brief Collective: whether \p mine is true on every process of the group.
    /// \param mine This process's answer.
    virtual bool AllTrue(bool mine) = 0;

    /// \brief End every process of the group at once, after an error that the others cannot learn of.
    /// \param code The exit code.
    virtual void Abort(int code) = 0;

    /// \brief Collective: every process ends with \p root's \p value.
    /// \param value On \p root, what is sent; elsewhere, overwritten with it.
    /// \param root The rank whose value everyone receives.
    template<typename T>
    void Broadcast(T& value, int root = 0)
    {
        std::string bytes;
        if (Rank() == root)
            bytes = Serialize(value);
        BroadcastBytes(bytes, root);
        if (Rank() != root)
            Deserialize(bytes, value);
    }

    /// \brief Send \p value to process \p dest.
    /// \param dest The receiving rank.
    /// \param tag The message tag.
    /// \param value What is sent.
    template<typename T>
    void Send(int dest, int tag, T const& value)
    {
        SendBytes(dest, tag, Serialize(value));
    }

    /// \brief Receive the next value with tag \p tag from process \p source.
    /// \param source The sending rank.
    /// \param tag The message tag.
    /// \param value Overwritten with the value received.
    template<typename T>
    void Receive(int source, int tag, T& value)
    {
        std::string bytes;
        ReceiveBytes(source, tag, bytes);
        Deserialize(bytes, value);
    }

    /// \brief Receive the next value with tag \p tag from any process.
    /// \param tag The message tag.
    /// \param value Overwritten with the value received.
    /// \return The rank it came from.
    template<typename T>
    int ReceiveFromAny(int tag, T& value)
    {
        std::string bytes;
        int const source = ReceiveBytesFromAny(tag, bytes);
        Deserialize(bytes, value);
        return source;
    }

private:
    template<typename T>
    static std::string Serialize(T const& value)
    {
        std::ostringstream out;
        {
            boost::archive::binary_oarchive archive(out);
            archive << value;
        }
        return out.str();
    }

    template<typename T>
    static void Deserialize(std::string const& bytes, T& value)
    {
        std::istringstream in(bytes);
        boost::archive::binary_iarchive archive(in);
        archive >> value;
    }
};


/**
\brief The group of one process: this one.

Broadcasts and AllTrue return at once; there is no other process to send to or receive from, so
those throw.
*/
class SingleProcessGroup : public ProcessGroup
{
public:
    int Rank() const override { return 0; }
    int Size() const override { return 1; }
    std::string LibraryVersion() const override;
    void BroadcastBytes(std::string&, int) override {}
    void SendBytes(int, int, std::string const&) override;
    void ReceiveBytes(int, int, std::string&) override;
    int ReceiveBytesFromAny(int, std::string&) override;
    bool HasMessage(int, int) override { return false; }
    bool AllTrue(bool mine) override { return mine; }
    void Abort(int code) override;
};


/**
\brief The group of every process this program was started with.

A SingleProcessGroup unless an MPI program installed its world with SetWorld, as the CLI does
when built with MPI.  Only a program's top level uses it -- the CLI's `main`, a solve that a
caller asked to use every process -- never an algorithm, which uses the group it is given.
*/
ProcessGroup& World();

/**
\brief Make \p world the group World returns.  Called by `bertini2_mpi` at its initialization.
\param world The group of every process; null restores the single-process world.
*/
void SetWorld(std::shared_ptr<ProcessGroup> world);


/**
\brief Make the process group of an mpi4py communicator, from its Fortran handle (`comm.py2f()`).

Available only when a `bertini2_mpi` built into the program registered the maker; the Python
bindings pass an mpi4py communicator through it, so they need no MPI themselves.
\param fortran_handle The communicator's Fortran handle.
\throws InvalidOperation if this build has no MPI.
*/
std::shared_ptr<ProcessGroup> GroupFromFortranHandle(int fortran_handle);

/// \brief The function `bertini2_mpi` registers with SetGroupFromFortranHandle.
using GroupFromFortranHandleFn = std::shared_ptr<ProcessGroup> (*)(int);

/**
\brief Register how to make a process group from a Fortran communicator handle.
\param maker The function; null unregisters it.
*/
void SetGroupFromFortranHandle(GroupFromFortranHandleFn maker);

/// \brief Whether this program can make MPI process groups (a `bertini2_mpi` registered itself).
bool HaveMpi();


} // namespace parallel
} // namespace bertini
