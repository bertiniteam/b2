//This file is part of Bertini 2.
//
//bertini2/parallel/thread_pool.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/parallel/thread_pool.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/parallel/thread_pool.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team

/**
\file bertini2/parallel/thread_pool.hpp

\brief Thread-safe queue and worker thread pool for MPI+thread hybrid parallelism.

ThreadSafeQueue<T>: blocking FIFO backed by std::deque + std::mutex + std::condition_variable.

WorkerThreadPool<TaskT, ResultT, StateFactory, TrackFn>: spawns N tracking threads. Each
thread calls StateFactory() once at startup to build its own self-contained tracking state
(typically a struct holding a System copy and a Tracker copy that references that System).
The MPI communication thread submits tasks via submit() and collects results via collect().
All MPI calls remain on the main thread (compatible with MPI_THREAD_FUNNELED).

The StateFactory-based design avoids the "tracker holds a reference to an external System"
problem: the factory returns a heap-owned state struct (unique_ptr), so the System copy and
the Tracker copy that references it live together — at a stable address — for the lifetime
of the thread.

Example:
  struct TrackState {
      System     sys;
      AMPTracker tracker;
  };
  auto factory = [&]() {
      auto s = std::unique_ptr<TrackState>(new TrackState{ base_system, base_tracker });
      s->tracker.SetSystem(s->sys);       // repoint the copy at its own System
      SetThreadPrecision(DefaultPrecision());
      return s;
  };
  auto track_fn = [&](std::unique_ptr<TrackState>& state, SolnIndT const& idx) -> BeforeResult {
      // ... track using state->tracker ...
  };
  WorkerThreadPool<SolnIndT, BeforeResult, decltype(factory), decltype(track_fn)>
      pool(n_threads, factory, track_fn);
*/

#pragma once

// NOTE: the thread pool is pure <thread>/<mutex>/<condition_variable> with no MPI dependency; it
// backs both the threaded worker of a solve on several processes AND the shared-memory threaded
// solve, so threading is available in builds (and wheels) compiled without any MPI installation.

#if defined(__linux__)
#include <sched.h>   // sched_getaffinity, CPU_COUNT (AvailableCpuCount)
#endif

#include <atomic>
#include <condition_variable>
#include <cstdlib>   // std::getenv, std::atoi
#include <deque>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <optional>
#include <thread>
#include <type_traits>
#include <variant>
#include <vector>

#include "bertini2/mpfr_extensions.hpp"   // ReleaseThreadMpfrCaches

namespace bertini {
namespace parallel {


/**
\brief The number of CPUs this process may run on.

On Linux, the size of the process's CPU affinity mask, so a process bound to a subset of
the machine (an MPI rank that `mpirun` bound, a job step confined to a cpuset) counts only
its own CPUs, as OpenMP's default thread count does.  Elsewhere, and
if the mask cannot be read, std::thread::hardware_concurrency().  Always >= 1.
*/
inline unsigned AvailableCpuCount()
{
#if defined(__linux__)
    cpu_set_t mask;
    CPU_ZERO(&mask);
    if (sched_getaffinity(0, sizeof(mask), &mask) == 0)
    {
        const int n = CPU_COUNT(&mask);
        if (n >= 1)
            return static_cast<unsigned>(n);
    }
#endif
    const unsigned hw = std::thread::hardware_concurrency();
    return hw >= 1 ? hw : 1u;
}


/**
\brief Resolve a configured thread count to the number of worker threads to actually spawn.

Precedence (highest first; ADR-0100, #532):
  1. The `configured` value, if >= 1 (the `num_threads` config field): a solve that says how many
     threads it wants gets them, whatever the environment says.
  2. The BERTINI_NUM_THREADS environment variable, if set to an integer >= 1: the default for
     every solve that sets nothing (`configured == 0`).
  3. AvailableCpuCount(): every CPU this process may run on, the same default OpenMP uses, so a
     solve is threaded without any configuration.

The same rule serves the standalone threaded solve and each MPI rank.  OMP_NUM_THREADS has
no effect.

Always returns >= 1 (a return of 1 means "run serially, no pool").
*/
// b2 reads its own variable, never OMP_NUM_THREADS: numpy's OpenBLAS takes its thread count from
// that one, so a shared name would tie the two libraries' thread counts together (ADR-0070).
inline unsigned EffectiveThreadCount(unsigned configured = 0)
{
    if (configured >= 1)
        return configured;

    if (const char* env = std::getenv("BERTINI_NUM_THREADS"))
    {
        int n = std::atoi(env);
        if (n >= 1)
            return static_cast<unsigned>(n);
    }

    return AvailableCpuCount();
}


/// \brief A simple thread-safe (mutex + condition-variable) FIFO queue.
template<typename T>
class ThreadSafeQueue
{
    std::deque<T>           queue_;
    std::mutex              mutex_;
    std::condition_variable cv_;

public:
    /// \brief Push an item onto the queue and wake one waiter.
    void push(T item)
    {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            queue_.push_back(std::move(item));
        }
        cv_.notify_one();
    }

    /// \brief Block until an item is available, then pop and return it.
    T pop()
    {
        std::unique_lock<std::mutex> lock(mutex_);
        cv_.wait(lock, [this]{ return !queue_.empty(); });
        T item = std::move(queue_.front());
        queue_.pop_front();
        return item;
    }

    /// \brief Pop and return an item if one is ready, otherwise std::nullopt (non-blocking).
    std::optional<T> try_pop()
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (queue_.empty())
            return std::nullopt;
        T item = std::move(queue_.front());
        queue_.pop_front();
        return item;
    }
};


struct PoolShutdownSentinel {};


/// \brief The first error of a pool's work, in the order the tasks were submitted.
struct PoolError
{
    std::size_t        task_number = 0;  ///< Which task threw, counting submissions from 0.
    std::exception_ptr error;            ///< What it threw; null if nothing did.
};


/**
\brief Thread pool for parallel path tracking within a single process.

\tparam TaskT         Task type.
\tparam ResultT       Result type of tracking one task.
\tparam StateFactory  Callable () -> StateT: constructs a per-thread state struct
                      (e.g. containing a System copy + Tracker copy) once at thread startup.
\tparam TrackFn       Callable (StateT&, TaskT const&) -> ResultT: tracks one path using
                      the thread-local state.

The StateFactory approach sidesteps the "tracker holds a reference to an external System"
issue: each thread owns its state struct, so System and Tracker lifetimes are co-managed.

**Errors** (ADR-0092).  An exception never leaves a worker thread, where it would end the process.
When a task throws, tasks submitted after it that have not begun are skipped, tasks already begun
are finished, and FirstError() gives the exception to the thread that owns the pool.  Every task
still produces exactly one outcome, a result or nothing, so a caller that collects one per task
never waits for ever.  Tasks begin in the order they were submitted, and one submitted before the
failed task is never skipped, so the error reported is the one a serial loop would have met first,
whatever the number of threads.
*/
template<typename TaskT, typename ResultT, typename StateFactory, typename TrackFn>
class WorkerThreadPool
{
    using StateT   = std::invoke_result_t<StateFactory>;

    struct NumberedTask
    {
        std::size_t number;
        TaskT       task;
    };
    using WorkItem = std::variant<NumberedTask, PoolShutdownSentinel>;

    ThreadSafeQueue<WorkItem>                 task_queue_;
    ThreadSafeQueue<std::optional<ResultT>>   result_queue_;
    std::vector<std::thread>                  threads_;
    std::size_t                               num_submitted_ = 0;

    // tasks numbered at or above this are skipped
    std::atomic<std::size_t>  skip_from_{std::numeric_limits<std::size_t>::max()};
    mutable std::mutex        error_mutex_;
    PoolError                 first_error_;

    void SkipFrom(std::size_t number)
    {
        auto current = skip_from_.load();
        while (number < current && !skip_from_.compare_exchange_weak(current, number)) {}
    }

    // Keep the exception being handled, if it is the earliest so far.
    void KeepError(std::size_t number)
    {
        {
            std::lock_guard<std::mutex> lock(error_mutex_);
            if (!first_error_.error || number < first_error_.task_number)
                first_error_ = PoolError{number, std::current_exception()};
        }
        SkipFrom(number);
    }

    void Work(StateFactory& state_factory, TrackFn& track_fn)
    {
        // Build thread-local state once (System copy + Tracker copy).
        std::optional<StateT> state;
        try { state.emplace(state_factory()); }
        catch (...) { KeepError(0); }   // no thread can be trusted to have what it needs

        while (true)
        {
            WorkItem item = task_queue_.pop();

            if (std::holds_alternative<PoolShutdownSentinel>(item))
                break;

            NumberedTask const& work = std::get<NumberedTask>(item);
            std::optional<ResultT> result;
            if (state && work.number < skip_from_.load())
            {
                try { result.emplace(track_fn(*state, work.task)); }
                catch (...) { KeepError(work.number); }
            }
            result_queue_.push(std::move(result));
        }
    }

public:
    /// \brief Construct the pool and start n_threads worker threads, each with its own state.
    /// \param n_threads The number of worker threads to start.
    /// \param state_factory Callable building each thread's per-thread state.
    /// \param track_fn Callable tracking one path using the thread-local state.
    WorkerThreadPool(int n_threads, StateFactory state_factory, TrackFn track_fn)
    {
        threads_.reserve(static_cast<size_t>(n_threads));
        try
        {
            for (int i = 0; i < n_threads; ++i)
            {
                threads_.emplace_back([this, state_factory, track_fn]() mutable
                {
                    Work(state_factory, track_fn);

                    // Last, with the state gone and this thread's TLS still alive (ADR-0079).
                    ReleaseThreadMpfrCaches();
                });
            }
        }
        catch (...)     // the system would not start another thread
        {
            shutdown();
            throw;
        }
    }

    /// \brief Skip the tasks that have not begun, finish those that have, and join the threads.
    // Destroying a running std::thread ends the process, and an exception on the owning thread
    // destroys the pool without anyone having called shutdown().
    ~WorkerThreadPool()
    {
        Stop();
        shutdown();
    }

    WorkerThreadPool(WorkerThreadPool const&) = delete;             ///< Non-copyable.
    WorkerThreadPool& operator=(WorkerThreadPool const&) = delete;  ///< Non-assignable.

    /// \brief Submit a task to be tracked by a worker thread.
    void submit(TaskT task)
    {
        task_queue_.push(WorkItem{NumberedTask{num_submitted_++, std::move(task)}});
    }

    /// \brief Block until one task's outcome is available, then return it.
    /// \return The task's result; empty if the task threw or was skipped.
    std::optional<ResultT> collect()
    {
        return result_queue_.pop();
    }

    /// \brief Return one task's outcome if one is ready, without waiting.
    /// \return Nothing if no outcome is ready; otherwise the outcome, as collect() gives it.
    std::optional<std::optional<ResultT>> try_collect()
    {
        return result_queue_.try_pop();
    }

    /// \brief Skip every task that has not begun.  Each still produces an (empty) outcome.
    void Stop()
    {
        SkipFrom(0);
    }

    /// \brief The first error among the tasks, in submission order; its `error` is null if there was none.
    /// Final once every task's outcome has been collected.
    PoolError FirstError() const
    {
        std::lock_guard<std::mutex> lock(error_mutex_);
        return first_error_;
    }

    /// \brief Signal all threads to exit once the submitted tasks are done, and join them.  Does nothing the second time.
    void shutdown()
    {
        for (std::size_t i = 0; i < threads_.size(); ++i)
            task_queue_.push(WorkItem{PoolShutdownSentinel{}});
        for (auto& t : threads_)
            t.join();
        threads_.clear();
    }
};



} // namespace parallel
} // namespace bertini
