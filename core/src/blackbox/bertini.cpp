#include "bertini2/bertini.hpp"
#include "bertini2/fast_allocator.hpp"
#include "bertini2/parallel/set_up_world.hpp"

#include <exception>
#include <iostream>

int main(int argument_count, char** arguments)
{
    using namespace bertini;

    // Route GMP/MPFR/MPC limb allocation through mimalloc (if built with BERTINI2_FAST_ALLOC).
    // First thing, before any multiprecision work.  No-op if disabled.
    InstallFastAllocator();

    // With MPI, makes the world the MPI world (bertini2_mpi); without, does nothing.  Before the
    // arguments, so --help can say which this build is.
    parallel::SetUpWorld();

    auto parsed = ParseArgcArgv(argument_count, arguments);

    parallel::Initialize();  // MPI_Init first so rank is known
    serial::Initialize();    // splash on rank 0 only

    int result = 1;
    try
    {
        result = MainModeSwitch(parsed);
    }
    catch (std::exception const& e)
    {
        std::cerr << "error: " << e.what() << std::endl;
        // a solve's own errors reach every rank (ADR-0092); this one is on this rank alone, and the
        // others may be waiting for it
        if (parallel::World().Size() > 1)
            parallel::World().Abort(1);
    }

    parallel::Finalize();
    serial::Finalize();

    return result;
}
