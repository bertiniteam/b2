# ADR-0099: MPI is a library of its own, behind ProcessGroup

**Status:** Accepted
**Date:** 2026-12-24

## Context

MPI was turned on with `target_compile_definitions(bertini2 PUBLIC BERTINI2_HAVE_MPI ...)` and `target_link_libraries(bertini2 PUBLIC MPI::MPI_CXX)` (d1ba8005, 2026-06-06).  Every file of the library, the Python bindings and the tests then carried the definition and MPI's include path, so an MPI build and a build without MPI shared no object file and no ccache entry, though very little of the code is about MPI.  The MPI code sat in `#ifdef` blocks in headers, most of it in a 300-line block of the ZeroDim template, and it called MPI directly.  silviana: "i think the complete build for mpi was just laziness."

It cost CI directly: the wheels are built without MPI and the C++ tests with it, so the macOS C++ tests could not reuse the wheel's build (ADR-0097).

Three more problems came out of reading the code (#620):

- **The Linux wheels shipped MPI.**  The manylinux image has OpenMPI, CMake found it, and auditwheel bundled a private renamed copy (`libmpi`, `libopen-pal`, `hwloc`, `libevent`).  Under `mpirun`, that copy is not the MPI that mpi4py starts, so Python MPI from a pip wheel very likely never worked beyond one rank; the Python MPI tests are excluded from the default pytest run, and nothing ran them.
- **The bindings looked for MPI themselves** (`find_package(MPI)` in `python_bindings/CMakeLists.txt`), independently of the core's `ENABLE_MPI`, so the two could compile ZeroDim with different layouts.
- **A solve on a communicator asked the world who was in charge.**  `RunParallel(comm)` used `parallel::IsManager()`, world rank 0, for the seed, the manager and the records writer.  A solve on a split communicator without world rank 0 had no manager and hung.

## Decision

**`parallel::ProcessGroup`** (`bertini2/parallel/process_group.hpp`) is the set of processes cooperating on one solve, with no MPI in it.  It has `Rank`, `Size` and `IsManager` (its rank 0), and a few byte-level operations an implementation provides: broadcast, send, receive from one rank or from any, a non-blocking probe, `AllTrue`, and `Abort`.  On top of those it has typed members that serialize any Boost-serializable value: `Broadcast(x)`, `Send`, `Receive`, `ReceiveFromAny`.  The name was chosen over "Transport", which names the plumbing, and over "Communicator", which reads as a wrapper of `MPI_Comm`.  It is also PyTorch's name for the same thing.

- **`SingleProcessGroup`** is one process.  A broadcast does nothing, and a send or receive throws.
- **`MpiProcessGroup`** (`bertini2/parallel/mpi_process_group.hpp`, `src/parallel/mpi_process_group.cpp`) is any MPI communicator, the world or a split.  It lives in a separate static library, **`bertini2_mpi`**, built only with `ENABLE_MPI`.  That library takes MPI's include path and definitions PRIVATE, so a program that links it gets only its link line.  It holds the only sources of b2 that include `<mpi.h>`, apart from a test that uses MPI itself.
- **`parallel::World()`** is the program's group of every process.  It is a `SingleProcessGroup` unless `parallel::SetUpWorld()` installed the MPI world.  Each program (the CLI, the Python module) compiles one of two sources for `SetUpWorld`: `set_up_world_mpi.cpp`, which is part of `bertini2_mpi`, or `set_up_world_serial.cpp`.  CMake chooses the file, so no source depends on a compile definition.
- **The manager/worker rounds** (`manager.hpp`, `worker.hpp`) and **ZeroDim's `RunParallel(ProcessGroup&)`** talk only through the group.  A solve asks only its group for its rank, its size, its manager, whose seed is used and who writes records.  `Run()` uses `World()` only when it is asked for every process.
- **Python is unchanged:** `solver.solve(communicator=comm)`.  The bindings pass `comm.py2f()`, an integer, to `parallel::GroupFromFortranHandle`, which `bertini2_mpi` registers.  Without it, the call raises `InvalidOperation`.  `bertini.parallel.have_mpi()` says which a build is.  The bindings no longer look for MPI.
- **The wheels carry no MPI:** the wheel builds pass `-DENABLE_MPI=OFF` (CMAKE_ARGS in `build_and_test.yml`).  A source build still detects MPI, so a developer's editable install keeps it.  Python MPI comes from a source or conda build against the same MPI as mpi4py.
- **`test_process_groups`** runs under `mpirun -n 4`.  A solve on the world and one on each half of a split world (one half without world rank 0) are each bit-identical, path by path, to the serial solve (ADR-0071), and two groups record into one directory at once.

## Consequences

- With MPI on or off, `libbertini2`, the bindings and the ordinary tests compile with the same command lines (checked: no compile outside `bertini2_mpi` carries an MPI flag).  Turning MPI on compiles `bertini2_mpi` and relinks the CLI.
- **Do not add `BERTINI2_HAVE_MPI`, `MPI::MPI_CXX`, or an `#ifdef` on MPI to `bertini2`, to a header, or to the bindings.**  A new distributed algorithm is written against `ProcessGroup`: typed `Broadcast`, `Send` and `Receive`, and the manager/worker rounds.  If it needs an operation the group lacks, add a byte-level virtual to `ProcessGroup` and implement it in `MpiProcessGroup`.  Raw MPI belongs only in `bertini2_mpi`'s sources.
- **Do not let algorithm code ask `parallel::World()`, `parallel::Rank()` or `parallel::IsManager()`** who is in charge: ask the group you were given.  `World()` is for a program's top level (the CLI's `main`).
- Do not give the bindings their own `find_package(MPI)` again; they follow the core through `TARGET bertini2_mpi`.
- Do not turn MPI back on in the wheels by bundling a library: a private copy cannot join the user's `mpirun`.
- A serial `solve()` with ambient recording on (`BERTINI_RECORDS_DIR`) now records on every rank where it runs, as the manager of its own one-process group.  Before, only world rank 0 recorded, and the independent solves of other ranks were silently not recorded.
- Out of scope: one process in two groups at the same moment (concurrent solves on threads, each with its own group), which would need `MPI_THREAD_MULTIPLE` and changes to the solver's per-thread state.  Disjoint groups, or groups used one after another, are supported.
