# ADR-0100: A solve's own thread count wins over the environment

**Status:** Accepted
**Date:** 2026-12-24

## Context

ADR-0070 made `BERTINI_NUM_THREADS` the first word on a solve's thread count: the variable if set, then the solver's `ZeroDimConfig::num_threads`, then every CPU the process may run on.  So a program could not choose a count for one solve: whatever the environment said won.

#532 asked for the reverse, first for a caller who needed one particular solve serial.  Then, on 2026-12-24, a test showed the same weakness from the other side.  `event_tracker_is_member_tracker_when_serial` asks for one thread in its config and checks serial behaviour, and it failed when run under `BERTINI_NUM_THREADS=4`: the solve it had asked to be serial ran threaded, and nothing said so.  Its sibling `event_tracker_is_a_clone_when_threaded` had to detect the override and skip, and `path_observers.cpp` unset the variable around every test that chose its count.  silviana: "num_threads=0 is pretty clear to me as being default."

## Decision

`parallel::EffectiveThreadCount(configured)` decides, in this order:

1. `configured`, the solve's `num_threads`, when it is not 0: the solve's own choice;
2. `BERTINI_NUM_THREADS`, when set to a positive integer: the default for a solve that sets nothing;
3. `parallel::AvailableCpuCount()`, every CPU the process may run on.

`num_threads = 0`, its default, means "not set".  Everything else in ADR-0070 stands: b2 reads its own variable and never `OMP_NUM_THREADS`, one rule serves a standalone solve and each MPI rank, and the default is every available CPU.

## Consequences

- A test or caller that needs a particular count sets `num_threads`, and gets it in every environment.  The workarounds are gone: the skip in `event_tracker_is_a_clone_when_threaded` and the `WithoutThreadsVariable` guard in `path_observers.cpp`.
- CI's `BERTINI_NUM_THREADS=1` leg makes serial every solve that does not choose its count, not every solve.  A test that chooses its count runs the same in both legs.
- The CLI and `bertini.solve` set no count, so the variable still governs them, and `mpirun` jobs that set it per rank behave as before.
- `num_threads` stays out of the config digest (ADR-0043): a thread count does not change what is computed (ADR-0071), so this changes no identity and no result.
- Do not let the variable override a non-zero `num_threads` again.  An environment-wide override that also beats program choices would need a new, separately named variable and an ADR of its own.
- Pinned by `effective_thread_count_is_sane`, `a_solves_own_thread_count_wins_over_bertini_num_threads` and `omp_num_threads_does_not_reach_b2` in `core/test/nag_algorithms/threaded_solve.cpp`.
