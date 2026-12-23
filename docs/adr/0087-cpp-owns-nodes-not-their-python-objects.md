# ADR-0087: C++ owns expression nodes, not the Python objects around them

**Status:** Accepted
**Date:** 2026-12-23

## Context

When Python passes an object held by `std::shared_ptr` to C++, Boost.Python makes a new pointer.  It
owns the Python object around the C++ one, and lets go by decrementing that object's reference
count.  That is only allowed with the GIL held.

`solve()` releases the GIL, and C++ drops expression nodes during a solve, for example when it
differentiates.  If a script had let go of its variables, C++ held the last reference, and Python
crashed: a loop that built and solved two systems was enough (#584).  An observer that
unsubscribed during a solve crashed the same way.

Separately, a tracker refers to its system, an endgame to its tracker, and a user start system to its
target, and nothing on the Python side kept those alive (#510).

## Decision

- **Nodes.**  A node inherits `std::enable_shared_from_this`, so C++ takes a share of the node itself.
  `NodeFromPython<T>` (`python_bindings/include/node_ownership.hpp`) replaces Boost.Python's converter
  for every node type.  No Python object is involved, so nodes can be dropped on any thread.
- **Observers.**  C++ has to own the Python object of an observer, because its Python `Observe()` is
  what runs.  Its pointer acquires the GIL to let go.
- **References.**  A constructor whose object keeps a C++ reference to an argument is exported with
  `with_custodian_and_ward`, which keeps the argument alive for as long as the object.

## Consequences

- **Do not give nodes a deleter that acquires the GIL** instead.  Nodes are destroyed on worker
  threads and under b2's own locks, where waiting for the GIL can deadlock, and there are many of
  them.
- **A new node type exported to Python must be listed in `OwnEveryNodeItself`.**  Left out, it keeps the
  old converter and the crash.  `object_lifetimes_test.py` fails until the type is covered.
- A new exported constructor that keeps a reference needs a custodian, and a test that drops the argument.
- A node that comes back from C++ can be a new Python object around the same node.  Compare nodes by
  what they are, not with `is`.
- A type held by `std::shared_ptr` that C++ may drop during a solve needs one of these two treatments.
