Automatic record keeping
========================

With recording turned on, every solve in Bertini 2
writes to a structured records directory: a durable, plain-text record of
what was computed — which system, which settings, which seed, and every path's endpoint
with its provenance.  You are free to delete it (the only consequence is recomputing),
free to ``grep`` it, and free to read it in ten years with no bertini installed: the
directory carries its own ``README.txt`` explaining the format.

The words this page uses:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Word
     - Means
   * - Ask
     - What is asked: the operation, everything its work runs with, and the seed.
   * - Run
     - The computation of one ask.
   * - Record
     - What is kept of a run on disk: the ask, the paths, the answers.
   * - Result
     - What a run gives back in memory.
   * - Session
     - One process.  It can hold many runs and many recalls.
   * - Solve
     - A run whose operation is a zero-dimensional solve.

One ask, one run: the ask includes the seed, so the same ask is computed the same way every time,
and two computations of one ask are one run with one id.  A run can be carried out over several
sessions, as when a killed run resumes, and a session that reads a run's record instead of
computing is a recall.  A record has three parts: the ask, the paths (one row for each path, what
it computed by itself) and the answers (the solutions, grouped, and whether the solve is
complete).

How to think about it: the records are ordinary program *output*, like the ``.log``
file LaTeX writes — produced as you go, never precious, occasionally exactly what you
need.  I hope they are not a database you need to administer.

What it gains you:

* **Restartability.**  A solve is *ensure-answered*: it consults the records first,
  takes any paths already answered for the identical ask (system + settings + seed),
  and computes only the rest.  Kill a 40-hour run at hour 39 and rerunning the same
  command finishes the last hour.  This works for the CLI and Python alike: with
  recording on, resuming *is* rerunning.
* **Reproducibility.**  ``seed=42`` names the exact homotopy — same gamma, start
  points, and patch, on every machine.  Even a run where you *omitted* the
  seed records the one it drew, so accidental results remain reproducible.
* **Provenance.**  Every path remembers where it started; chained solves link runs
  into a walkable graph (see :doc:`../chained_homotopies/index`), so any final point
  answers "which chain of homotopies and start points produced you?" — all the way to
  the beginning.
* **An audit trail.**  Every tracked path is recorded whatever its outcome:
  ``success``, ``diverged`` (a path that went to infinity: an answer, not a failure),
  or ``failed`` (the tracker gave up) — so "what happened to my 50 missing paths?" is
  a one-line pandas query, not a mystery.

Turning it on and off
---------------------

Recording is **off until you turn it on**.  One line does it, for every solve in the
process -- :func:`bertini.solve`, :class:`~bertini.ZeroDimSolver` and
:class:`~bertini.HomotopySolver` alike:

.. testcode::

   import bertini as pb
   print(pb.recording())   # ask the current state

   pb.recording(True)      # solves now record, into ./bertini_records
   print(pb.recording())

.. testoutput::

   False
   True

``pb.recording(False)`` turns it off again: solves run bare, with nothing written and nothing
consulted.

To choose the directory, name it.  Naming it turns recording on too:

* ``bertini.records_dir("my_records")`` in your script, for every solve that follows (see
  :doc:`../../formulating_and_solving/parameter_homotopy/index` for it in action);
* ``directory="my_records"`` in a call to :func:`bertini.solve`, for that solve only;
* the ``BERTINI_RECORDS_DIR`` environment variable, for a whole program.

After ``bertini.recording(False)``, none of those three records anything until
``bertini.recording(True)``.

The command line program, ``bertini2``, has the environment variable as its switch::

   BERTINI_RECORDS_DIR=bertini_records bertini2 input

**With recording off there is nothing to resume from.**  Turn it on before a computation you
would not want to repeat.

The three verbs
---------------

.. testcode::

   import bertini as pb

   x, y = pb.Variable('x'), pb.Variable('y')
   s = pb.System()
   s.add_variable_group(pb.VariableGroup([x, y]))
   s.add_function(x**2 + y**2 - 1)
   s.add_function(x - y)

   import tempfile, os
   where = os.path.join(tempfile.mkdtemp(), 'records')   # a scratch spot for this tutorial

   circle = pb.solve(s, seed=42, directory=where)
   print(len(circle.solutions), 'solutions, recalled', circle.num_paths_recalled)

.. testoutput::

   2 solutions, recalled 0

Solve it *again* — same system, same seed — and nothing is recomputed: the answers come
back from the records.

.. testcode::

   recalled = pb.solve(s, seed=42, directory=where)
   print('recalled', recalled.num_paths_recalled, 'of', recalled.num_paths)

.. testoutput::

   recalled 2 of 2

Each solution is the numpy-like point you expect, and it *remembers where it came from*:

.. testcode::

   pt = circle.solutions[0]
   print(sorted(pt.provenance))

.. testoutput::

   ['index', 'run']

``save`` anything under a name; ``load`` it back — in this session or any later one:

.. testcode::

   pb.save('my favorites', circle, directory=where)
   pb.save('notes', {'count': 2}, directory=where)
   print(pb.load('notes', directory=where)['value'])

.. testoutput::

   {'count': 2}

Seeds are identities
--------------------

``seed=42`` means the *same homotopy* — the same gamma, start points, and patch —
forever, on every machine.  A seed you liked is a run you can reproduce, share, and
resume.  Omit the seed and the solve derives one from the master seed and what it is asked
(and records it, so even accidental runs are reproducible afterward).  The solver draws its
start system, gamma and patch from streams of the seed when it solves, so the record files
your system once, however often it is solved, and nothing the seed makes again: no homotopy
and no start points.

Chains: provenance all the way back
-----------------------------------

A *chained* solve continues a previous result's solutions through a homotopy you
build — and the records follow every hop.  Chain by making a solver from the homotopy and giving its ``solve`` the result:

.. testcode::

   from bertini.nag_algorithm import straight_line_homotopy

   bigger = pb.System()
   bigger.add_variable_group(pb.VariableGroup([x, y]))
   bigger.add_function(x**2 + y**2 - 4)     # the same family, radius 2
   bigger.add_function(x - y)

   H = straight_line_homotopy(bigger, s, gamma='random')            # from the circle we already solved
   solver = pb.HomotopySolver(H)
   solver.record_to(where)
   pb.random.set_random_seed(42)
   larger_circle = solver.solve(circle)
   print(len(larger_circle.solutions))

.. testoutput::

   2

Every new endpoint remembers which point it came from.  ``provenance`` walks the
chain back to the very beginning — through as many runs as it takes, including runs
written by the command-line ``bertini2``:

.. testcode::

   trail = pb.provenance(larger_circle.solutions[0], directory=where)
   print(trail[0]['run'] == larger_circle.run_id)
   print(trail[-1]['kind'])

.. testoutput::

   True
   start_label

``recorded_solutions`` reads any run's solutions straight from its answers — no solver
object, any session, any machine — as points that chain directly.  Each has the index it has
among the run's solutions, so a solve from them is the same ask as a solve from the result
itself, and is recalled.  ``recorded_endpoints`` reads the endpoint of each path instead, never
grouped into solutions:

.. testcode::

   cold = pb.recorded_solutions(circle.run_id, directory=where)
   print(len(cold), cold[0].provenance['run'] == circle.run_id, [p.index for p in cold])

.. testoutput::

   2 True [0, 1]

A solve from a recorded run's solutions files no start points: its record names the earlier
run, whose answers hold them, and each path's solution there.

Start points that are *your* data (arrays, not a prior result) are archived as a
**given**: provenance bottoms out honestly at what you supplied.  And margin notes
travel with the points:

.. testcode::

   pb.annotate(larger_circle.solutions[0], 'note', 'the positive branch', directory=where)

Tracking a recorded run again
-----------------------------

Solving again *recalls* the answers.  To really track the paths again -- to watch one with an
observer, or to check an old answer -- use :func:`bertini.records.retrack`.  It needs only the
directory, not the script that made the run: the system, the kind of start system, the settings
and the seed are in the records, and the solve builds its start system, gamma and patch again
from them, checking the homotopy it builds against the one the run's ask names.

.. testcode::

   retracked = pb.records.retrack(circle.run_id, directory=where)
   print('recalled', retracked.num_paths_recalled, 'of', retracked.num_paths)
   print(all((a == b).all() for a, b in zip(retracked.solutions, circle.solutions)))

.. testoutput::

   recalled 0 of 2
   True

``paths=[1]`` tracks only that path, ``observers=[...]`` attaches observers of the solve first,
and ``observe_paths={'samples': 'SampleSequenceCollector'}`` gives each path tracked an observer of
its own, as ``solver.observe_paths`` does.  Nothing is recorded.

A complete runnable chain lives in ``python/examples/chained_homotopies.py``.

Records directory contents
---------------------------

Nothing here needs bertini to read — three stores, separated by concern::

   README.txt      what this is, and the record format (b2rec/2) — self-contained
   LINES.json      in words, what every kind of line of a run's files holds and what
                   every field means; written once, and named by every run's header
   INDEX.txt       one line per run: when, what, how many paths, how many solutions.
                   Written only when you ask, by bertini.records.refresh_index()
   history/        WHAT WAS ASKED, WHEN: run headers, saved results, annotations —
                   one JSON object per line (grep / jq / pandas), every line small,
                   referring into the other two stores by id
   runs/           WHAT WAS COMPUTED: two files per run.  The run's file, <run>.jsonl,
                   holds the ask and the answers: a header saying what was asked and
                   by whom; then what each path runs with (for a parameter homotopy:
                   gamma, each distinct set of parameter values, each homotopy some path has; for
                   every solve: the path table); then the answers: the outcome of the
                   crossing check, a line with the thresholds and the counts of paths
                   by how they ended, and one line for each target with its solutions,
                   their points in your variables.  The paths file, <run>.paths.jsonl,
                   names the fields of a row on its first line, then has one row per
                   tracked path: its status, where it reached the endgame, its
                   endpoint, and the metadata of its track and its endgame, field by
                   field
   definitions/    WHAT THINGS ARE: the inputs, grouped by kind and named by their
                   digest -- systems/ (JSON embedding the exact canonical encoding,
                   whose sha256 IS the system's identity digest; the systems you
                   solved, each once, and the homotopies you built and solved),
                   parameter_homotopies/ (a family's parameter homotopy with no values,
                   filed once however many members a sweep solves), configs/ (JSON),
                   start_points/ (the distinct points each run's paths start from, each
                   once, a file for each set, unless they are the start system's of a
                   solve of a system, which the seed makes again, or an earlier run's
                   solutions), givens/ (your data, byte-exact)

A run's answers are plain JSON, so a few lines of Python's ``json`` read them without bertini:
the last ``answers`` line says how many ``target`` lines follow it, and each target line names its
parameter values by their place among the run's ``parameter_values`` lines.  A run's file with no
answers is a run that did not finish.

The command line gets the same treatment: with ``BERTINI_RECORDS_DIR`` naming a directory —
a project directory on a cluster, never scratch — running ``bertini2`` on an input file
records there, beside your familiar Bertini 1 files (``main_data``, ``finite_solutions``,
...), and a killed run *finishes* when you simply run the same command again.  Under MPI,
pass ``mpirun -x BERTINI_RECORDS_DIR``; only the manager rank writes.

Reading records back into Bertini 2
------------------------------------

Four tools read the plain records back — any directory, any producer, no solver
objects: :func:`bertini.recorded_solves` and :func:`bertini.tracks` (pandas DataFrames of the
solves, with whether each is complete, and of the tracked paths; ``recorded_solves(family=system)``
keeps the solves of one family), :func:`bertini.provenance_graph` (a networkx graph of
the points), and :func:`bertini.plot_chain` (the chain drawn left to right).  They
are the subject of :doc:`../chained_homotopies/index`.

The solver objects expose the same machinery —
``solver.record_to(path)``, and a result's ``num_paths_recalled`` and ``run_id``
— and the full record schema is documented in ``docs/records/b2rec-2.md``.  A directory written
in the earlier format, ``b2rec/1``, is refused with a sentence saying so; bertini2 3.x and 4.x
read it.
