🔎 Full API reference
=====================

The exhaustive, auto-generated reference: every public module in :mod:`bertini`, produced by
*walking the package* at build time.  Nothing here is hand-maintained, so it always matches the
code -- when the namespace changes, this follows.

For the everyday API -- the common types and functions you reach for constantly -- see the curated
pages; this page is the complete index for when you need to find something specific.

Looking for a **setting**?  The ``*Config`` classes below list their fields, but not their
defaults or where they live in a solve.  :doc:`/detailed/configuration` collects every setting in
the library with its default, including the tracker settings that have no config class at all and
so appear in no listing here.

Catching an **error**?  Everything bertini raises on purpose is a ``bertini.Error``, apart from an
index outside its range, which is an ``IndexError``.  The class says what you can do about it:

.. list-table::
   :header-rows: 1
   :widths: 25 45 30

   * - class
     - what to do
     - also a
   * - ``InvalidArgument``
     - pass a different argument
     - ``ValueError``
   * - ``InvalidOperation``
     - do something else to the object first, or use another
     -
   * - ``UnsuitableSystem``
     - use a different system or method
     - ``ValueError``
   * - ``ParseError``
     - fix the text or file
     - ``ValueError``
   * - ``NotSupported``
     - bertini cannot do this yet
     - ``NotImplementedError``
   * - ``InternalError``
     - report it: this is a bug in bertini
     -
   * - ``NumericalError``
     - the numbers failed; inside a solve this ends one path, not the solve
     - ``ArithmeticError``
   * - ``IncompatibleObserver``
     - add the observer to the kind of object it watches
     - ``TypeError``

``bertini.Error`` is a ``RuntimeError``, so ``except RuntimeError`` catches them too.

.. The flat re-exported surface is SHOWN here, but the canonical cross-reference targets
   live on the submodule pages (where each object is defined), so :no-index: avoids
   duplicate-target warnings from the re-exports.
.. automodule:: bertini
   :members:
   :undoc-members:
   :show-inheritance:
   :no-index:

.. rubric:: Submodules

.. currentmodule:: bertini

.. autosummary::
   :toctree: _autosummary
   :recursive:

   algorithms
   config
   endgame
   interval
   logging
   multiprec
   nag_algorithm
   operators
   parallel
   parse
   random
   records
   symbolics
   sympy_bridge
   system
   tracking
