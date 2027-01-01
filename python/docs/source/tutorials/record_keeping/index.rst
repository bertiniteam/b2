The record-keeping system
***************************

Solving systems using numerical algebraic geometry can be expensive.  So we implemented a recording system.  Turn it on with
``bertini.recording(True)``, and when you solve a system, the results are automatically saved to disk
in a way that lets re-solves of the exact same system with the same settings
recall those solutions.  So solving writes a durable, plain-text structured records directory, and
recalls from it so reruns are instant and crashes resume about where they left off.
It is off until you ask for it, so a quick computation writes no files.
These tutorials teach about the recording system:
the automatic records every solve keeps once recording is on, and how chained solves thread provenance through
them.  I hope you like it!

.. toctree::
   :maxdepth: 1

   automatic_record_keeping/index
   chained_homotopies/index
   continuing_a_computation/index
