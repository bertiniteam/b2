🌌 The Nebula
*************

Most pictures of a solve show the answers.  This one shows the paths: one zero-dimensional solve,
every path, every step, exposed onto a single frame like a long exposure.

.. image:: nebula.png
   :width: 92%
   :align: center
   :alt: gold strands of tracked paths landing in a row on the real axis, over a dim blue web of four thousand other paths

These are the numerically tracked paths of a total-degree homotopy for the equilibria of the **Kuramoto model** of
seven coupled oscillators: 4096 paths, ending at 126 equilibria, of which 72 are real.  The
frame is the complex plane of one coordinate, :math:`s_0 = \sin\theta_0`, around the real segment
:math:`-1 \le s_0 \le 1` where every real equilibrium lies.  The gold strands are the 72 paths that
end at real equilibria: they come in, turn orange as they become real, and land on the real
axis.  The paths that remained complex are the blue web behind.
This solve runs in double precision in about six
seconds on one thread.

Brightness is time
================================

To see what the picture is made of, let's start with a smaller system: a Noonburg-style network of six
neurons, :math:`x_i(1 + \sum_{j \neq i} x_j^2) - 1 = 0`, with **729 paths** and **717 solutions**.

.. image:: nebula_teaching.png
   :width: 88%
   :align: center
   :alt: two wing-like plumes of cyan and violet filaments, 729 tracked paths of the Noonburg system

Each filament is one path.  The exposure for this picture deposits light by time::

    brightness  ~~  path segment duration

Between two tracked samples, the tracker spends some path time :math:`|\Delta t|`.  That much
light is spread evenly along the segment joining them.  A path that moves slowly is bright; a path
moving fast spreads the same light along a longer trail.  The light of a segment does not depend on
how many samples the tracker left on it: refine the tolerances until the step count doubles and the
picture does not change.  Weighting by step count would depict the stepper; weighting by path time
draws the path by effort.

Color corresponds to :math:`\log |t|`: cyan where each path starts at :math:`t = 1`, through
violet, to white as the endgame closes in, so the direction of time can be seen.

Depicting paths becoming real
===============================

The Kuramoto frame counts time differently, to show how a path becomes real.

Let's measure how far a point is from real space by

.. math::

   \rho = \frac{\lVert \operatorname{Im} x \rVert}{\lVert x \rVert},

which is 0 when every coordinate is real.  Every path starts complex (:math:`\rho \approx
0.7` at the start system).  Near a nonsingular real endpoint :math:`\rho` falls in proportion to
:math:`|t|`.  A path that ends real becomes real only in the last few percent of its path time,
and in path time that stretch would get only a few percent of its light.

The hero frame therefore deposits light per decade of :math:`|t|`: a segment carries
:math:`|\Delta \log |t||` instead of :math:`|\Delta t|`.  Every decade of the approach gets the same
light, and the stretch where a path becomes real is as bright as all of its track before it.

Color in this picture is :math:`\log_{10}\rho`: blue while a point is complex, orange to gold as it becomes
real.  Every path starts blue, and only the ones that become real change color.
Two more choices make the real paths readable among four thousand others:

* **Complex and real paths are exposed differently**  The paths that end at real equilibria, as the solver classifies them, are
  exposed on their own; every other path is a second exposure in flat blue, added at a quarter of
  its brightness.  Within each exposure, brightness is still time.
* **Tone is curved to keep hue.**  The film curve :math:`1 - e^{-kb}` is applied to each pixel's
  brightest channel and the color scaled with it, so a bright gold pixel stays gold instead of
  bleaching to white.

The Kuramoto model
=====================

The Kuramoto model describes oscillators with different natural frequencies :math:`\omega_i`, coupled
with strength :math:`K`, pulling themselves toward synchrony.  Its equilibria satisfy

.. math::

   \omega_i - \frac{K}{n} \sum_{j} \sin(\theta_i - \theta_j) = 0, \qquad i = 1, \dots, n,

which gives a square polynomial system with :math:`s_i = \sin\theta_i`, :math:`c_i = \cos\theta_i`
and :math:`s_i^2 + c_i^2 = 1`.  Rotating every phase by the same angle maps equilibria to
equilibria, so one oscillator is fixed at :math:`\theta = 0`; and summing the equations shows the
frequencies must sum to zero, so the last one is derived from the others.  For :math:`n = 7` and
:math:`K = 1` we have 12 equations in 12 unknowns, each of degree 2,
so 4096 paths in a total degree start system.

The model on any graph of :math:`n` vertices has at most :math:`\binom{2n-2}{n-1}` isolated complex
equilibria (924 for :math:`n = 7`), a bound due to Baillieul and Byrnes
:cite:`BaillieulByrnes1982`, as stated by Chen, Davis and Mehta :cite:`ChenDavisMehta2018`, who
compute the exact number for trees and cycles.

The real equilibria are the phase-locked states.  How many there are depends on where the
frequencies lie relative to the real discriminant of the system, which divides frequency space into
many chambers; the count is constant inside each and changes by two at a wall, where two real
equilibria meet and leave as a complex-conjugate pair.  Scaling the frequencies up, away from
synchrony, the real equilibria leave in pairs.

Other notes about these images
=================================

**Use the power-series endgame to get monotone paths in t.**
Do not use Cauchy to draw this picture.  The Cauchy endgame samples in circles around
:math:`t = 0`, so :math:`|t|` is not monotone along a path and its samples can jump back to the
endgame boundary, which the exposure would draw as a streak across the frame.  In contrast, the power-series
endgame approaches :math:`t = 0` along the real segment.  (The :doc:`Flight Recorder </showpieces/flight_recorder/index>` made the
same choice for the same reason.)

**Collect paths using an observer.**  The solver used for this piece
puts a ``PathDataCollector`` on each path
(see ``solver.observe_paths``) and hands each finished path to a callback which keeps its samples as
arrays and releases the collector.


**Reproducible.**  The start system is drawn from a fixed seed, set immediately before the solver is
built.  Every solve is saved with every tracked sample, so frames can be re-rendered at any size
without solving again (``nebula.py --render-only``).

.. literalinclude:: nebula.py
   :language: python
   :start-at: def expose_reality(
   :end-at: return real_buf, rest_buf, e1 + e2

See also
=====================================

Several showpieces trace the similar machinery at three different scales:

* the :doc:`Monodromy Loom </showpieces/monodromy_loom/index>` -- one loop, a few paths, drawn as
  individual braided strands;
* the Nebula -- one solve, every path, every step;
* :doc:`Homotopy Basins </showpieces/homotopy_basins/index>` -- every solve, endpoints only, a
  raster of parameter space.

AI disclosure
===============

I wrote this using the help of agentic AI.  I hope you enjoy my content.  I'm having fun experimenting
and creating, doing my best to make high-quality beautiful mathematical art, and explain it.
My dreams are big, and using AI is helping.

Hyper-specific AI-generated rendering notes
----------------------------------------------

**Sub-pixel segments.**  Depositing :math:`E / L` per unit length is right until a segment lands
inside one pixel and :math:`1/L` grows without bound.  Spreading the same energy :math:`E` over
:math:`\max(1, \lceil L / \delta \rceil)` subsamples is the same for long segments and puts all of
it in one pixel for short ones.  ``nebula.py --selftest`` checks that the exposure conserves energy,
in path time and in log time.
