🌀 Homotopy Basins
******************

.. image:: homotopy_basins.png
   :width: 100%
   :align: center
   :alt: regions of striped color in the complex c-plane, separated by eight bright arcs that
         start on a circle and leave the frame toward the lower right

The Homotopy Basins image depicts twist and computational effort in running a numerical homotopy.  Each pixel of this picture is a single zero-dimensional solve.  The coordinates are the complex
plane of the parameter :math:`c` in the family

.. math::

   f(x; c) = x^9 - 9x - c .

For the value of :math:`c` at a pixel, the nine roots of :math:`f` are found by tracking the nine
paths of the total-degree homotopy

.. math::

   H(x,t) = \gamma\, t\,(x^9 - 1) + (1-t)\,(x^9 - 9x - c)

from the ninth roots of unity at :math:`t=1` to :math:`t=0`, in double precision, with the same
:math:`\gamma` at every pixel.
Of course, the nine roots of :math:`f` at :math:`c` do not depend on how they are computed.
Instead, each pixel's color depicts which path ends at which root.

Let :math:`\zeta = e^{2\pi i/9}` (a ninth root of unity), and let :math:`x_k(c)` be the endpoint of the path that starts
at :math:`\zeta^k`.  The picture is drawn from

.. math::

   s(c) = \sum_{k=0}^{8} \zeta^k \cdot x_k(c) .

The plain sum of the endpoints would be the sum of the roots.
Weighting by :math:`\zeta^k` makes :math:`s` depend on the
assignment of roots to paths: if the endpoints of paths :math:`j` and :math:`k` trade places,
:math:`s` changes by :math:`(\zeta^j-\zeta^k)(x_k-x_j)`.

The color of a pixel is made from three numbers: the phase of :math:`s`, the size of :math:`s`,
and the number of steps the tracker took.

* **Hue** is the phase of :math:`s`.
  Where the assignment does not change, :math:`s` is an
  analytic function of :math:`c` and the hue varies smoothly; around a zero of :math:`s` it runs
  once through every color.
* **The black bands** are contour lines of :math:`|s|`.  The size of :math:`s` is not used as
  brightness directly: over this picture :math:`|s|` runs from about 0.0001 to about 5, and more
  than half of the picture has :math:`|s|` below a tenth of its largest value, so most of it
  would be nearly black.  Instead the brightness is

  .. math::

     \tfrac12 + \tfrac12 \cos\bigl(2\pi \cdot 2.2 \cdot \log|s|\bigr),

  which goes from bright to black and back to bright each time :math:`|s|` changes by a factor
  of :math:`e^{1/2.2} \approx 1.58`.  So a black band is a curve along which :math:`|s|` is
  constant, and :math:`|s|` differs by that factor between one band and the next.  The bands are
  close together where :math:`|s|` changes quickly and absent where it is nearly constant.
* **White** is the number of steps the tracker took at the pixel, counted above its smooth
  background over the frame.  It is added to the brightness and taken out of the saturation, so
  the arcs, where the tracker took the most steps, are white.

To see what the cosine does, here is the same picture without it.  The brightness is
:math:`\log|s|` itself, from black where :math:`|s|` is smallest to bright where it is largest;
the hue and the white arcs are as before.

.. image:: homotopy_basins_without_cosine.png
   :width: 100%
   :align: center
   :alt: the degree-9 picture without bands: smooth color, bright in the lower right and
         fading to dark toward the other edges, with the same white arcs

The size of :math:`s` is largest toward the lower right, where the arcs leave the frame, and
smallest far from the origin on the other sides.  The black bands of the first picture are the
contour lines of this brightness, one for each factor of 1.58 in :math:`|s|`.

The numbers :math:`s` and the step count come from tracking.  How they are drawn is a choice,
made by eye: the cosine of the logarithm and the 2.2 in it, and how much white a step count
gives.

A region in which the assignment is constant is a basin, by analogy with the basins of Newton's
method.  Where the assignment changes, the hue jumps.

Basin boundaries
=================

The boundary between two basins is made of the values of :math:`c` for which the homotopy passes
through a singular system at some :math:`t` in :math:`(0,1)`.  Two paths meet there, and on the two
sides of the boundary they continue to each other's roots.

Dividing :math:`H` by :math:`1-t` and writing :math:`\mu = \gamma t/(1-t)`, the conditions
:math:`H = 0` and :math:`\partial H/\partial x = 0` become :math:`x^8 = 1/(1+\mu)` and
:math:`c = -8x - \mu`, so the boundary is

.. math::

   c(\mu) = -\,\frac{8\,\zeta_8}{(1+\mu)^{1/8}} - \mu,
   \qquad \mu \in \gamma\cdot(0,\infty), \quad \zeta_8^8 = 1,

one arc for each eighth root of unity.  As :math:`t \to 0` an arc ends at :math:`c = -8\zeta_8`,
a branch point of the family: a value of :math:`c` at which :math:`f` itself has a double root.
As :math:`t \to 1` it goes to infinity in the direction of :math:`-\gamma`.

The same picture as a map, with the eight branch points marked on the circle :math:`|c| = 8`,
the point :math:`\gamma`, and a dashed line from the origin toward :math:`-\gamma`:

.. image:: homotopy_basins_annotated.png
   :width: 100%
   :align: center
   :alt: the degree-9 picture with Re(c) and Im(c) axes, the eight branch points marked on
         the dotted circle of radius 8, the point gamma, and a dashed line from the origin
         toward minus gamma, parallel to the arcs where they leave the frame

The arcs are the reason a homotopy carries :math:`\gamma`.  For one fixed :math:`\gamma`, the
target systems whose paths meet a singular system are exactly these arcs, a set of measure zero in
the :math:`c`-plane; another :math:`\gamma` gives other arcs from the same eight branch points.  A
target that is not on an arc has nine paths that stay apart.  Near an arc the paths pass near a
singular system, the tracker shortens its steps, and the step count rises.

Degree five
===========

The same construction for :math:`f(x;c) = x^5 - 5x - c` has four branch points, at
:math:`c = \pm 4` and :math:`c = \pm 4i`, and four arcs:

.. image:: homotopy_basins_teaching.png
   :width: 85%
   :align: center
   :alt: the degree-5 picture: four bright arcs between regions of striped color

.. image:: homotopy_basins_teaching_annotated.png
   :width: 92%
   :align: center
   :alt: the degree-5 picture with Re(c) and Im(c) axes, the four branch points marked on
         the dotted circle of radius 4, the point gamma, and a dashed line from the origin
         toward minus gamma

A small loop in the :math:`c`-plane around one of the branch points is a monodromy loop: it
exchanges the two roots that meet there.  The
:doc:`Monodromy Loom </showpieces/monodromy_loom/index>` tracks the five roots of this family
as :math:`c` goes around all four.

Evidence of numerical mistakes
================================

The degree-9 image is super interesting because it contains visual evidence of numerical problems.

In the lower right of the degree-9 picture there are "patches" with a sharp edge that is not an
arc.  Inside, two of the nine paths ended at the same root of
:math:`f`, and one root was reached by no path.  Every path there returned
``SuccessCode.Success``.  The tracker stepped from one path onto a neighboring one, a path
crossing, and nothing in what it returned says so.  The patches are visible because :math:`s`
depends on the assignment of roots to paths.  Counting the distinct endpoints at each pixel finds
them without a picture.

Of the 810,000 pixels of the degree-9 picture, 1784 (0.22%) have two paths at one root, and at
each of them all nine paths reported success.  No path failed anywhere in either picture, and the
degree-5 picture has no such pixel.

For a given :math:`c`, the homotopy is singular at nine
complex values of :math:`t`, those with

.. math::

   (1+\mu)\,(c+\mu)^8 = 8^8, \qquad \mu = \frac{\gamma t}{1-t} .

On an arc, one of the nine lies on the tracked segment :math:`0 < t < 1`.  Far from the origin in
the direction of :math:`-\gamma`, eight of the nine lie close to the segment and to each other:
at :math:`c = 18.46 - 3.67i`, inside a patch, they are between 0.002 and 0.02 from the segment,
all near :math:`t = 0.95`.  At :math:`c = -18 + 3i`, as far from the origin in the opposite
direction, none is closer than 0.044.  So for the pixels toward the lower right, all the paths
pass near singular systems soon after they start.  (Claude wrote this)

The tracking tolerance decides the outcome.  At :math:`c = 18.4557 - 3.6712i` a tolerance of
:math:`10^{-6}`, the one used for the picture, gives eight distinct endpoints, and
:math:`10^{-7}` gives nine.  Over the whole degree-9 picture, :math:`10^{-7}` leaves 620 pixels
with two paths at one root (``homotopy_basins.py --frame hero --tolerance 1e-7``).

A zero-dimensional solve checks for path crossings at the endgame boundary: it compares the paths' points at the endgame boundary,
and tracks again, with tighter settings, any two that agree
(:doc:`/tutorials/settings_and_precision/crossed_paths/index`).  This picture uses the tracker
alone, from :math:`t=1` to :math:`t=0`, so nothing makes that check.

Interpret this as a need for better path crossing detection methods,
and that tracker settings really matter.

Rendering
============

The homotopy at one pixel is built from exact numbers and tracked with a
``DoublePrecisionTracker``:

.. literalinclude:: homotopy_basins.py
   :language: python
   :start-at: def _track_pixel(
   :end-at: return (ends

Pixel coordinates are rounded to millionths so that :math:`c` is an exact rational, and
:math:`\gamma` is fixed, so nothing in the computation is random.  The tracked numbers are saved,
and ``homotopy_basins.py --render-only`` draws the images from them without tracking again.

See also
========

* the :doc:`Monodromy Loom </showpieces/monodromy_loom/index>` -- one loop around the branch
  points, a few paths;
* :doc:`the Nebula </showpieces/nebula/index>` -- one solve, every path, every step.



AI disclosure
===============

I wrote this using the help of agentic AI.  I hope you enjoy my content.  I'm having fun experimenting
and creating, doing my best to make high-quality beautiful mathematical art, and explain it.
My dreams are big, and using AI is helping.

This piece is the result of prompting Claude to help make something fractal-like, something psychedelic, that could only be made using homotopy continuation. I asked the AI to propose three ideas, and this was the one I liked the best.  I was in Vienna for FoCM 2026.
