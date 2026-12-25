"""The Nebula.

A showpiece: **one solve, every step**.  Where Homotopy Basins photographs *parameter* space --
many solves, one endpoint each -- the Nebula photographs *solution space in transit*.  Take a single
polynomial system with a lot of paths (cyclic-7: 5040 total-degree paths), track every one of them
from t=1 to t=0, keep **every accepted tracker step** along the way, project each C^n sample down to
a plane, and expose all of it onto one additive buffer.  Thousands of translucent trails pile up
into a gas cloud: bright knots where paths converge on solutions, filaments where bundles of paths
shear past the discriminant, voids where nothing travels.

It is a long exposure, and the exposure is literal:

    brightness  =  time spent

Each segment between two tracked samples carries the path-time ``|dt|`` the tracker spent crossing
it, spread evenly along the segment's footprint.  A path that crawls burns bright; a path that
races to infinity leaves a faint comet streak.  Brightness is *dwell*, spatially resolved -- and
because the energy of a segment is fixed regardless of how many samples the tracker chose to leave
on it, the picture is of the **path**, not of the stepper.  Nothing here is a synthetic texture:
every photon is real tracked data.

Channels (all honest)
---------------------
* **position**  -- a fixed complex-linear functional ``l(x) = sum a_k x_k``, plotted as
  ``(Re l, Im l)``.  Choosing ``l`` is this piece's composition knob (gamma was Basins').
* **brightness** -- dwell, as above.
* **colour**    -- temperature by ``log|t|``: cool where the path starts, white-hot in the endgame.
  Flow direction without arrows, and the knots at the solutions come out incandescent.
  (Note that colouring by ``arg l(x)`` would be *degenerate*: position already IS ``(Re l, Im l)``,
  so ``arg l`` is nothing but the screen polar angle -- a pinwheel carrying no information.)

Why the power-series endgame
----------------------------
The Cauchy endgame samples in *circles* around t=0, so ``|t|`` is deliberately multi-sheeted and
non-monotone, and a path's data can teleport back to the endgame boundary.  The power-series endgame
descends radially instead: measured over 5880 cyclic-5/6/7 paths, ``|t|`` is monotone on **every**
path and there are **zero** teleports.  The same lesson was learned the hard way by the Flight
Recorder showpiece (commit 0cbc7567).  It also keeps the piece cheap: under Cauchy, samples/path
explode superlinearly (259 -> 970 -> 11861 for n=5,6,7) and cyclic-7 becomes a ~29-hour render;
under power-series they stay flat (202 -> 462 -> 335) and cyclic-7 is **68 seconds**.

Determinism
-----------
There is a genuine random draw here (the total-degree start system and its gamma), unlike Basins
where every coefficient is exact.  So the seed IS the parameter: ``bertini.random.set_random_seed``
immediately before building, and ``num_threads = 1``.  Serial is not a compromise -- with a Python
observer attached, threading is ~7x *slower* (12 threads convoy on the GIL, one acquire per step).

Regenerated through ``tools/refresh_doc_artifacts.py`` (see that tool).  This is a raster showpiece:
PNG only (the image IS an accumulation buffer; there is no meaningful vector form), so it is exempt
from the tutorial figures' png+svg rule.  It is NOT a doctest -- the docs page embeds the
pre-rendered image.

Run standalone:  python nebula.py
"""

import argparse
import datetime
import importlib.metadata
import math
import os
import time
from fractions import Fraction

import numpy as np

import bertini
import bertini.nag_algorithm
from bertini import ZeroDimSolver

_OUT = os.path.dirname(os.path.abspath(__file__))

# supersampling: expose at SS x the output size, box-downsample for silky filaments
_SS = 2

# a segment whose |t| RATIO to the previous sample exceeds this is a teleport, not a step.
# Power-series never produces one (measured: 0 in 5880 paths), but the Cauchy endgame does -- a jump
# back to the endgame boundary is ~512x, while a legitimate Cauchy chord dips only ~1.95x.  |dt|
# alone CANNOT discriminate: a teleport's |dt| is ~0.0998, inside the max_step_size=0.1 cap.
_TELEPORT_RATIO = 3.0

# subsample spacing along a segment, in pixels, when rasterising the polyline
_STEP_PX = 0.5


# --- the subjects ---------------------------------------------------------------------------------

def cyclic_system(n):
    """The cyclic-n system: n! total-degree paths (cyclic-7 -> 5040).  Highly symmetric."""
    x = [bertini.Variable('x' + str(i)) for i in range(n)]
    y = list(x) + list(x)
    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(x))
    for ii in range(n - 1):
        sys_.add_function(np.sum([np.prod(y[jj:jj + ii + 1]) for jj in range(n)]))
    sys_.add_function(np.prod(x) - 1)
    return sys_


def noon_system(n, c=None):
    """The noon-n benchmark -- Noonburg's neural network, ``3**n`` paths::

        x_i * (sum_{j != i} x_j^2)  -  c * x_i  +  1  =  0,     i = 1 .. n

    A Lotka-Volterra-style model of n interacting neurons (Noonburg, 1989), and a long-standing
    benchmark family for polynomial system solvers; the standard member is ``c = 11/10``, which is
    the default here.  Exact rational, per the coercion doctrine.
    """
    from fractions import Fraction
    c = Fraction(11, 10) if c is None else Fraction(c)
    x = [bertini.Variable('x' + str(i)) for i in range(n)]
    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(x))
    cc = bertini.to_symbolic(c)
    for i in range(n):
        sys_.add_function(x[i] * np.sum([x[j]**2 for j in range(n) if j != i]) - cc * x[i] + 1)
    return sys_


def noonburg_like_system(n):
    """A Noonburg-*style* neural network, ``3**n`` paths -- and NOT the noon-n benchmark::

        x_i * (1 + sum_{j != i} x_j^2)  -  1  =  0,     i = 1 .. n

    Be precise about what this is, because it is the Nebula's teaching frame and it would be easy
    to mis-cite.  It is a sibling of :func:`noon_system`, not a member of it: writing noon's form as
    ``x_i sum_{j != i} x_j^2 - c x_i + 1``, this has the ``x_i`` coefficient of ``c = -1`` but the
    opposite constant.  Substituting ``x -> -x`` does carry it onto noon at ``c = -1``, so the two
    have mirror-image *solution sets*.

    Their **paths differ regardless**, which is what matters to a picture of paths: a total-degree
    homotopy runs from a FIXED start system to the target, so reflecting the target does not reflect
    the journey.  Measured, this system leaves 108k tracked samples where noon at ``c = -1`` leaves
    25k, and the two render quite differently.  This one fans into two broad wings; it was chosen by
    looking.
    """
    x = [bertini.Variable('x' + str(i)) for i in range(n)]
    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(x))
    for i in range(n):
        sys_.add_function(x[i] * (1 + np.sum([x[j]**2 for j in range(n) if j != i])) - 1)
    return sys_


def katsura_system(n):
    """The Katsura-n system: 2^n paths.  A classic, and not symmetric."""
    x = [bertini.Variable('x' + str(i)) for i in range(n + 1)]

    def u(k):
        return x[abs(k)] if abs(k) <= n else None

    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(x))
    for i in range(n):
        terms = [u(j) * u(i - j) for j in range(-n, n + 1)
                 if u(j) is not None and u(i - j) is not None]
        sys_.add_function(np.sum(terms) - u(i))
    sys_.add_function(np.sum([u(j) for j in range(-n, n + 1) if u(j) is not None]) - 1)
    return sys_


def kuramoto_frequencies(n, seed=0, spread=Fraction(1, 10)):
    """``n`` distinct natural frequencies summing to zero, exact, no larger than ``spread``.

    Drawn from the grid of hundredths in ``[-spread, spread]`` without replacement; the last one is
    ``-sum`` of the others, and the draw is repeated until all ``n`` are distinct and inside the
    range.  Repeated frequencies are not generic: two oscillators with the same frequency can be
    swapped, and the system then has fewer equilibria than the model's count.

    Parameters
    ----------
    n : int
        The number of oscillators.
    seed : int
        Seed of the draw.
    spread : Fraction
        The largest frequency allowed, in units of the coupling ``K = 1``.  Small against ``K``,
        the oscillators can lock, and the system has real equilibria.

    Returns
    -------
    list of Fraction
    """
    rng = np.random.default_rng(seed)
    m = int(spread * 100)
    while True:
        omega = [Fraction(int(k), 100) for k in rng.choice(np.arange(-m, m + 1), n - 1, replace=False)]
        omega.append(-sum(omega))                # sum omega_i = 0, or there is no equilibrium
        if len(set(omega)) == n and abs(omega[-1]) <= spread:
            return omega


def kuramoto_system(n, seed=0, spread=Fraction(1, 10), frequencies=None):
    """Equilibria of the Kuramoto model: ``n`` coupled oscillators, ``4**(n-1)`` paths.

    Parameters
    ----------
    n : int
        The number of oscillators.
    seed, spread
        Draw the frequencies with :func:`kuramoto_frequencies`, unless ``frequencies`` is given.
    frequencies : list of Fraction, optional
        The ``n`` natural frequencies, exact and summing to zero.

    Returns
    -------
    bertini.System

    The Kuramoto model is how a crowd of oscillators with different natural frequencies pulls
    itself into synchrony -- fireflies flashing together, a power grid locking to 50 Hz.  Its
    equilibria satisfy

        omega_i  -  (K/n) * sum_j sin(theta_i - theta_j)  =  0 ,

    which is not polynomial until you set ``s_i = sin theta_i``, ``c_i = cos theta_i`` and carry
    ``s_i^2 + c_i^2 = 1`` along; then ``sin(theta_i - theta_j) = s_i c_j - c_i s_j`` and the whole
    thing is a square polynomial system.  That algebraization is exactly how the model's equilibria
    have been *counted* by homotopy continuation, so this is a system Bertini is genuinely for.

    Two constraints the mathematics imposes, both load-bearing:

    * **Gauge.** Rotating every phase by the same angle maps equilibria to equilibria, so the
      solution set is positive-dimensional (curves, not points) and a zero-dim solve would be
      meaningless.  Pin the last oscillator at ``theta = 0`` (``s = 0``, ``c = 1``) to quotient the
      symmetry out.
    * **Frequencies must sum to zero**, or no equilibrium exists at all: summing the equations
      kills the coupling term (it is antisymmetric in i, j) and leaves ``sum omega_i = 0``.  So the
      last frequency is *derived*, never drawn.

    The frequencies are exact, distinct, and drawn from ``seed`` (:func:`kuramoto_frequencies`).
    The model on any graph of ``n`` vertices has at most ``C(2n-2, n-1)`` isolated complex
    equilibria, 924 for ``n = 7``: J. Baillieul and C. Byrnes, "Geometric critical point analysis
    of lossless power system models", IEEE Transactions on Circuits and Systems 29 (1982), 724-737,
    doi:10.1109/TCS.1982.1085093, as stated in Section 2 of T. Chen, R. C. Davis and D. B. Mehta,
    "Counting equilibria of the Kuramoto model using birationally invariant intersection index",
    SIAM Journal on Applied Algebra and Geometry 2(4) (2018), 489-507, doi:10.1137/17M1145665,
    arXiv:1708.09246, which computes the exact count for trees and cycles.  The bound is an upper
    bound; how many a given instance has is what the solve finds.  The real equilibria are the
    phase-locked states, and there are some only when the frequencies are small against the
    coupling.
    """
    if frequencies is None:
        omega = kuramoto_frequencies(n, seed=seed, spread=spread)
    else:
        omega = [Fraction(w) for w in frequencies]
        if len(omega) != n or sum(omega) != 0:
            raise ValueError(f'need {n} exact frequencies summing to zero, got {omega}')

    s = [bertini.Variable('s' + str(i)) for i in range(n - 1)]
    c = [bertini.Variable('c' + str(i)) for i in range(n - 1)]
    s_all = list(s) + [0]                        # the gauge: theta_{n-1} = 0
    c_all = list(c) + [1]

    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(s + c))
    coupling = bertini.to_symbolic(Fraction(1, n))          # K = 1
    for i in range(n - 1):
        interaction = None
        # j = i contributes sin(0) = 0; written out, s_i c_i - c_i s_i would stay in the tree,
        # and the degree read from the tree would count it (degree 2 in the pair (s_i, c_i)).
        for j in (j for j in range(n) if j != i):
            term = s_all[i] * c_all[j] - c_all[i] * s_all[j]
            interaction = term if interaction is None else interaction + term
        sys_.add_function(bertini.to_symbolic(omega[i]) - coupling * interaction)
    for i in range(n - 1):
        sys_.add_function(s[i]**2 + c[i]**2 - 1)
    return sys_


def stewart_gough_system(seed=0):
    """Forward kinematics of a Stewart-Gough platform: 8192 paths, the classic 40 poses.

    This is the problem numerical algebraic geometry grew up on -- Bertini's own authors wrote the
    book on polynomial systems arising in kinematics.  A Stewart-Gough platform is a rigid plate
    held over a base by six legs of adjustable length (flight simulators, machine tools, telescope
    mounts).  *Inverse* kinematics is trivial: pick a pose, measure the legs.  **Forward**
    kinematics is the hard one -- given the six leg lengths, where is the platform?  The famous
    answer is that a general platform admits **40** poses for the same six lengths, and that count
    was settled by homotopy continuation.

    Unknowns: a unit quaternion ``q`` for the orientation and a translation ``t``, so seven of them.
    Equations: each leg pins a distance, ``|R(q) a_i + t - b_i|^2 = L_i^2``, plus ``|q|^2 = 1``.
    ``R(q)`` is quadratic in ``q``, so each leg equation has total degree 4 and the total-degree
    homotopy tracks ``4**6 * 2 = 8192`` paths for 40 answers -- a ratio that is itself the reason
    the field invented better start systems.

    The leg lengths are not invented: a pose is *chosen* and the lengths are computed from it
    exactly, so the system is guaranteed to have that pose among its solutions.  The chosen
    quaternion is an exact unit quaternion ``(1, 2, 2, 4)/5`` -- a Pythagorean quadruple, since an
    exact rational point on the unit sphere cannot be had by rounding.
    """
    from fractions import Fraction
    rng = np.random.default_rng(seed)

    def frac():
        return Fraction(int(rng.integers(-9, 10)), 5)

    a = [[frac() for _ in range(3)] for _ in range(6)]      # platform joints, in the moving frame
    b = [[frac() for _ in range(3)] for _ in range(6)]      # base joints, in the fixed frame

    # the pose we will hide in the answer: an EXACT unit quaternion (1,2,2,4)/5, |q|^2 = 25/25 = 1
    q_star = [Fraction(1, 5), Fraction(2, 5), Fraction(2, 5), Fraction(4, 5)]
    t_star = [frac() for _ in range(3)]

    def rot(q):
        """R(q) for a UNIT quaternion q, entries quadratic in q.  Works on Fractions or on nodes."""
        w, i, j, k = q
        return [[w*w + i*i - j*j - k*k, 2*(i*j - w*k), 2*(i*k + w*j)],
                [2*(i*j + w*k), w*w - i*i + j*j - k*k, 2*(j*k - w*i)],
                [2*(i*k - w*j), 2*(j*k + w*i), w*w - i*i - j*j + k*k]]

    # the leg lengths, computed EXACTLY from the chosen pose -- so it is genuinely a solution
    R_star = rot(q_star)
    leg_sq = []
    for ai, bi in zip(a, b):
        d = [sum(R_star[r][c] * ai[c] for c in range(3)) + t_star[r] - bi[r] for r in range(3)]
        leg_sq.append(sum(x * x for x in d))

    qv = [bertini.Variable(n) for n in ('q0', 'q1', 'q2', 'q3')]
    tv = [bertini.Variable(n) for n in ('t0', 't1', 't2')]
    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(qv + tv))

    R = rot(qv)
    for ai, bi, Lsq in zip(a, b, leg_sq):
        f = None
        for r in range(3):
            d = R[r][0] * bertini.to_symbolic(ai[0]) \
                + R[r][1] * bertini.to_symbolic(ai[1]) \
                + R[r][2] * bertini.to_symbolic(ai[2]) \
                + tv[r] - bertini.to_symbolic(bi[r])
            f = d * d if f is None else f + d * d
        sys_.add_function(f - bertini.to_symbolic(Lsq))
    sys_.add_function(qv[0]**2 + qv[1]**2 + qv[2]**2 + qv[3]**2 - 1)
    return sys_


def mass_action_system(species, reactions, conserved, seed=0):
    """Steady states of a chemical reaction network under mass-action kinetics.

    The polynomials are *derived*, not transcribed: mass action is a fixed rule, so a network
    determines its own system.  For each reaction ``sum_i a_i X_i -> sum_i b_i X_i`` with rate
    constant ``k``, the flux is ``k * prod_i x_i**a_i``, and each species accumulates
    ``dx_i/dt = sum_reactions (b_i - a_i) * flux``.  Steady state sets every ``dx_i/dt = 0``.

    Those equations are never independent: a reaction network conserves things (total enzyme, total
    substrate), so the stoichiometric matrix is rank-deficient and the naive system is singular --
    a positive-dimensional solution set, useless to a zero-dim solver.  For each conservation law
    one ODE must be *replaced* by the corresponding linear conservation equation.  That is what
    ``conserved`` does, and it is what makes the system square and zero-dimensional.

    Parameters
    ----------
    species : list of str
        Species names, in order; they become the variables.
    reactions : list of (dict, dict)
        Each reaction as ``(reactants, products)``, mapping species name -> stoichiometry.  Rate
        constants are drawn as exact rationals from ``seed``.
    conserved : list of (list of str, str)
        Each conservation law as ``(species in the sum, the species whose ODE it replaces)``.  The
        conserved total is drawn as an exact rational.
    seed : int
        Seeds the rate constants and conserved totals.  Exact rationals throughout, per the
        library's coercion doctrine.
    """
    from fractions import Fraction
    rng = np.random.default_rng(seed)
    x = {s: bertini.Variable(s) for s in species}

    def rational():
        return bertini.to_symbolic(Fraction(int(rng.integers(1, 10)), 10))

    # flux of each reaction: k * prod reactant^stoichiometry
    fluxes = []
    for reactants, _ in reactions:
        flux = rational()
        for s, a in reactants.items():
            for _ in range(a):
                flux = flux * x[s]
        fluxes.append(flux)

    # dx_i/dt = sum_j (b_ij - a_ij) * flux_j
    ode = {s: None for s in species}
    for (reactants, products), flux in zip(reactions, fluxes):
        for s in set(reactants) | set(products):
            net = products.get(s, 0) - reactants.get(s, 0)
            if net == 0:
                continue
            term = net * flux
            ode[s] = term if ode[s] is None else ode[s] + term

    replaced = {victim for _, victim in conserved}
    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup([x[s] for s in species]))
    for s in species:
        if s not in replaced and ode[s] is not None:
            sys_.add_function(ode[s])
    for members, _ in conserved:
        total = None
        for s in members:
            total = x[s] if total is None else total + x[s]
        sys_.add_function(total - rational())
    return sys_


def phosphorylation_network(n, seed=0):
    """The n-site distributive sequential phosphorylation network: ``2**(3n)`` paths.

    The workhorse of chemical reaction network theory, and the standard example of
    *multistationarity* -- a cell switch.  A kinase E walks a substrate up the ladder
    ``S_0 -> S_1 -> ... -> S_n`` one phosphate at a time, a phosphatase F walks it back down, and
    each step goes through an enzyme-substrate complex::

        S_i + E <-> ES_i -> S_{i+1} + E        (i = 0 .. n-1)
        S_i + F <-> FS_i -> S_{i-1} + F        (i = 1 .. n)

    Three things are conserved -- total kinase, total phosphatase, total substrate -- so three of
    the ODEs are redundant and are replaced by those conservation laws (see
    :func:`mass_action_system`).  n=3 gives 512 paths, n=4 gives 4096.
    """
    S = ['S{}'.format(i) for i in range(n + 1)]
    ES = ['ES{}'.format(i) for i in range(n)]
    FS = ['FS{}'.format(i + 1) for i in range(n)]
    species = S + ['E', 'F'] + ES + FS

    reactions = []
    for i in range(n):                                  # kinase: S_i + E <-> ES_i -> S_{i+1} + E
        reactions.append(({S[i]: 1, 'E': 1}, {ES[i]: 1}))
        reactions.append(({ES[i]: 1}, {S[i]: 1, 'E': 1}))
        reactions.append(({ES[i]: 1}, {S[i + 1]: 1, 'E': 1}))
    for i in range(1, n + 1):                           # phosphatase: S_i + F <-> FS_i -> S_{i-1} + F
        reactions.append(({S[i]: 1, 'F': 1}, {FS[i - 1]: 1}))
        reactions.append(({FS[i - 1]: 1}, {S[i]: 1, 'F': 1}))
        reactions.append(({FS[i - 1]: 1}, {S[i - 1]: 1, 'F': 1}))

    conserved = [(['E'] + ES, 'E'),                     # total kinase, free + bound
                 (['F'] + FS, 'F'),                     # total phosphatase
                 (S + ES + FS, S[0])]                   # total substrate, in every form
    return mass_action_system(species, reactions, conserved, seed=seed)


def dense_system(num_vars, degree, seed=0):
    """A random dense system: ``degree**num_vars`` paths, no structure and no symmetry at all.

    The note's own suggestion for the true nebula -- a system with nothing special about it.  Every
    coefficient is an EXACT rational drawn from a seeded RNG, per the library's coercion doctrine,
    so the system is reproducible and no float ever reaches the function tree.
    """
    from fractions import Fraction
    rng = np.random.default_rng(seed)
    x = [bertini.Variable('x' + str(i)) for i in range(num_vars)]
    sys_ = bertini.System()
    sys_.add_variable_group(bertini.VariableGroup(x))

    def monomials(d):
        """Every exponent tuple of total degree <= d."""
        out = [()]
        for _ in range(num_vars):
            out = [e + (k,) for e in out for k in range(d + 1) if sum(e) + k <= d]
        return out

    monos = monomials(degree)
    for _ in range(num_vars):
        f = None
        for e in monos:
            if sum(e) > degree:
                continue
            c = bertini.to_symbolic(Fraction(int(rng.integers(-9, 10)), 10)) \
                + bertini.I * bertini.to_symbolic(Fraction(int(rng.integers(-9, 10)), 10))
            term = c
            for xi, k in zip(x, e):
                if k:
                    term = term * xi**k
            f = term if f is None else f + term
        sys_.add_function(f)
    return sys_


_SYSTEMS = {
    'cyclic5': (lambda: cyclic_system(5), 'cyclic-5', 120),
    'cyclic6': (lambda: cyclic_system(6), 'cyclic-6', 720),
    'cyclic7': (lambda: cyclic_system(7), 'cyclic-7', 5040),
    'noon6': (lambda: noonburg_like_system(6), 'Noonburg-style, 6 neurons', 729),
    'noon6_benchmark': (lambda: noon_system(6), 'noon-6 benchmark (c = 11/10)', 729),
    'katsura8': (lambda: katsura_system(8), 'katsura-8', 256),
    'kuramoto5': (lambda: kuramoto_system(5), 'Kuramoto, 5 oscillators', 256),
    'kuramoto6': (lambda: kuramoto_system(6), 'Kuramoto, 6 oscillators', 1024),
    'kuramoto7': (lambda: kuramoto_system(7), 'Kuramoto, 7 oscillators', 4096),
    'phos3': (lambda: phosphorylation_network(3), '3-site phosphorylation', 512),
    'phos4': (lambda: phosphorylation_network(4), '4-site phosphorylation', 4096),
    'stewart': (lambda: stewart_gough_system(), 'Stewart-Gough platform', 8192),
    'dense2': (lambda: dense_system(2, 24), 'dense random 2-var deg-24', 576),
    'dense3': (lambda: dense_system(3, 9), 'dense random 3-var deg-9', 729),
}


# --- the engine: one solve, every step ------------------------------------------------------------

def track(system_name, seed=2, max_step_size=None, mptype='double', endgame='powerseries', system=None):
    """Solve once and keep every accepted step of every path.

    Parameters
    ----------
    system_name : str
        A key of :data:`_SYSTEMS`, or, with ``system``, a name for it.
    system : bertini.System, optional
        Solve this system instead of building the one :data:`_SYSTEMS` names.
    seed : int
        The random seed.  This is the piece's only entropy: the total-degree start system and its
        gamma are drawn from it.  Set immediately before building -- a previous solve advances the
        RNG state and would change the picture.
    max_step_size : str or None
        Cap on the tracker's step size, as an EXACT rational -- pass a string ("0.005"), never a
        float.  Smaller caps sample the same path more finely (the mathematics is unchanged, and
        the dwell weighting is invariant to sampling density); ``None`` keeps the default 0.1.
    mptype : str
        ``'double'`` (fast, for prototyping) or ``'adaptive'``.
    endgame : str
        ``'powerseries'`` -- see the module docstring on why not Cauchy.

    Returns
    -------
    dict
        The cache: ``points`` (n_samples, n_vars+1) complex128 homogeneous coordinates, ``times``
        (n_samples,) complex128, ``path_id`` (n_samples,) int32; per path, in path order,
        ``path_index``, ``path_is_finite``, ``path_is_real`` and ``path_end_code`` (the endgame's
        success code), as the solver classified them; plus provenance.
    """
    if system is None:
        build, label, _ = _SYSTEMS[system_name]
    else:
        build, label = None, system_name
    bertini.random.set_random_seed(seed)       # immediately before building: the start system draws from it
    bertini.recording(False)                   # millions of throwaway samples: do not archive them
    solver = ZeroDimSolver(build() if system is None else system, mptype=mptype, endgame=endgame)
    cfg = solver.get_config(bertini.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 1                        # serial: deterministic, and faster than threading here
    solver.set_config(cfg)
    if max_step_size is not None:
        solver.get_tracker().configure(stepping={'max_step_size': max_step_size})

    # One collector per path, every path the solver starts, whatever its outcome.  Each finished
    # path is compacted to numpy and its collector released, so memory holds only the paths in
    # progress: cyclic-7's 1.7M samples kept as collectors would be gigabytes.  The splat does not
    # happen here; compacting is cheap, rendering is not.
    steps = {}              # path index -> ((n_k, n_vars+1) complex128 homogeneous, (n_k,) complex128)

    def keep(path):
        c = path.observers.steps
        steps[path.index] = (np.asarray(c.points(), dtype=np.complex128), c.times())

    solver.observe_paths(solver.observer_types.PathDataCollector, name='steps', on_path_complete=keep)
    t0 = time.perf_counter()
    solver.solve()
    dt = time.perf_counter() - t0

    order = sorted(steps)
    points = [steps[i][0] for i in order]
    times = [steps[i][1] for i in order]
    path_id = np.concatenate([np.full(len(t), i, dtype=np.int32) for i, t in zip(order, times)])
    meta = [solver.paths[i].metadata for i in order]
    cache = dict(points=np.concatenate(points), times=np.concatenate(times),
                 path_id=path_id,
                 path_index=np.array(order, dtype=np.int32),
                 path_is_finite=np.array([bool(md.is_finite) for md in meta]),
                 path_is_real=np.array([bool(md.is_real) for md in meta]),
                 path_end_code=np.array([str(md.endgame_success_code) for md in meta]),
                 system=system_name, label=label, seed=seed,
                 mptype=mptype, endgame=endgame,
                 max_step_size=str(max_step_size), n_paths=len(order),
                 n_solutions=len(solver.finite_solutions()), seconds=dt)
    cache['n_real_solutions'] = len(solver.real_solutions())
    print(f'  tracked {cache["n_paths"]} paths, {len(path_id):,} samples, '
          f'{cache["n_solutions"]} finite solutions ({cache["n_real_solutions"]} real), '
          f'{int(cache["path_is_real"].sum())} paths end real, {dt:.1f}s')
    return cache


def save_cache(cache, path):
    """Write a tracked cache to an .npz.  Tracking is the expensive part; rendering is not."""
    np.savez_compressed(path, **cache)
    print('  cached', path)


def load_cache(path):
    """Read a cache written by :func:`save_cache`."""
    z = np.load(path, allow_pickle=False)
    return {k: (z[k] if z[k].ndim else z[k].item()) for k in z.files}


# Saved solves live in the docs' gitignored build output, beside (not inside) the folder the refresh
# tool empties before each run, so a re-render can use them later.
_SAVED = os.path.normpath(os.path.join(_OUT, '..', '..', '..', 'build', 'showpiece_data', 'nebula'))


def solved(system_name, seed, render_only=False):
    """The tracked samples of one solve: solved now and saved, or, with ``render_only``, read back.

    Parameters
    ----------
    system_name : str
        A key of :data:`_SYSTEMS`.
    seed : int
        The random seed of the solve.
    render_only : bool
        Read the saved solve and never solve.  Without one saved, stop and say so.

    Returns
    -------
    dict
        The cache, as :func:`track` returns it.
    """
    path = os.path.join(_SAVED, f'{system_name}_seed{seed}.npz')
    if render_only:
        if not os.path.exists(path):
            raise SystemExit(f'no saved solve of {system_name} (seed {seed}) at {path}; '
                             'run without --render-only to solve and save one')
        cache = load_cache(path)
        print(f'  read {path}: solved {cache["solved_at"]} with bertini {cache["bertini_version"]}, '
              f'{cache["n_paths"]} paths, {cache["n_solutions"]} finite solutions')
        return cache
    cache = track(system_name, seed=seed)
    cache['bertini_version'] = importlib.metadata.version('bertini2')
    cache['solved_at'] = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
    os.makedirs(_SAVED, exist_ok=True)
    save_cache(cache, path)
    return cache


# --- projection: C^n -> the plane -----------------------------------------------------------------
#
# These coefficients are applied POST-HOC, to tracked data, at render time.  They are part of the
# camera, not of the homotopy -- so unlike every other showpiece's constants they need not be exact
# values.  No node ever sees them.

def ell_dft(n, j):
    """The j-th cyclic character, ``a_k = exp(2 pi i j k / n)``.

    For cyclic-n this is an eigenvector of the cyclic shift, so the *solution set* maps to itself
    under rotation by 2 pi / n.  The paths are not symmetric though -- the start system and gamma
    break it -- so expect a near-mandala rather than an exact one.
    """
    return np.exp(2j * np.pi * j * np.arange(n) / n)


def ell_random(n, seed=0):
    """Generic unit coefficients: a projection that respects no symmetry of the system."""
    rng = np.random.default_rng(seed)
    return np.exp(2j * np.pi * rng.random(n))


def ell_order(nvars):
    """The Kuramoto **order parameter**, ``r e^{i psi} = (1/N) sum_j e^{i theta_j}``.

    The one projection in this file that is not a choice.  In the ``(s, c)`` coordinates
    ``e^{i theta_j} = c_j + i s_j``, so the order parameter -- the physical measure of how
    synchronised the oscillators are, ``r = 1`` locked and ``r = 0`` incoherent -- is *exactly a
    complex-linear functional of the variables*.  Projecting along it means the frame IS
    synchronisation space, and every trail is a path's journey toward (or away from) sync.

    The pinned oscillator contributes a constant ``1/N``, which merely translates the picture; the
    window's centre absorbs it.
    """
    n_osc = nvars // 2 + 1                       # nvars = 2 * (n_osc - 1) after the gauge
    a = np.zeros(nvars, dtype=complex)
    a[:n_osc - 1] = 1j / n_osc                   # the s_j
    a[n_osc - 1:] = 1.0 / n_osc                  # the c_j
    return a


_PROJECTIONS = {
    'order': ell_order,
    'dft1': lambda n: ell_dft(n, 1),
    'dft2': lambda n: ell_dft(n, 2),
    'dft3': lambda n: ell_dft(n, 3),
    'coord0': lambda n: np.eye(n, dtype=complex)[0],
    'random0': lambda n: ell_random(n, 0),
    'random1': lambda n: ell_random(n, 1),
}


def project(cache, ell):
    """Dehomogenize and apply ``l(x)``.  Returns the complex screen coordinate per sample.

    The solver homogenizes and patches, so the cached points carry a homogenizing coordinate in
    column 0 and are *bounded*; dividing it out here is what lets divergers fly off frame instead
    of overflowing the cache.  Paths that reach infinity drive that coordinate to zero, which
    yields inf/nan -- masked at splat time, not patched over.
    """
    pts = cache['points']
    with np.errstate(divide='ignore', invalid='ignore'):
        aff = pts[:, 1:] / pts[:, 0][:, None]
    return aff @ ell


# --- the exposure ---------------------------------------------------------------------------------

def _segment_energy(cache):
    """Per-segment path-time ``|dt|``, and a mask of which segments are real.

    A segment joins samples k and k+1 of the SAME path.  Rejected: cross-path joins, zero-energy
    steps, and teleports -- a solver reuses one tracker for the main track and the endgame
    sub-tracks, so a path's data is a concatenation and can jump.  Power-series never jumps
    (measured), but guard anyway; the guard is free and the failure is spectacular (a full-frame
    streak carrying the largest energy in the image).
    """
    t = cache['times']
    pid = cache['path_id']
    at = np.abs(t)
    energy = np.abs(np.diff(t))
    same = pid[1:] == pid[:-1]
    not_teleport = at[1:] <= _TELEPORT_RATIO * np.maximum(at[:-1], 1e-300)
    return energy, same & not_teleport & (energy > 0)


_RAMP = np.array([[1.00, 1.00, 0.95],                     # white-hot: arriving at the solution
                  [1.00, 0.62, 0.20],                     # orange
                  [0.85, 0.25, 0.75],                     # violet
                  [0.35, 0.35, 1.00],                     # blue
                  [0.13, 0.60, 1.00]])                    # cool: t = 1, the start system


# log10|t| stops for the ramp above.  These are FIXED, not fitted to the data, and that is
# deliberate -- it is the one tuning decision this piece really has, and it was made by looking.
#
# Measured on cyclic-7: 95% of the *energy* lies in log|t| in [-1.9, 0] (the endgame carries 24% of
# the samples but only 8.4% of the dwell).  The tempting move is to spread the five stops across
# that bulk so the whole ramp gets used.  Do not: it makes the picture WORSE.  Additive blending
# sums the hues that overlap in a pixel, so spreading the bulk across white/orange/violet/blue
# blends thousands of crossing trails into beige mud.  Coherence beats coverage.  Keep the bulk of
# the dwell inside ONE cool family (here [-1.5, 0] -> violet..cyan, so the main track is coloured
# but never muddy) and spend the warm end on the endgame alone, which is spatially concentrated at
# the solutions and so stays vivid instead of averaging out.
_TEMP_STOPS = np.array([-5.0, -3.0, -1.5, -0.7, 0.0])


def _temperature(logt, stops=_TEMP_STOPS):
    """Colour by ``log|t|``: cool where paths start, white-hot in the endgame.

    Coherent under additive blending -- thousands of *hues* would sum to grey, but a temperature
    ramp sums to a hotter temperature, which is what a long exposure of converging paths should do.
    Below the first stop (the deep endgame) everything clips to white-hot, which is where the knots
    at the solutions come from.
    """
    x = np.clip(logt, stops[0], stops[-1])
    return np.stack([np.interp(x, stops, _RAMP[:, k]) for k in range(3)], axis=-1)


def _phase_hue(cache, ok, ell2, value=1.0):
    """Hue from ``arg l2(x)`` for a SECOND, independent projection ``l2``.

    Not ``arg l(x)``: position already IS ``(Re l, Im l)``, so ``arg l`` is nothing but the screen
    polar angle -- a pinwheel that carries no information at all.  An independent ``l2`` is a
    genuinely different direction in C^n, invisible in the projection, and it varies smoothly along
    a path, so trails come out as coherent bands of colour rather than noise.
    """
    import matplotlib.colors as mcolors
    z2 = project(cache, ell2)[:-1][ok]
    hue = (np.angle(z2) / (2 * np.pi)) % 1.0
    hsv = np.stack([hue, np.full_like(hue, 0.85), np.full_like(hue, value)], axis=-1)
    return mcolors.hsv_to_rgb(hsv)


def _clip_to_frame(u0, v0, u1, v1, w, h):
    """Liang-Barsky: clip each segment to the frame, returning the surviving [s0, s1] fractions.

    Essential, not cosmetic: a diverger's segment can be a million pixels long, and subdividing it
    before clipping would allocate millions of subsamples for a line that crosses a few. Energy is
    uniform per unit length, so a clipped segment keeps energy * (s1 - s0) -- the photons that left
    the frame are simply lost, as in any camera.
    """
    du, dv = u1 - u0, v1 - v0
    s0 = np.zeros_like(u0)
    s1 = np.ones_like(u0)
    for p, q in ((-du, u0 - 0), (du, w - u0), (-dv, v0 - 0), (dv, h - v0)):
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(p != 0, q / p, np.inf)
        enter = (p < 0)
        s0 = np.where(enter, np.maximum(s0, r), s0)
        s1 = np.where(p > 0, np.minimum(s1, r), s1)
        # p == 0 and q < 0: the segment is parallel to and outside this edge
        s1 = np.where((p == 0) & (q < 0), -1.0, s1)
    return s0, s1


def _deposit(acc, w, h, uu, vv, weight, rgb):
    """Bilinear (anti-aliased) point splat of weighted photons, added into ``acc``.

    ``acc`` is (3, (h+2)*(w+2)): the (h, w) frame padded by one pixel all round, flattened, one row
    per channel.  The photons arrive clipped to the frame, so their four bilinear corners lie in
    the padded frame: no bounds tests and no masked copies.  What lands in the padding is the
    border loss ``--selftest`` reports, as a camera loses the light that falls beside its sensor.
    The inputs must be finite.
    """
    x = np.clip(uu - 0.5, -0.5, w - 0.5)         # a photon on the frame's far edge stays on it
    y = np.clip(vv - 0.5, -0.5, h - 0.5)
    x0 = np.floor(x)
    y0 = np.floor(y)
    fx, fy = x - x0, y - y0
    base = (y0.astype(np.intp) + 1) * (w + 2) + (x0.astype(np.intp) + 1)
    n = acc.shape[1]
    for shift, a in ((0, (1 - fx) * (1 - fy)), (1, fx * (1 - fy)),
                     (w + 2, (1 - fx) * fy), (w + 3, fx * fy)):
        a = a * weight
        idx = base + shift
        for ch in range(3):
            acc[ch] += np.bincount(idx, weights=a * rgb[:, ch], minlength=n)


# The most subsamples made at once.  A 4K frame (7680 x 4320 before downsampling) has tens of
# millions, and each costs some tens of bytes in flight; in chunks, memory stays flat at any size.
_CHUNK_SUBSAMPLES = 4_000_000


def _splat_segments(buf, u0, v0, du, dv, energy, rgb):
    """Subdivide each segment along its footprint and deposit its energy.

    ``m = max(1, ceil(L / step))`` subsamples each carry ``E/m``, so the sum is exactly ``E`` for
    any length -- long segments spread to ``E/L`` per pixel (dwell per unit length = 1/speed),
    sub-pixel segments dump all of ``E`` into one pixel with no ``1/L -> inf`` singularity.
    Segments are taken in chunks of about :data:`_CHUNK_SUBSAMPLES` subsamples.
    """
    h, w = buf.shape[:2]
    acc = np.zeros((3, (h + 2) * (w + 2)))
    L = np.hypot(du, dv)
    m = np.maximum(1, np.ceil(L / _STEP_PX)).astype(np.int64)
    ends = np.cumsum(m)
    cuts = np.searchsorted(ends, np.arange(_CHUNK_SUBSAMPLES, int(ends[-1]) if len(m) else 0,
                                           _CHUNK_SUBSAMPLES), side='right')
    for a, b in zip(np.r_[0, cuts], np.r_[cuts, len(m)]):
        if b <= a:
            continue
        mc = m[a:b]
        seg = np.repeat(np.arange(a, b), mc)                     # which segment each subsample is on
        off = np.arange(int(mc.sum())) - np.repeat(np.cumsum(mc) - mc, mc)
        f = (off + 0.5) / m[seg]
        _deposit(acc, w, h, u0[seg] + du[seg] * f, v0[seg] + dv[seg] * f,
                 energy[seg] / m[seg], rgb[seg])
    for ch in range(3):
        buf[..., ch] += acc[ch].reshape(h + 2, w + 2)[1:-1, 1:-1]


def expose(cache, ell, center, halfwidth, w, h, color='temperature', ell2=None):
    """The long exposure: splat every tracked segment into an (h, w, 3) float buffer.

    Each segment deposits its path-time energy ``E = |dt|``, spread evenly over
    ``m = max(1, ceil(L / step))`` subsamples along its rasterised footprint.  The sum over the
    subsamples is exactly ``E`` for any length, so:

    * long segments  -> ``E/L`` per pixel = dwell per unit length = 1/speed.  A literal long
      exposure of a moving particle.
    * sub-pixel segments (the endgame) -> ``m = 1``, all of ``E`` in one pixel.  No ``1/L -> inf``
      singularity: the pixel is the sensor, and motion below it is not resolvable.

    Subdividing is line rasterisation -- the geometry we already asserted by drawing a polyline
    through the samples, exactly as the Loom draws ribbons between its samples.  It invents no
    tracked data.  The energy is conserved regardless, which is what ``--selftest`` checks.
    """
    z = project(cache, ell)
    energy, ok = _segment_energy(cache)

    halfheight = halfwidth * h / w
    u = (z.real - (center[0] - halfwidth)) / (2 * halfwidth) * w
    v = (z.imag - (center[1] - halfheight)) / (2 * halfheight) * h

    u0, u1 = u[:-1], u[1:]
    v0, v1 = v[:-1], v[1:]
    ok = ok & np.isfinite(u0) & np.isfinite(u1) & np.isfinite(v0) & np.isfinite(v1)

    s0, s1 = _clip_to_frame(u0, v0, u1, v1, w, h)
    ok = ok & (s1 > s0)
    if not ok.any():
        return np.zeros((h, w, 3)), 0.0

    u0, u1, v0, v1 = u0[ok], u1[ok], v0[ok], v1[ok]
    s0, s1, E = s0[ok], s1[ok], energy[ok]
    du, dv = u1 - u0, v1 - v0
    # the surviving piece of each segment, and the share of its energy that piece carries
    cu0, cv0 = u0 + du * s0, v0 + dv * s0
    cdu, cdv = du * (s1 - s0), dv * (s1 - s0)
    E = E * (s1 - s0)

    logt = np.log10(np.maximum(np.abs(cache['times'][:-1][ok]), 1e-300))
    if color == 'temperature':
        rgb = _temperature(logt)
    elif color == 'phase2':
        rgb = _phase_hue(cache, ok, ell2)
    elif color == 'both':
        # hue from the independent direction, brightened toward white as the endgame closes in
        hot = np.clip((logt - _TEMP_STOPS[2]) / (_TEMP_STOPS[0] - _TEMP_STOPS[2]), 0, 1)
        rgb = _phase_hue(cache, ok, ell2) * (1 - hot)[:, None] + hot[:, None]
    else:
        raise ValueError(f'unknown colour mode {color!r}')

    buf = np.zeros((h, w, 3))
    _splat_segments(buf, cu0, cv0, cdu, cdv, E, rgb)
    # what the buffer SHOULD total if every photon landed: each segment writes E into 3 channels
    # scaled by its colour, so the expectation carries the colour weights too.
    return buf, float((E * rgb.sum(axis=1)).sum())


# --- reality, in log time --------------------------------------------------------------------------
#
# Paths that end at a real solution become real only at the very end: near a nonsingular real end,
# rho = ||Im x|| / ||x|| falls in proportion to |t|, so in path time the stretch where a path becomes
# real gets a few percent of its light.  Counted per decade of |t| instead, every decade of the
# approach gets equal light, and the real endings carry as much light as the whole track before them.
# Colour is log10(rho) on one map: every path starts at the same colour (rho ~ 0.7 at the start
# system), and a path that becomes real travels down the map to gold.  The paths that end real (as the
# solver classified them) get their own exposure; every other path is a second, flat-blue exposure
# added dimly behind them, so the real endings are measured against each other and not against the
# thousands of complex paths.

_REALITY_STOPS = np.array([-2.0, -1.0, np.log10(0.3)])     # log10(rho): gold .. orange .. the start colour
_REALITY_COLS = np.array([[1.00, 0.78, 0.10],              # gold: real
                          [1.00, 0.35, 0.12],              # orange-red: becoming real
                          [0.22, 0.42, 1.00]])             # blue: complex, as every path starts
_BLUE = _REALITY_COLS[-1]


def reality(cache):
    """``rho = ||Im x|| / ||x||`` per sample, over every affine coordinate: 0 on R^n, inf at infinity."""
    pts = cache['points']
    with np.errstate(divide='ignore', invalid='ignore'):
        aff = pts[:, 1:] / pts[:, 0][:, None]
        return np.linalg.norm(aff.imag, axis=1) / np.linalg.norm(aff, axis=1)


def _reality_rgb(rho):
    """Colour of a sample from log10 of its reality, on :data:`_REALITY_STOPS`."""
    x = np.clip(np.log10(np.maximum(rho, 1e-300)), _REALITY_STOPS[0], _REALITY_STOPS[-1])
    x = np.where(np.isfinite(rho), x, _REALITY_STOPS[-1])
    return np.stack([np.interp(x, _REALITY_STOPS, _REALITY_COLS[:, c]) for c in range(3)], axis=1)


def _ends_real(cache):
    """Per sample: whether its path ends at a real solution, as the solver classified it."""
    real_by_index = dict(zip(cache['path_index'].tolist(), cache['path_is_real'].tolist()))
    return np.array([real_by_index[p] for p in cache['path_id'].tolist()], dtype=bool)


def _expose_log_time(cache, ell, center, halfwidth, w, h, rgb, keep):
    """Splat the segments of the samples in ``keep``, each carrying ``|d log|t||``, coloured ``rgb``.

    Returns the (h, w, 3) buffer and what it should total if every photon landed.
    """
    _, ok = _segment_energy(cache)
    energy = np.abs(np.diff(np.log(np.maximum(np.abs(cache['times']), 1e-300))))
    z = project(cache, ell)
    halfheight = halfwidth * h / w
    u = (z.real - (center[0] - halfwidth)) / (2 * halfwidth) * w
    v = (z.imag - (center[1] - halfheight)) / (2 * halfheight) * h
    u0, u1, v0, v1 = u[:-1], u[1:], v[:-1], v[1:]
    ok = ok & keep[:-1] & (energy > 0)
    ok = ok & np.isfinite(u0) & np.isfinite(u1) & np.isfinite(v0) & np.isfinite(v1)
    s0, s1 = _clip_to_frame(u0, v0, u1, v1, w, h)
    ok = ok & (s1 > s0)
    buf = np.zeros((h, w, 3))
    if not ok.any():
        return buf, 0.0
    u0, u1, v0, v1, s0, s1, E = u0[ok], u1[ok], v0[ok], v1[ok], s0[ok], s1[ok], energy[ok]
    du, dv = u1 - u0, v1 - v0
    E = E * (s1 - s0)
    rgb = np.asarray(rgb)[:-1][ok]
    _splat_segments(buf, u0 + du * s0, v0 + dv * s0, du * (s1 - s0), dv * (s1 - s0), E, rgb)
    return buf, float((E * rgb.sum(axis=1)).sum())


def expose_reality(cache, ell, center, halfwidth, w, h):
    """The two log-time exposures: the paths that end real, coloured by reality, and the rest in blue.

    Returns ``(real_buf, rest_buf, expected)``, the two (h, w, 3) buffers and what they should total
    together if every photon landed.
    """
    ends_real = _ends_real(cache)
    rgb = _reality_rgb(reality(cache))
    real_buf, e1 = _expose_log_time(cache, ell, center, halfwidth, w, h, rgb, ends_real)
    rest_buf, e2 = _expose_log_time(cache, ell, center, halfwidth, w, h,
                                    np.broadcast_to(_BLUE, rgb.shape), ~ends_real)
    return real_buf, rest_buf, e1 + e2


# --- rendering ------------------------------------------------------------------------------------

def _downsample(img, factor):
    """Box-average downsample of an (h, w, 3) image by an integer factor."""
    h, w = img.shape[:2]
    return img[:h - h % factor, :w - w % factor]\
        .reshape(h // factor, factor, w // factor, factor, -1).mean(axis=(1, 3))


def tone_map(buf, exposure=4.0, gamma=1.8, ss=_SS):
    """The HDR curve.  The accumulation IS the bloom; no bloom pass is needed.

    Downsample in LINEAR light first, so ``exposure`` means the same thing at any resolution, then
    ``1 - exp(-k*b)`` -- the classic film response, which is why the long exposure is literal.  Each
    channel saturates at its own rate, so the hottest knots bleach to white on their own.
    """
    img = _downsample(buf, ss)
    lit = img[img > 0]
    scale = np.percentile(lit, 99.5) if lit.size else 1.0
    img = 1 - np.exp(-exposure * img / max(scale, 1e-30))
    return np.clip(img ** (1 / gamma), 0, 1)


def render(cache, ell, center, halfwidth, w, h, out_png, exposure=4.0, gamma=1.8):
    """Expose, tone-map, write.  Returns the image."""
    import matplotlib.image as mimage
    buf, _ = expose(cache, ell, center, halfwidth, w * _SS, h * _SS)
    img = tone_map(buf, exposure=exposure, gamma=gamma)
    mimage.imsave(out_png, img, origin='lower')
    print('  wrote', out_png)
    return img


def tone_scale(img):
    """The 99.5th percentile of a downsampled image's lit pixels, by each pixel's largest channel."""
    peak = img.max(axis=2)
    lit = peak[peak > 0]
    return float(np.percentile(lit, 99.5)) if lit.size else 1.0


def tone_map_keep_hue(img, scale, exposure=2.0, gamma=2.4):
    """The film curve on each pixel's largest channel, the colour scaled with it.

    :func:`tone_map` saturates each channel on its own, so a bright gold pixel's weak blue channel
    catches up and the pixel bleaches to white.  This keeps the ratio between channels, so a colour
    that means something (here, how real a point is) survives its own brightness.  ``img`` is
    already downsampled; ``scale`` is fixed by the caller, so frames of a movie share it.
    """
    peak = img.max(axis=2)
    new_peak = (1 - np.exp(-exposure * peak / max(scale, 1e-30))) ** (1 / gamma)
    with np.errstate(divide='ignore', invalid='ignore'):
        factor = np.where(peak > 0, new_peak / peak, 0.0)
    return np.clip(img * factor[..., None], 0, 1)


# The share of the complex paths' layer in a reality frame, added after tone mapping.
_REST_DIM = 0.25


def reality_light(cache, ell, center, halfwidth, w, h):
    """The two layers of a reality frame, each downsampled to (h, w, 3): real-ending, and the rest."""
    real_buf, rest_buf, _ = expose_reality(cache, ell, center, halfwidth, w * _SS, h * _SS)
    return _downsample(real_buf, _SS), _downsample(rest_buf, _SS)


def compose_reality(real_img, rest_img, scales, exposure=2.0, gamma=2.4):
    """Tone each layer on its own scale and add them, the complex paths' layer at :data:`_REST_DIM`."""
    return np.clip(tone_map_keep_hue(real_img, scales[0], exposure, gamma)
                   + _REST_DIM * tone_map_keep_hue(rest_img, scales[1], exposure, gamma), 0, 1)


def render_reality(cache, ell, center, halfwidth, w, h, out_png, scales=None):
    """Expose the two log-time layers, tone each (on ``scales``, or its own), compose, write.

    Returns the image and the scales used, so a movie's later frames can share the first one's.
    """
    import matplotlib.image as mimage
    real_img, rest_img = reality_light(cache, ell, center, halfwidth, w, h)
    if scales is None:
        scales = (tone_scale(real_img), tone_scale(rest_img))
    img = compose_reality(real_img, rest_img, scales)
    mimage.imsave(out_png, img, origin='lower')
    print('  wrote', out_png)
    return img, scales


def suggest_window(cache, ell, quantile=99.0):
    """A dwell-weighted window for a projection: where do the photons actually land?

    Weight by energy, or the divergers -- which travel furthest and dwell least -- drag the frame
    out to infinity.  Prints a suggestion to paste in as a literal constant; auto-windowing at
    render time would make a committed PNG depend on run-to-run data.
    """
    z = project(cache, ell)
    energy, ok = _segment_energy(cache)
    ok = ok & np.isfinite(z[:-1])
    zz, ee = z[:-1][ok], energy[ok]
    order = np.argsort(np.abs(zz))
    cw = np.cumsum(ee[order]) / ee.sum()
    r = np.abs(zz[order][np.searchsorted(cw, quantile / 100.0)])
    cen = np.average(zz[order][cw <= quantile / 100.0].real), \
        np.average(zz[order][cw <= quantile / 100.0].imag)
    return (round(float(cen[0]), 3), round(float(cen[1]), 3)), round(float(r), 3)


# --- prototyping ----------------------------------------------------------------------------------

_PROTO = os.path.join(_SAVED, 'scout')


def _stamp(name):
    """A datetime-stamped path in the prototype image record."""
    os.makedirs(_PROTO, exist_ok=True)
    ts = datetime.datetime.now().strftime('%Y%m%d-%H%M%S')
    return os.path.join(_PROTO, f'{name}_{ts}.png')


def scout(system_name='cyclic5', seed=2, w=480, h=270, max_step_size=None):
    """Contact sheet: ONE solve, every projection.

    The tracked data does not depend on ``l`` -- that is the whole point of caching the track -- so
    a single solve renders every candidate projection.  Each panel is captioned and the sheet is
    stamped into the prototype record.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print(f'scouting {system_name}:')
    cache = track(system_name, seed=seed, max_step_size=max_step_size)
    n = cache['points'].shape[1] - 1

    keys = list(_PROJECTIONS)
    cols = 3
    rows = (len(keys) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.5 * cols, 2.7 * rows), facecolor='#05060a')
    for ax, key in zip(np.ravel(axes), keys):
        ell = _PROJECTIONS[key](n)
        center, halfwidth = suggest_window(cache, ell)
        buf, _ = expose(cache, ell, center, halfwidth, w * _SS, h * _SS)
        ax.imshow(tone_map(buf), origin='lower')
        ax.set_title(f'{key}   center={center} halfwidth={halfwidth}',
                     color='#c9d3e0', fontsize=8)
        print(f'  {key:8} center={center} halfwidth={halfwidth}')
    for ax in np.ravel(axes):
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f'{cache["label"]}  --  {cache["n_paths"]} paths, '
                 f'{len(cache["path_id"]):,} samples, seed {seed}', color='#e8eef7')
    out = _stamp(f'scout_{system_name}')
    fig.savefig(out, dpi=110, facecolor='#05060a', bbox_inches='tight')
    plt.close(fig)
    print('  wrote', out)
    return cache


def selftest(system_name='cyclic5'):
    """Assert the exposure conserves energy -- the sharpest invariant this piece has.

    Every photon in the buffer is some segment's path-time.  Two checks:

    1. **Synthetic, strictly interior**: conservation must be EXACT (to float tolerance).  This
       isolates the subdivision and the bilinear deposit from any real-data effect.  Segments of
       wildly different lengths -- including sub-pixel ones -- must all conserve.
    2. **Real tracked data**: the buffer will fall slightly short, because a bilinear splat at the
       frame border drops the neighbours that lie outside it.  That is honest photon loss (a camera
       does the same), so it is reported, not asserted away.
    """
    rng = np.random.default_rng(0)
    h, w = 64, 96
    n = 400
    u0 = rng.uniform(8, w - 8, n)
    v0 = rng.uniform(8, h - 8, n)
    ang = rng.uniform(0, 2 * np.pi, n)
    length = 10 ** rng.uniform(-1.5, 1.2, n)          # 0.03 px (sub-pixel) .. 16 px
    du, dv = length * np.cos(ang), length * np.sin(ang)
    E = rng.uniform(0.1, 5.0, n)
    rgb = rng.uniform(0.2, 1.0, (n, 3))
    buf = np.zeros((h, w, 3))
    _splat_segments(buf, u0, v0, du, dv, E, rgb)
    want = float((E * rgb.sum(axis=1)).sum())
    got = float(buf.sum())
    print(f'  synthetic: want {want:.9f}, got {got:.9f}, rel err {abs(got - want) / want:.2e}')
    assert abs(got - want) / want < 1e-9, 'the splat does not conserve energy'
    assert (m := (length < 1).sum()) > 0, 'test needs sub-pixel segments to be meaningful'
    print(f'             ({m} of {n} segments were sub-pixel)')

    cache = track(system_name, seed=2)
    ell = _PROJECTIONS['dft1'](cache['points'].shape[1] - 1)
    center, halfwidth = suggest_window(cache, ell)
    buf, expected = expose(cache, ell, center, halfwidth, 480, 270)
    got = float(buf.sum())
    print(f'  tracked  : want {expected:.6f}, got {got:.6f}, '
          f'{100 * (1 - got / expected):.3f}% lost at the frame border')
    assert got <= expected * (1 + 1e-9), 'the exposure created energy from nowhere'
    assert got > expected * 0.9, 'the exposure lost more than 10% -- that is not border loss'

    real_buf, rest_buf, expected = expose_reality(cache, ell, center, halfwidth, 480, 270)
    got = float(real_buf.sum() + rest_buf.sum())
    print(f'  log time : want {expected:.6f}, got {got:.6f}, '
          f'{100 * (1 - got / expected):.3f}% lost at the frame border')
    assert got <= expected * (1 + 1e-9), 'the log-time exposure created energy from nowhere'
    assert got > expected * 0.9, 'the log-time exposure lost more than 10% -- that is not border loss'
    print('  PASS')


# --- the two frames -------------------------------------------------------------------------------
#
# The windows are LITERAL CONSTANTS, deliberately.  suggest_window() proposes them from the tracked
# data and prints them; they are then pasted here.  Auto-windowing at render time would make a
# committed PNG depend on run-to-run data and churn the diff on every regeneration.  Constants are
# reviewable.  Both frames project onto coord0 -- the first coordinate's own complex plane -- which
# was chosen by looking at contact sheets, not by argument.

def teaching_frame(out, render_only=False):
    """A Noonburg-style network on 6 neurons: 729 paths, 717 solutions, ~3s.  The lesson, legible.

    Few enough paths that individual strands stay separate, so you can see what the piece IS: each
    filament is one tracked path, fanning out of the start system and converging on a solution,
    brightening as it slows.  The wing-like plumes are bundles of paths that travel together.
    """
    print('teaching frame (noonburg-6):')
    cache = solved('noon6', seed=2, render_only=render_only)
    ell = _PROJECTIONS['coord0'](cache['points'].shape[1] - 1)
    render(cache, ell, center=(0.1, -0.502), halfwidth=1.357, w=960, h=540,
           out_png=out, exposure=2.0, gamma=2.4)


# The real segment of s_0 = sin(theta_0), where every real equilibrium lies, with room above and
# below for the paths arriving at it.
_REAL_WINDOW = ((0.0, 0.0), 1.1)


def showpiece_frame(out, render_only=False):
    """Kuramoto, 7 oscillators: 4096 paths, 124 equilibria, 62 of them real.  The show-off.

    In log time, the window on the real segment of ``s_0``: the paths that end at real equilibria
    sweep in and land on it, orange as they become real and gold where they arrive, against the
    dim blue web of the other four thousand.
    """
    print('showpiece frame (Kuramoto-7):')
    cache = solved('kuramoto7', seed=2, render_only=render_only)
    ell = _PROJECTIONS['coord0'](cache['points'].shape[1] - 1)
    center, halfwidth = _REAL_WINDOW
    render_reality(cache, ell, center, halfwidth, 960, 540, out)


# --- the loop: a closed ellipse in frequency space --------------------------------------------------
#
#   omega(phi) = c omega_0 + a cos(phi) omega_0 + b sin(phi) omega_1,   phi = 2 pi k / n_frames
#
# omega_0 is the hero's frequencies, omega_1 a second draw made orthogonal to omega_0 by exact
# rational Gram-Schmidt and scaled to about its length.  Along omega_0 the frequencies scale between
# c - a and c + a times the hero's, so the loop crosses the synchronization transition twice; the
# omega_1 component makes the way out differ from the way back.  The velocity never vanishes.
# (cos, sin) is the rational point ((1 - u^2)/(1 + u^2), 2u/(1 + u^2)) of the unit circle with u a
# close rational approximation to tan(phi/2): every frame lies exactly on the ellipse, every
# frequency is an exact rational.  Each frame is its own solve, so the frame after the last would be
# the first: the movie loops seamlessly, whatever the equilibria do on the way round.

_LOOP_ELLIPSE = (Fraction(2), Fraction(3, 2), Fraction(3, 4))     # c, a, b


def loop_frequencies(k, n_frames, ellipse=_LOOP_ELLIPSE):
    """The exact frequencies of frame ``k`` of ``n_frames`` around the loop."""
    c, a, b = ellipse
    w0 = kuramoto_frequencies(7, seed=0)
    w1 = kuramoto_frequencies(7, seed=1)
    dot = lambda x, y: sum(p * q for p, q in zip(x, y))
    w1 = [q - dot(w1, w0) / dot(w0, w0) * p for p, q in zip(w0, w1)]
    w1 = [Fraction(math.sqrt(dot(w0, w0) / dot(w1, w1))).limit_denominator(1000) * q for q in w1]
    if 2 * k == n_frames:
        co, si = Fraction(-1), Fraction(0)
    else:
        u = Fraction(math.tan(math.pi * k / n_frames)).limit_denominator(10_000)
        co, si = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
    omega = [c * p + a * co * p + b * si * q for p, q in zip(w0, w1)]
    if len(set(omega)) != len(omega):
        raise ValueError(f'frame {k}: two frequencies coincide; the system would not be generic')
    return omega


def _loop_dir(n_frames):
    c, a, b = _LOOP_ELLIPSE
    return os.path.join(_SAVED, f'loop_{n_frames}_c{c}_a{a}_b{b}'.replace('/', '-'))


def _loop_solve(job):
    """One frame's solve, saved; read back if already there.  Runs in a worker."""
    k, n_frames = job
    path = os.path.join(_loop_dir(n_frames), f'solve_{k:04d}.npz')
    if os.path.exists(path):
        return f'frame {k}: solve on disk'
    omega = loop_frequencies(k, n_frames)
    cache = track('kuramoto7', seed=2, system=kuramoto_system(7, frequencies=omega))
    cache['frequencies'] = np.array([str(w) for w in omega])
    save_cache(cache, path)
    return (f'frame {k}: {cache["n_solutions"]} finite, {cache["n_real_solutions"]} real, '
            f'{int((cache["path_end_code"] == "FailedToConverge").sum())} failed, {cache["seconds"]:.1f}s')


def _loop_light(job):
    k, n_frames, w, h = job
    cache = load_cache(os.path.join(_loop_dir(n_frames), f'solve_{k:04d}.npz'))
    ell = _PROJECTIONS['coord0'](cache['points'].shape[1] - 1)
    center, halfwidth = _REAL_WINDOW
    return reality_light(cache, ell, center, halfwidth, w, h)


def _loop_frame(job):
    """One frame, toned on the movie's scales, written as PNG.  Runs in a worker."""
    import matplotlib.image as mimage
    k, n_frames, w, h, scales, frames = job
    png = os.path.join(frames, f'frame_{k:04d}.png')
    if not os.path.exists(png):
        mimage.imsave(png, compose_reality(*_loop_light((k, n_frames, w, h)), scales), origin='lower')
    return png


def loop(n_frames=96, w=1920, h=1080, processes=2, fps=24):
    """The periodic movie around :data:`_LOOP_ELLIPSE`: solve every frame, render, encode.

    Solves are saved under the docs' build output and reused; frames and the movie go beside them.
    One tone scale per layer for the whole movie, from frame 0, so brightness does not flicker.
    """
    import multiprocessing
    import subprocess
    out = _loop_dir(n_frames)
    frames = os.path.join(out, f'frames_{w}x{h}')
    os.makedirs(frames, exist_ok=True)
    ctx = multiprocessing.get_context('spawn')     # each worker imports b2 afresh
    with ctx.Pool(processes) as pool:
        for line in pool.imap(_loop_solve, [(k, n_frames) for k in range(n_frames)]):
            print(' ', line, flush=True)
        real_img, rest_img = pool.apply(_loop_light, ((0, n_frames, w, h),))
        scales = (tone_scale(real_img), tone_scale(rest_img))
        del real_img, rest_img
        jobs = [(k, n_frames, w, h, scales, frames) for k in range(n_frames)]
        for png in pool.imap(_loop_frame, jobs):
            print('  wrote', png, flush=True)
    movie = os.path.join(out, f'nebula_loop_{n_frames}_{w}x{h}_{fps}fps.mp4')
    subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(fps),
                    '-i', os.path.join(frames, 'frame_%04d.png'), '-c:v', 'libx264',
                    '-pix_fmt', 'yuv420p', '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', movie], check=True)
    print('  wrote', movie)
    return movie


def main():
    """Generate both frames next to this script, or scout/selftest while prototyping."""
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--scout', metavar='SYSTEM', nargs='?', const='cyclic5',
                   help='contact sheet of every projection, from ONE solve (prototyping)')
    p.add_argument('--selftest', action='store_true', help='assert the exposure conserves energy')
    p.add_argument('--render-only', action='store_true',
                   help='render both frames from the saved solves, without solving')
    p.add_argument('--loop', metavar='FRAMES', type=int, nargs='?', const=96,
                   help='the periodic movie around an ellipse in frequency space (default 96 frames)')
    p.add_argument('--size', default='1920x1080', help='the movie frame size, WIDTHxHEIGHT')
    p.add_argument('--processes', type=int, default=2, help='solves and renders at once, for --loop')
    p.add_argument('--fps', type=int, default=24)
    p.add_argument('--seed', type=int, default=2)
    p.add_argument('--max-step-size', default=None,
                   help='exact rational as a string, e.g. "0.005"')
    args = p.parse_args()

    if args.selftest:
        selftest()
    elif args.loop:
        w, h = (int(x) for x in args.size.split('x'))
        loop(args.loop, w, h, processes=args.processes, fps=args.fps)
    elif args.scout:
        scout(args.scout, seed=args.seed, max_step_size=args.max_step_size)
    else:
        teaching_frame(os.path.join(_OUT, 'nebula_teaching.png'), render_only=args.render_only)
        showpiece_frame(os.path.join(_OUT, 'nebula.png'), render_only=args.render_only)


if __name__ == '__main__':
    main()
