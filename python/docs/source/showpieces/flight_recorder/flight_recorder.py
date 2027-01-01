"""The Flight Recorder.

A showpiece: film one brutally hard homotopy path -- the descent to a highly *singular*
solution -- and read out the adaptive-precision tracker's full telemetry, step by step.

The subject is the origin (0, 0), where two rotated rose curves r = sin(m*theta) and
r = sin(n*theta) meet.  For (m, n) = (7, 5) that intersection has multiplicity 35: thirty-five
homotopy paths pile into the same point, and the ones that get there have to fight for every
digit.  We ask the solver for tight final accuracy, then watch a single path's instruments as it
goes:

    * the endgame **spiral** -- the Cauchy endgame goes around circles about the singular
      endpoint (tracked as circles, in log-polar time); with cycle number c the solution winds c
      times as t -> 0 (here c = 7), a log-radial spiral;
    * **precision** climbing 16 -> 20 -> 30 -> ... digits as adaptive precision escalates into
      mpfr to keep the accuracy the tight tolerance demands;
    * the **condition number** blowing up by many orders of magnitude as the Jacobian degenerates;
    * the **step size** sawtoothing -- grown when the going is easy, cut hard (a rejected step)
      when it is not.

All of it is real, captured by a ``PathDataCollector`` on the path's own tracker (asked for on
every path with ``observe_paths``), then laid out as a cockpit.  Between recorded steps the path
is drawn as the cubic that matches the steps' points and tangents (dense output), in the variable
each step was taken in, so a step around a circle is drawn along the circle and not as a chord.  The point of the
family is that it is *crankable*: raise (m, n) or tighten the tolerance and the singular point --
and the tracker's struggle -- gets arbitrarily worse.

Regenerated through ``tools/refresh_doc_artifacts.py``.  Raster (PNG) showpiece, not a doctest.

Run standalone:  python flight_recorder.py
"""

import math

import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.collections import LineCollection

import bertini
from bertini import ZeroDimSolver
from bertini.sympy_bridge import from_sympy

_BG = '#070a10'
_INK = '#d6e2f0'
_DIM = '#7f8da0'


# --- the crankable singular system --------------------------------------------------------------

def _rose(k):
    """The rectangular equation of the rose r = sin(k*theta): (x^2+y^2)^((k+1)/2) = Im[(x+iy)^k],
    a polynomial for odd k.  Returned as a bertini function-tree node via the sympy bridge."""
    from sympy import symbols, im, I
    xs, ys = symbols('x y', real=True)
    return from_sympy((xs**2 + ys**2)**((k + 1) // 2) - im((xs + I * ys)**k))

def system_rhodonea(m, n):
    """Two rose curves, the second rotated by a random angle so their only structured coincidence
    is the highly singular meeting at the origin.  (m, n) = (7, 5) -> multiplicity 35 at (0,0).
    Returns (system, rotation_angle) so the geometry can be drawn to match the solved system."""
    x, y = bertini.variables(list('xy'))
    f1, f2 = _rose(m), _rose(n)
    t = bertini.random.real_bounded_modulus()                       # random rotation (seed fixed by the caller)
    angle = float(t.real)
    c, s = np.cos(t), np.sin(t)                     # numbers: numpy keeps every digit of t
    rx = c * x + s * y
    ry = -s * x + c * y
    f2 = f2.subs({x: rx, y: ry})
    sys = bertini.System()
    sys.add_variable_group(x, y)
    sys.add([f1, f2])
    return sys, angle

def rose_curve(k, rotation=0.0, n=1400):
    """Sample the real rose r = sin(k*theta) as (X, Y), optionally rotated to match the system."""
    th = np.linspace(0, 2 * math.pi, n)
    r = np.sin(k * th)
    X, Y = r * np.cos(th), r * np.sin(th)
    c, s = math.cos(rotation), math.sin(rotation)
    return c * X - s * Y, s * X + c * Y

# --- solving and recording ----------------------------------------------------------------------

def dense_output(path, per_step=12):
    """The path between its recorded steps: for each step, the cubic Hermite interpolant of its two
    end points and their tangents, in the variable the step was taken in -- t for a radial step,
    w = log(t - c) for a step around one of the Cauchy endgame's circles (where the collector's
    log_polar_centers() gives c).  A step in t is a straight line in t; a step in w is an arc of
    the circle, so drawing it as a chord would draw a path the tracker never took.

    Returns (points, t): the interpolated points in internal coordinates, and the time on the path
    at each, per_step of them per step."""
    z, T = path.points(), path.tangents()
    t, s, c = path.times(), path.tracker_times(), path.log_polar_centers()
    theta = np.linspace(0.0, 1.0, per_step, endpoint=False)[:, None]
    h00, h10 = 2*theta**3 - 3*theta**2 + 1, theta**3 - 2*theta**2 + theta
    h01, h11 = -2*theta**3 + 3*theta**2, theta**3 - theta**2
    points, times = [], []
    for k in range(len(t) - 1):
        log_polar = not np.isnan(c[k + 1])          # the variable the step k -> k+1 was taken in
        if log_polar:
            center = c[k + 1]
            s1 = s[k + 1]
            if not np.isnan(c[k]) and c[k] == center:
                s0, T0 = s[k], T[k]
            else:                                   # the step began where a step in t ended
                s0 = np.log(t[k] - center)
                T0 = T[k] * (t[k] - center)         # dx/dw = dx/dt * dt/dw, dt/dw = t - c
            # w and w + 2 pi i are the same t, and each loop around a ring starts its w at the
            # ring's angle again, a whole turn below where the last loop ended.  No step turns
            # through more than pi, so the step began on the branch of w nearest where it ended.
            s0 += 2j * np.pi * np.round((s1.imag - s0.imag) / (2 * np.pi))
        else:
            s0, s1 = t[k], t[k + 1]
            T0 = T[k] if np.isnan(c[k]) else T[k] / (t[k] - c[k])   # dx/dt = dx/dw / (t - c)
        h = s1 - s0
        points.append(h00 * z[k] + h10 * h * T0 + h01 * z[k + 1] + h11 * h * T[k + 1])
        along = s0 + theta[:, 0] * h
        times.append(center + np.exp(along) if log_polar else along)
    points.append(z[-1:]); times.append(t[-1:])
    return np.concatenate(points), np.concatenate(times)

def _solve(m, n, seed, endgame, final_tolerance=None):
    """One serial, deterministic solve of system_rhodonea(m, n) with the chosen endgame, every path
    collected.  Returns (collector, meta, rotation)."""
    bertini.recording(False)                        # WATCH tracking, do not recall it
    bertini.random.seed(seed)            # deterministic system + solve -> stable picture
    system, rotation = system_rhodonea(m, n)
    solver = ZeroDimSolver(system, mptype='adaptive', endgame=endgame)
    if final_tolerance is not None:
        eg = solver.get_config(bertini.endgame.EndgameConfig)
        eg.final_tolerance = final_tolerance
        solver.set_config(eg)
    cfg = solver.get_config(bertini.nag_algorithm.ZeroDimConfig)
    cfg.num_threads = 1                              # serial -> deterministic path ordering / picture
    solver.set_config(cfg)
    Collector = solver.observer_types.PathDataCollector
    solver.observe_paths(lambda: Collector(tangents=True), name='telemetry')   # tangents: for dense_output
    result = solver.solve()
    meta = {int(md.path_index): md for md in result.paths.metadata}
    # each path's telemetry, with the index of the path it watched
    telemetry = [(path.index, path.observers.telemetry) for path in result.paths if path.was_tracked]
    return telemetry, meta, rotation

def record_hard_path(m=7, n=5, final_tolerance=1e-24, seed=2):
    """The per-path cockpit: a tight-tolerance CAUCHY solve (its spiral IS the point), returning the
    richest singular path's telemetry (the one that escalates precision the most) plus its metadata."""
    telemetry, meta, _ = _solve(m, n, seed, 'cauchy', final_tolerance)
    P = telemetry[0][1].DIAGNOSTIC_COLUMNS.index('precision')
    best = None
    for index, path in telemetry:
        md = meta.get(index)
        if not (md and md.solution.is_singular):
            continue
        dgn = path.diagnostics()
        key = (int(dgn[:, P].max()), len(dgn))       # most precision, then most steps
        if best is None or key > best[0]:
            best = (key, index, path, md)
    _, index, path, md = best
    dgn = path.diagnostics()
    dense, dense_t = dense_output(path)
    # the step each point was reached by, as taken (not the tracker's proposal for the next), on
    # one scale: a step around a circle, in w, is relative to the radius already; a step in t is
    # divided by the distance to the endpoint, t = 0.
    t, w, c = path.times(), path.tracker_times(), path.log_polar_centers()
    on_circle = ~np.isnan(c)
    relative_step = np.full(len(t), np.nan)
    for k in range(1, len(t)):
        if on_circle[k]:
            w0 = w[k - 1] if (on_circle[k - 1] and c[k - 1] == c[k]) else np.log(t[k - 1] - c[k])
            relative_step[k] = abs((w[k] - w0).real + 1j * ((w[k] - w0).imag
                                    - 2 * np.pi * np.round((w[k] - w0).imag / (2 * np.pi))))
        else:
            relative_step[k] = abs(t[k] - t[k - 1]) / max(abs(t[k - 1]), 1e-300)
    return dict(m=m, n=n, final_tolerance=final_tolerance, path_index=int(index),
                affine=dense[:, 1:] / dense[:, 0:1], dense_abs_t=np.abs(dense_t),
                abs_t=dgn[:, 0], condition=dgn[:, 1], precision=dgn[:, 2],
                relative_step=relative_step, on_circle=on_circle,
                cycle=md.endgame.cycle_number, multiplicity=int(md.solution.multiplicity),
                precision_digits=int(md.endgame.precision_digits),
                accuracy_digits=int(md.endgame.accuracy_digits))

def record_convergence(m=7, n=5, seed=2):
    """The system-level companion: a POWER-SERIES solve, whose endgame tracks radially toward t=0
    (no Cauchy loops), so every singular path is an honest single-valued real-time descent onto the
    singular point.  Returns the rotation and each path's (abs_t, affine) trajectory."""
    telemetry, meta, rotation = _solve(m, n, seed, 'powerseries')
    trajectories, multiplicity = [], 1
    for index, path in telemetry:
        md = meta.get(index)
        if md and md.solution.is_singular:
            dense, dense_t = dense_output(path)
            trajectories.append((np.abs(dense_t), dense[:, 1:] / dense[:, 0:1]))
            multiplicity = int(md.solution.multiplicity)
    return dict(m=m, n=n, rotation=rotation, multiplicity=multiplicity, trajectories=trajectories)


# --- the cockpit --------------------------------------------------------------------------------

def _style_axis(ax):
    ax.set_facecolor(_BG)
    for s in ax.spines.values():
        s.set_color('#26324a')
    ax.tick_params(colors='#8fa0bb', labelsize=8)
    ax.grid(True, color='#141b28', lw=0.7)
    ax.xaxis.label.set_color(_INK); ax.yaxis.label.set_color(_INK)

def render(rec, out):
    plt.rcParams.update({'figure.facecolor': _BG, 'axes.facecolor': _BG,
                         'font.family': 'monospace'})
    fig = plt.figure(figsize=(13, 8))
    gs = fig.add_gridspec(3, 2, width_ratios=[1.15, 1.0], height_ratios=[1, 1, 1],
                          hspace=0.5, wspace=0.34, left=0.06, right=0.97, top=0.86, bottom=0.09)

    n_steps = len(rec['abs_t'])
    step = np.arange(n_steps)
    eg = rec['abs_t'] < 0.1                          # the endgame portion (small |t|)
    boundary = int(np.argmax(eg)) if eg.any() else n_steps

    # ---- the endgame spiral (left, spanning all rows), drawn by dense output ----
    axS = fig.add_subplot(gs[:, 0]); _style_axis(axS)
    xv = rec['affine'][:, 0]                          # one coordinate of the solution
    dense_eg = rec['dense_abs_t'] < 0.1
    xe, te = xv[dense_eg], rec['dense_abs_t'][dense_eg]
    r = np.log10(np.abs(xe)) - np.log10(np.abs(xe).min()) + 0.15    # log-radial: 0 -> singular pt
    disp = r * np.exp(1j * np.angle(xe))
    pts = np.column_stack([disp.real, disp.imag])
    segs = np.stack([pts[:-1], pts[1:]], axis=1)
    lc = LineCollection(segs, cmap='turbo',
                        norm=mcolors.LogNorm(max(te.min(), 1e-30), te.max()))
    lc.set_array(0.5 * (te[:-1] + te[1:])); lc.set_linewidth(1.7)
    axS.add_collection(lc)
    axS.scatter([0], [0], marker='*', s=320, color='white', zorder=6)
    axS.scatter([0], [0], marker='*', s=1100, color='#fff0b0', alpha=0.25, zorder=5)
    R = np.abs(disp).max() * 1.1
    axS.set_xlim(-R, R); axS.set_ylim(-R, R); axS.set_aspect(1.0)
    groups = rec['multiplicity'] // rec['cycle'] if rec['cycle'] else 0
    axS.set_title(f"Cauchy endgame spiral into the singular point  (cycle number c = {rec['cycle']})\n"
                  f"this path winds {rec['cycle']}× as t → 0; the mult-{rec['multiplicity']} point is "
                  f"{groups} cyclic groups of {rec['cycle']}  ({groups}×{rec['cycle']} = {rec['multiplicity']})",
                  color=_INK, fontsize=9.5, pad=6)
    cb = fig.colorbar(lc, ax=axS, fraction=0.035, pad=0.015)
    cb.set_label('|t| (log)', color=_INK, labelpad=-2)
    cb.ax.tick_params(colors='#8fa0bb')

    def gauge(ax, y, label, color, logy=False, drops=None):
        ax.plot(step, y, color=color, lw=1.4)
        if drops is not None:
            ax.plot(step[drops], y[drops], 'v', color='#ff5a5a', ms=4, alpha=0.8)
        if logy:
            ax.set_yscale('log')
        ax.axvline(boundary, color='#4de0c0', lw=1.0, ls=(0, (3, 3)), alpha=0.8)
        ax.set_ylabel(label); _style_axis(ax)
        ax.set_xlim(0, n_steps - 1)

    # ---- precision staircase ----
    axP = fig.add_subplot(gs[0, 1])
    gauge(axP, rec['precision'], 'precision\n(digits)', '#ffd24a')
    axP.set_ylim(min(rec['precision']) - 2, max(rec['precision']) + 6)
    axP.text(boundary, axP.get_ylim()[1], ' endgame', color='#4de0c0', fontsize=7, va='top')

    # ---- condition number ----
    axC = fig.add_subplot(gs[1, 1])
    gauge(axC, np.maximum(rec['condition'], 1.0), 'condition\nnumber', '#ff6fae', logy=True)

    # ---- each step taken, relative to the distance to the endpoint; circle steps marked ----
    axZ = fig.add_subplot(gs[2, 1])
    rel = rec['relative_step']
    radial = ~rec['on_circle']
    axZ.plot(step[radial], rel[radial], '.', color='#5ad1ff', ms=2.5, alpha=0.9,
             label='toward the endpoint (|Δt| / |t|)')
    axZ.plot(step[rec['on_circle']], rel[rec['on_circle']], '.', color='#c38bff', ms=2.5, alpha=0.9,
             label='around a circle (|Δw|)')
    axZ.set_yscale('log')
    axZ.axvline(boundary, color='#4de0c0', lw=1.0, ls=(0, (3, 3)), alpha=0.8)
    axZ.set_ylabel('step taken\n/ |t|'); _style_axis(axZ)
    axZ.set_xlim(0, n_steps - 1)
    axZ.set_xlabel('tracker step  (its own clock →)')
    axZ.legend(loc='center right', fontsize=7, facecolor=_BG, edgecolor='#26324a', labelcolor=_INK)

    # ---- title / readout bar ----
    fig.text(0.06, 0.955, "✈  FLIGHT RECORDER", color='#4de0c0', fontsize=16, fontweight='bold')
    fig.text(0.06, 0.905,
             f"one path to a multiplicity-{rec['multiplicity']} singular point  ·  "
             f"$x^{{{rec['m']}}}$-rose ∩ $x^{{{rec['n']}}}$-rose at (0,0)  ·  "
             f"final_tolerance = {rec['final_tolerance']:.0e}",
             color=_INK, fontsize=10)
    fig.text(0.97, 0.955,
             f"cycle {rec['cycle']}   ·   precision {int(rec['precision'].min())}→{int(rec['precision'].max())} digits   "
             f"·   condition ×10^{int(np.log10(rec['condition'].max()))}   ·   {n_steps} steps",
             color='#8fa0bb', fontsize=9, ha='right')

    fig.savefig(out, dpi=150, facecolor=_BG)
    plt.close(fig)
    return rec


def render_setup(setup, out):
    """The system-level companion (whole solve, not one path): the two rose curves whose crossing
    at (0,0) is the singular target, and all the homotopy paths converging on it loop-free."""
    plt.rcParams.update({'figure.facecolor': _BG, 'axes.facecolor': _BG, 'font.family': 'monospace'})
    fig, (axR, axC) = plt.subplots(1, 2, figsize=(13, 6.6))
    fig.subplots_adjust(left=0.06, right=0.95, top=0.84, bottom=0.09, wspace=0.24)

    # --- the geometry: two real rose curves meeting at the origin ---
    _style_axis(axR)
    Xa, Ya = rose_curve(setup['m'], 0.0)
    Xb, Yb = rose_curve(setup['n'], setup['rotation'])
    axR.plot(Xa, Ya, color='#ff6fae', lw=1.6, label=f"$r=\\sin({setup['m']}\\theta)$")
    axR.plot(Xb, Yb, color='#5ad1ff', lw=1.6, label=f"$r=\\sin({setup['n']}\\theta)$, rotated")
    axR.scatter([0], [0], s=200, facecolors='none', edgecolors='white', linewidths=1.3, zorder=6)  # ring, not covering
    axR.set_aspect(1.0); axR.set_xlabel('x'); axR.set_ylabel('y')
    axR.legend(loc='upper right', fontsize=9, facecolor=_BG, edgecolor='#26324a', labelcolor=_INK)
    axR.set_title(f"the problem — two rose curves meet at (0,0)\n"
                  f"a multiplicity-{setup['multiplicity']} singular intersection", color=_INK, fontsize=10, pad=6)

    # --- the solve: every singular path's loop-free descent, converging on (0,0) ---
    _style_axis(axC)
    cmap = plt.get_cmap('turbo')
    trajs = setup['trajectories']
    npath = len(trajs)
    order = np.argsort([float(np.angle(s[1][0, 0])) for s in trajs])  # hue by start angle
    for rank, i in enumerate(order):
        abs_t, affine = trajs[i]
        xv = affine[:, 0]                             # one coordinate's complex plane
        pts = np.column_stack([xv.real, xv.imag])
        segs = np.stack([pts[:-1], pts[1:]], axis=1)
        rgb = cmap((rank + 0.5) / npath)              # a distinct hue per path -> 35 followable threads
        axC.add_collection(LineCollection(segs, colors=[rgb], linewidths=1.1, alpha=0.72))
        axC.plot(xv.real[0], xv.imag[0], 'o', color=rgb, ms=6, mec='white', mew=0.7, zorder=7)  # start (t≈1)
    axC.scatter([0], [0], s=170, facecolors='none', edgecolors='white', linewidths=1.4, zorder=8)  # target ring
    axC.autoscale(); axC.set_aspect(1.0)
    axC.set_xlabel('Re(x)'); axC.set_ylabel('Im(x)')
    axC.set_title(f"the solve — {npath} homotopy paths converge on it\n"
                  "real-time continuation (power-series endgame: no Cauchy loops)", color=_INK, fontsize=10, pad=6)

    fig.text(0.06, 0.945, "THE SINGULAR RENDEZVOUS", color='#4de0c0', fontsize=14, fontweight='bold')
    fig.savefig(out, dpi=150, facecolor=_BG)
    plt.close(fig)


def main():
    render_setup(record_convergence(m=7, n=5, seed=2),
                 'flight_recorder_setup.png')
    render(record_hard_path(m=7, n=5, final_tolerance=1e-24, seed=2),
           'flight_recorder.png')


if __name__ == '__main__':
    main()
