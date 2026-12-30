"""Homotopy Basins: one zero-dimensional solve per pixel.

The family is

    f(x; c) = x^d - d*x - c

and the picture is a window of the complex c-plane.  For each pixel the total-degree homotopy

    H(x, t) = gamma * t * (x^d - 1)  +  (1 - t) * (x^d - d*x - c)

is tracked from t = 1 to t = 0 from each of the d roots of unity, with the
``DoublePrecisionTracker`` at tracking tolerance 1e-6.  Four numbers are kept per pixel:

    * s          -- the start-end correlation ``s(c) = sum_k zeta^k x_k``, zeta = exp(2 pi i / d),
                    where x_k is the endpoint of the path that started at zeta^k.  The plain sum
                    of the endpoints is the x^(d-1) coefficient, zero for every c; the weights
                    make s depend on which path reached which root.
    * steps      -- the number of steps the tracker took, summed over the d paths.
    * failures   -- the number of paths that did not return ``SuccessCode.Success``.
    * collisions -- d minus the number of distinct endpoints: nonzero where two paths ended at
                    the same root, so some root was reached by no path.

The image is drawn from those:

    * hue         -- the phase of s.
    * black bands -- contour lines of |s|: the brightness is 1/2 + 1/2 cos(2 pi 2.2 log|s|),
                     which is black once for each factor of e^(1/2.2) in |s|.
    * white       -- the step count above its smooth background, added to the brightness and
                     taken out of the saturation.  The white arcs are the values of c for
                     which the homotopy passes near a singular system at some t in (0, 1).
    * white dots  -- pixels with a failed path.

Two frames are tracked, and each is drawn twice from one computation, bare and as a map with
Re(c) and Im(c) axes, the family's branch points c = -(d-1) zeta, zeta^(d-1) = 1, and gamma
marked:

    * homotopy_basins_teaching.png, homotopy_basins_teaching_annotated.png   d = 5
    * homotopy_basins.png, homotopy_basins_annotated.png                     d = 9

The d = 9 frame is drawn a third time, homotopy_basins_without_cosine.png, with log|s| itself
as the brightness, to show what the black bands are contour lines of.

Every coefficient given to the system is exact (``fractions.Fraction``; pixel coordinates are
rounded to millionths), and gamma is a fixed exact number, so nothing is random.

The tracked numbers are saved, so the images can be redrawn without tracking again:

    python homotopy_basins.py                  track both frames, save, draw the five images
    python homotopy_basins.py --render-only    draw from the saved numbers
    python homotopy_basins.py --workers 4      processes to track with (default: every CPU
                                               this process may run on)
    python homotopy_basins.py --supersample 2  track four pixels for each pixel of the image
                                               and average them
    python homotopy_basins.py --frame hero --tolerance 1e-7 --out elsewhere
                                               one frame at another tracking tolerance

The images are regenerated through ``tools/refresh_doc_artifacts.py``.  They are PNG only: the
image is a raster of solves.  The two frames are 1.2 million pixels and 9.1 million paths, about
eight minutes of one CPU.
"""

import argparse
import os
import time
from fractions import Fraction
from multiprocessing import Pool

import numpy as np

_OUT = os.path.dirname(os.path.abspath(__file__))

# the tracked numbers, under the docs' build output (not in git)
_SAVED = os.path.normpath(os.path.join(_OUT, '..', '..', '..', 'build', 'showpiece_data',
                                       'homotopy_basins'))

# pixel coordinates are rounded onto this grid, so that each is an exact rational
_DENOM = 10**6

# the tracking tolerance of the committed images
_TOLERANCE = 1e-6

# two endpoints closer than this are the same root.  Two tracked approximations of one root
# differ by far less; two roots of f differ by more unless c is within 1e-7 of a branch point.
_SAME_ROOT = 1e-4

_GAMMA = (Fraction(-24, 25), Fraction(7, 25))

# name: (degree, center of the window, half its width, output width, output height)
_FRAMES = {
    'teaching': (5, (1.2, -0.2), 9.0, 800, 450),
    'hero': (9, (2.5, -0.3), 16.4, 1200, 675),
}


# --- tracking: one total-degree homotopy per pixel -----------------------------------------------

_worker = {}


def _worker_init(degree, gamma_re, gamma_im, tolerance):
    """Set up one process: import bertini and keep what every pixel of the frame shares."""
    import bertini
    import bertini.tracking  # noqa: F401
    bertini.recording(False)
    _worker['bertini'] = bertini
    _worker['degree'] = degree
    _worker['tolerance'] = tolerance
    _worker['gamma'] = (gamma_re, gamma_im)
    _worker['zeta'] = np.exp(2j * np.pi * np.arange(degree) / degree)


def _exact_complex(re_exact, im_exact):
    """The symbolic number re + i*im, from two exact values (``Fraction`` or ``int``)."""
    bertini = _worker['bertini']
    return bertini.to_symbolic(re_exact) + bertini.I * bertini.to_symbolic(im_exact)


def _track_pixel(c_re, c_im):
    """Track the d paths of the homotopy to x^d - d*x - c for one exact c.

    Returns (s, steps, failures, collisions), as described at the top of this file."""
    bertini = _worker['bertini']
    tracking = bertini.tracking
    d = _worker['degree']

    x = bertini.Variable('x')
    t = bertini.Variable('t')
    H = bertini.System()
    H.add_function(_exact_complex(*_worker['gamma']) * t * (x**d - 1)
                   + (1 - t) * (x**d - d * x - _exact_complex(c_re, c_im)))
    H.add_path_variable(t)
    H.add_variable_group(bertini.VariableGroup([x]))

    tracker = bertini.DoublePrecisionTracker(H)
    tracker.setup(tracking.Predictor.RK4, _worker['tolerance'], 1e5,
                  tracking.SteppingConfig(), tracking.NewtonConfig())

    ends = np.zeros(d, dtype=complex)
    steps = 0
    failures = 0
    end = np.zeros(1, dtype=complex)
    for k, start in enumerate(_worker['zeta']):
        code = tracker.track_path(end, complex(1, 0), complex(0, 0), np.array([start]))
        steps += tracker.num_total_steps_taken()
        if code != tracking.SuccessCode.Success:
            failures += 1
        ends[k] = end[0]

    distinct = []
    for z in ends:
        if all(abs(z - w) > _SAME_ROOT for w in distinct):
            distinct.append(z)
    return (ends * _worker['zeta']).sum(), steps, failures, d - len(distinct)


def _row(args):
    """Track one row of pixels."""
    j, c_res, c_im = args
    s = np.zeros(len(c_res), dtype=complex)
    steps = np.zeros(len(c_res), dtype=np.int32)
    failures = np.zeros(len(c_res), dtype=np.int8)
    collisions = np.zeros(len(c_res), dtype=np.int8)
    for i, c_re in enumerate(c_res):
        s[i], steps[i], failures[i], collisions[i] = _track_pixel(c_re, c_im)
    return j, s, steps, failures, collisions


def _available_cpus():
    """The number of CPUs this process may run on."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def compute(degree, gamma, center, halfwidth, w, h, tolerance, workers):
    """Track every pixel of a w x h window.  Row j of each returned array is the row of pixels
    with the j-th smallest Im(c), so row 0 is the bottom of the picture.

    Returns a dict of the per-pixel arrays ``s``, ``steps``, ``failures``, ``collisions``."""
    halfheight = halfwidth * h / w
    xs = [Fraction(round((center[0] - halfwidth + 2 * halfwidth * i / (w - 1)) * _DENOM), _DENOM)
          for i in range(w)]
    ys = [Fraction(round((center[1] - halfheight + 2 * halfheight * j / (h - 1)) * _DENOM), _DENOM)
          for j in range(h)]
    channels = {'s': np.zeros((h, w), dtype=complex),
                'steps': np.zeros((h, w), dtype=np.int32),
                'failures': np.zeros((h, w), dtype=np.int8),
                'collisions': np.zeros((h, w), dtype=np.int8)}
    jobs = [(j, xs, ys[j]) for j in range(h)]
    t0 = time.perf_counter()

    def keep(n, result):
        j, s, steps, failures, collisions = result
        channels['s'][j] = s
        channels['steps'][j] = steps
        channels['failures'][j] = failures
        channels['collisions'][j] = collisions
        if n % max(1, h // 12) == 0:
            print(f'  row {n + 1}/{h}  ({time.perf_counter() - t0:.0f} s)', flush=True)

    if workers == 1:
        _worker_init(degree, gamma[0], gamma[1], tolerance)
        for n, job in enumerate(jobs):
            keep(n, _row(job))
    else:
        with Pool(workers, initializer=_worker_init,
                  initargs=(degree, gamma[0], gamma[1], tolerance)) as pool:
            for n, result in enumerate(pool.imap_unordered(_row, jobs, chunksize=1)):
                keep(n, result)
    print(f'  tracked {w} x {h} pixels, {degree} paths each, on {workers} processes '
          f'in {time.perf_counter() - t0:.0f} s')
    return channels


def report(channels, degree):
    """Print what the tracker did over the frame: the page's numbers come from here."""
    steps, failures, collisions = channels['steps'], channels['failures'], channels['collisions']
    pixels = steps.size
    collided = collisions > 0
    q = np.percentile(steps, [50, 99.7])
    print(f'  {pixels} pixels, {pixels * degree} paths')
    print(f'  steps per pixel: median {q[0]:.0f}, 99.7th percentile {q[1]:.0f}, most {steps.max()}')
    print(f'  pixels with a failed path: {int((failures > 0).sum())}')
    print(f'  pixels where two paths ended at one root: {int(collided.sum())} '
          f'({100 * collided.mean():.3f}%), of which every path reported success in '
          f'{int((collided & (failures == 0)).sum())}')


# --- the saved numbers ---------------------------------------------------------------------------

def _saved_path(name, degree, w, h, tolerance):
    """Where a frame's tracked numbers are kept."""
    return os.path.join(_SAVED, f'{name}_d{degree}_{w}x{h}_tolerance{tolerance:g}.npz')


def tracked_frame(name, supersample, tolerance, workers, render_only):
    """A frame's tracked numbers and the extent of its window: loaded if ``render_only``,
    tracked and saved otherwise."""
    degree, center, halfwidth, out_w, out_h = _FRAMES[name]
    w, h = out_w * supersample, out_h * supersample
    path = _saved_path(name, degree, w, h, tolerance)
    halfheight = halfwidth * h / w
    extent = [center[0] - halfwidth, center[0] + halfwidth,
              center[1] - halfheight, center[1] + halfheight]
    print(f'{name} frame (d = {degree}):')
    if render_only:
        if not os.path.exists(path):
            raise SystemExit(f'no saved numbers at {path}: '
                             'run without --render-only to track and save them')
        with np.load(path) as saved:
            channels = {key: saved[key] for key in ('s', 'steps', 'failures', 'collisions')}
        print(f'  loaded {path}')
    else:
        channels = compute(degree, _GAMMA, center, halfwidth, w, h, tolerance, workers)
        os.makedirs(_SAVED, exist_ok=True)
        np.savez_compressed(path, **channels)
        print(f'  saved {path}')
    report(channels, degree)
    return channels, degree, extent


# --- drawing -------------------------------------------------------------------------------------

def _blur(channel, sigma):
    """Gaussian blur of one 2-D channel, with reflected edges."""
    h, w = channel.shape
    tile = np.block([[channel, channel[:, ::-1]], [channel[::-1], channel[::-1, ::-1]]])
    fy = np.fft.fftfreq(tile.shape[0])[:, None]
    fx = np.fft.fftfreq(tile.shape[1])[None, :]
    kernel = np.exp(-2 * (np.pi * sigma) ** 2 * (fx ** 2 + fy ** 2))
    return np.real(np.fft.ifft2(np.fft.fft2(tile) * kernel))[:h, :w]


def _downsample(img, factor):
    """Average an (h, w, 3) image over factor x factor blocks."""
    h, w = img.shape[:2]
    return img[:h - h % factor, :w - w % factor]\
        .reshape(h // factor, factor, w // factor, factor, -1).mean(axis=(1, 3))


def _smooth_background(field, block):
    """The slowly varying part of a field: the median of each block x block tile, spread back
    over the tile and blurred.  An arc a few pixels wide never fills half a tile, so it does
    not move the median."""
    h, w = field.shape
    hh, ww = h - h % block, w - w % block
    tiles = field[:hh, :ww].reshape(hh // block, block, ww // block, block)
    coarse = np.median(tiles.transpose(0, 2, 1, 3).reshape(hh // block, ww // block, -1), axis=2)
    full = np.kron(coarse, np.ones((block, block)))
    full = np.pad(full, ((0, h - hh), (0, w - ww)), mode='edge')
    return _blur(full, sigma=block)


def _shade(channels, supersample, cosine=True):
    """The RGB image of a frame's tracked numbers, at the output size.

    With ``cosine`` the size of s is drawn as bands, 1/2 + 1/2 cos(2 pi 2.2 log|s|); without it,
    as log|s| itself, from black at its smallest values to bright at its largest."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.colors as mcolors

    s, steps, failures = channels['s'], channels['steps'], channels['failures']
    w = steps.shape[1]

    # the step count above its smooth background, scaled so the arcs reach 1.  Away from the
    # arcs the count rises slowly toward the far field; that rise is the background.
    effort = np.log1p(steps.astype(float))
    above = np.clip(effort - _smooth_background(effort, block=max(4, w // 40)), 0, None)
    arcs = np.clip(above / (np.percentile(above, 99.7) + 1e-9), 0, 1)

    log_s = np.log(np.abs(s) + 1e-12)
    if cosine:
        band = 0.5 + 0.5 * np.cos(2 * np.pi * 2.2 * log_s)
    else:
        low, high = np.percentile(log_s, [0.1, 99.9])
        band = np.clip((log_s - low) / (high - low), 0, 1)
    hue = (np.angle(s) / (2 * np.pi)) % 1.0

    value = np.clip(0.10 + 0.46 * band + 0.26 * arcs + 0.40 * arcs ** 3, 0, 1)
    saturation = np.clip(1.0 - 0.75 * arcs ** 4, 0.35, 1.0)
    rgb = mcolors.hsv_to_rgb(np.stack([hue, saturation, value], axis=-1))
    img = np.clip(rgb + (failures > 0)[..., None] * 0.55, 0, 1)

    return np.clip(_downsample(img, supersample), 0, 1)


def render(channels, supersample, out_png, cosine=True):
    """Write the bare image; ``cosine`` as for ``_shade``."""
    import matplotlib.image as mimage
    mimage.imsave(out_png, _shade(channels, supersample, cosine), origin='lower')
    print('  wrote', out_png)


def render_annotated(channels, supersample, degree, extent, out_png):
    """Write the same image as a map: Re(c) and Im(c) axes, the branch points
    c = -(d-1) zeta, zeta^(d-1) = 1, on their circle, gamma and the ray from the origin toward
    -gamma, and an outline around the pixels where two paths ended at one root."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    img = _shade(channels, supersample)
    bg = '#05060a'
    plt.rcParams.update({'figure.facecolor': bg, 'axes.facecolor': bg})
    fig, ax = plt.subplots(figsize=(12, 7.4))
    ax.imshow(img, origin='lower', extent=extent, interpolation='bilinear')

    radius = degree - 1
    branch = -radius * np.exp(2j * np.pi * np.arange(degree - 1) / (degree - 1))
    ax.scatter(branch.real, branch.imag, s=130, facecolors='none',
               edgecolors='white', linewidths=1.6, zorder=5)
    for b in branch:
        if abs(b.imag) < 1e-9:
            label = f'${round(b.real)}$'
        elif abs(b.real) < 1e-9:
            label = f'${round(b.imag)}i$'
        else:
            label = f'${radius}e^{{{np.angle(b) / np.pi:+.2g}\\pi i}}$'
        ax.annotate(label, (b.real, b.imag), textcoords='offset points', xytext=(9, 9),
                    color='white', fontsize=9)
    theta = np.linspace(0, 2 * np.pi, 400)
    ax.plot(radius * np.cos(theta), radius * np.sin(theta),
            color='white', lw=0.6, ls=':', alpha=0.45,
            label=f'the branch points lie on $|c| = {radius}$')

    collided = (channels['collisions'] > 0).astype(float)
    if collided.any():
        ax.contour(_blur(collided, sigma=supersample), levels=[0.25], extent=extent,
                   colors='white', linewidths=0.7, alpha=0.9)
        ax.plot([], [], color='white', lw=0.7, label='two paths ended at one root')

    gamma = complex(*_GAMMA)
    ax.scatter([gamma.real], [gamma.imag], s=30, color='white', zorder=6)
    ax.annotate(r'$\gamma$', (gamma.real, gamma.imag), textcoords='offset points',
                xytext=(-16, 7), color='white', fontsize=12)
    far = -gamma * 2 * max(abs(edge) for edge in extent)
    ax.plot([0, far.real], [0, far.imag], color='white', lw=0.8, ls='--', alpha=0.7,
            label=r'from the origin toward $-\gamma$')
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])

    ax.set_xlabel(r'$\operatorname{Re}\, c$', color='#c9d3e0')
    ax.set_ylabel(r'$\operatorname{Im}\, c$', color='#c9d3e0')
    ax.tick_params(colors='#8896aa')
    for spine in ax.spines.values():
        spine.set_color('#223')
    ax.set_title(f'the branch points  $c = -{radius}\\zeta$,  $\\zeta^{{{radius}}} = 1$',
                 color='#e8eef7', fontsize=11)
    leg = ax.legend(loc='lower left', framealpha=0.15, labelcolor='#c9d3e0', fontsize=9)
    leg.get_frame().set_edgecolor('#223')
    fig.savefig(out_png, dpi=110, facecolor=bg, bbox_inches='tight')
    plt.close(fig)
    print('  wrote', out_png)


# --- the two frames ------------------------------------------------------------------------------

_IMAGES = {
    'teaching': ('homotopy_basins_teaching.png', 'homotopy_basins_teaching_annotated.png'),
    'hero': ('homotopy_basins.png', 'homotopy_basins_annotated.png'),
}

# the frames that are also drawn without the cosine, to show what the bands are contours of
_WITHOUT_COSINE = {'hero': 'homotopy_basins_without_cosine.png'}


def main():
    """Track (or load) both frames and write the five images beside this script."""
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--render-only', action='store_true',
                   help='draw from the saved numbers; track nothing')
    p.add_argument('--workers', type=int, default=_available_cpus(),
                   help='processes to track with (default: every CPU this process may run on)')
    p.add_argument('--supersample', type=int, default=1,
                   help='tracked pixels per pixel of the image, along each axis (default 1)')
    p.add_argument('--tolerance', type=float, default=_TOLERANCE,
                   help=f'tracking tolerance (default {_TOLERANCE:g}, that of the committed images)')
    p.add_argument('--frame', choices=sorted(_IMAGES), default=None,
                   help='one frame only (default: both)')
    p.add_argument('--out', default=_OUT, help='folder for the images (default: beside this script)')
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    for name, (bare, annotated) in _IMAGES.items():
        if args.frame not in (None, name):
            continue
        channels, degree, extent = tracked_frame(name, args.supersample, args.tolerance,
                                                 args.workers, args.render_only)
        render(channels, args.supersample, os.path.join(args.out, bare))
        render_annotated(channels, args.supersample, degree, extent,
                         os.path.join(args.out, annotated))
        if name in _WITHOUT_COSINE:
            render(channels, args.supersample, os.path.join(args.out, _WITHOUT_COSINE[name]),
                   cosine=False)


if __name__ == '__main__':
    main()
