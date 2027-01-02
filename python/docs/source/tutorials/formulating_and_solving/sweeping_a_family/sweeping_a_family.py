"""Sweeping a family: the number of real equilibria of three Kuramoto oscillators over a plane of
their natural frequencies, computed as one solve with a target for each path.

Run:  python sweeping_a_family.py
It writes sweeping_a_family_kuramoto.png and sweeping_a_family_kuramoto.svg in the folder it runs in.
"""

from collections import Counter
from fractions import Fraction

import numpy as np

import bertini

bertini.random.seed(3)

CELLS = 140                  # cells along each axis of the picture
HALF_WIDTH = Fraction(3, 4)  # the plane is -3/4 <= w1, w2 <= 3/4


def the_family():
    """The equilibria of three Kuramoto oscillators with coupling K = 1 and the third phase fixed at 0.

    s_i and c_i are the sine and cosine of the phase of oscillator i, and w1, w2 are the natural
    frequencies of the first two oscillators, the parameters of the family."""
    s1, c1, s2, c2, w1, w2 = bertini.variables(['s1', 'c1', 's2', 'c2', 'w1', 'w2'])
    third = Fraction(1, 3)
    family = (bertini.System().add_variable_group([s1, c1, s2, c2])
              .add_parameter(w1).add_parameter(w2)
              .add_function(w1 - third * ((s1*c2 - c1*s2) + s1))
              .add_function(w2 - third * ((s2*c1 - c2*s1) + s2))
              .add_function(s1**2 + c1**2 - 1)
              .add_function(s2**2 + c2**2 - 1))
    return family, w1, w2


def cell_centres():
    """The centre of each cell along one axis, exact."""
    return [HALF_WIDTH * Fraction(2 * k + 1 - CELLS, CELLS) for k in range(CELLS)]


def count_real_solutions(family, w1, w2, centres):
    """Solve a generic member, then every member at the centre of a cell in one solve, and count
    the real solutions of each."""
    generic = bertini.solve(family.specialize({w1: bertini.random.complex_bounded_modulus(), w2: bertini.random.complex_bounded_modulus()}),
                            show_progress=False)
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='random'))
    targets = [{w1: a, w2: b} for b in centres for a in centres]
    num_start_points = len(generic.solutions)
    sweep = solver.solve(list(generic.solutions) * len(targets),
                         target_parameters=[target for target in targets for _ in range(num_start_points)],
                         show_progress=False)
    assert sweep.is_complete
    real_count = Counter((Fraction(str(solution.parameters[w1])), Fraction(str(solution.parameters[w2])))
                         for solution in sweep.solutions.real)
    return np.array([[real_count[(a, b)] for a in centres] for b in centres])


def plot(counts):
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap

    edges = np.linspace(-float(HALF_WIDTH), float(HALF_WIDTH), CELLS + 1)
    colours = ListedColormap(['#cce3fd', '#6aabf1', '#2370cd', '#0e3d7e'])   # 0, 2, 4, 6
    norm = BoundaryNorm([-1, 1, 3, 5, 7], colours.N)
    figure, ax = plt.subplots(figsize=(5.6, 4.6), layout='constrained')
    mesh = ax.pcolormesh(edges, edges, counts, cmap=colours, norm=norm, rasterized=True)
    bar = figure.colorbar(mesh, ax=ax, ticks=[0, 2, 4, 6])
    bar.set_label('number of real equilibria')
    ax.set_xlabel(r'$\omega_1$')
    ax.set_ylabel(r'$\omega_2$')
    ax.set_aspect('equal', 'box')
    figure.savefig('sweeping_a_family_kuramoto.png', dpi=150)
    figure.savefig('sweeping_a_family_kuramoto.svg', dpi=150)


def main():
    family, w1, w2 = the_family()
    counts = count_real_solutions(family, w1, w2, cell_centres())
    print(f'{counts.size} members, by their number of real solutions:',
          {int(count): n for count, n in sorted(Counter(counts.flat).items())})
    plot(counts)


if __name__ == '__main__':
    main()
