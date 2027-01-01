"""Parameter homotopy: solve one member of a family once, then reach every other member from it.

Two unit circles, one fixed at the origin and one centred at (a, 0); the centre a is the parameter.
Run:  python parameter_homotopy.py
"""

from fractions import Fraction

import bertini

if not bertini.recording():      # record here, unless a directory is set already
    bertini.records_dir("circle_sweep_records")
bertini.random.seed(42)


def the_family():
    """x^2 + y^2 - 1 and (x - a)^2 + y^2 - 1: the two circles, with the centre a as a parameter."""
    x, y, a = bertini.variables(['x', 'y', 'a'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(a)
              .add_function(x**2 + y**2 - 1)
              .add_function((x - a)**2 + y**2 - 1))
    return family, a


def solve_a_generic_member(family, a):
    """Solve one member, at a generic complex centre, from scratch.  Its solutions start every
    other member's paths."""
    return bertini.solve(family.specialize({a: bertini.random.complex_bounded_modulus()}))


def sweep(family, a, generic):
    """Reach members with real centres from -9/5 to 9/5, each from the generic member's solutions."""
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
    centres, points = [], []
    for centre in [Fraction(k, 5) for k in range(-9, 10)]:
        here = solver.solve(generic, target_parameters={a: centre})
        for solution in here.solutions.real:
            x, y = complex(solution[0]).real, complex(solution[1]).real
            assert abs(x**2 + y**2 - 1) < 1e-8                       # on the fixed circle
            assert abs((x - float(centre))**2 + y**2 - 1) < 1e-8     # on the moved one
            points.append((x, y))
        centres.append(float(centre))
    return centres, points


def plot(centres, points):
    import matplotlib.pyplot as plt
    figure, ax = plt.subplots(figsize=(6.4, 2.9), layout='constrained')
    for centre in centres:
        ax.add_patch(plt.Circle((centre, 0), 1, color='xkcd:pale blue', fill=False, zorder=1))
    ax.add_patch(plt.Circle((0, 0), 1, color='b', fill=False, linewidth=1.5, zorder=2))
    ax.scatter([p[0] for p in points], [p[1] for p in points], s=14, zorder=3)
    ax.set_aspect('equal', 'box')
    ax.axis([-2.9, 2.9, -1.15, 1.15])
    figure.savefig('parameter_homotopy_circle.png')
    figure.savefig('parameter_homotopy_circle.svg')


def main():
    family, a = the_family()
    generic = solve_a_generic_member(family, a)
    centres, points = sweep(family, a, generic)
    plot(centres, points)


if __name__ == '__main__':
    main()
