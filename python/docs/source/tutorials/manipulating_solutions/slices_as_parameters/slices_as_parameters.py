"""A slice as a parameter of a family -- Bertini 2 tutorial (slices_as_parameters).

A unit sphere cut by a slice of two linear forms is a family whose parameter is the slice.  One
member is solved from scratch, at a random complex slice, and the family's parameter homotopy
moves its two points to other slices: a whole slice, one linear form of it, and parallel slices.

Run:  python slices_as_parameters.py
"""

from fractions import Fraction

import numpy as np

import bertini
from bertini import Slice

bertini.random.set_random_seed(11)


def rounded(points):
    """The points' real parts, rounded to six places, in order.  Adding 0.0 turns -0.0 into 0.0."""
    return sorted(tuple(round(complex(c).real, 6) + 0.0 for c in point) for point in points)


def main():
    x, y, z = bertini.variables(['x', 'y', 'z'])
    sphere = bertini.System().add_variable_group([x, y, z]).add_function(x**2 + y**2 + z**2 - 1)

    # a slice added to a system is a parameter of it
    witness_slice = Slice.random_complex(bertini.VariableGroup([x, y, z]), 2)
    sliced = sphere.clone().add(witness_slice, name='L')
    L = sliced.slices.L
    assert isinstance(L, bertini.SliceValuedParameter)
    assert L.value.dimension() == 2
    assert sphere.clone().add(witness_slice).slices[0].place == 0     # a slice with no name

    # a member of the family is the system with another slice
    z_is_zero = Slice.from_coefficients([[0, 0, 1, 0]], [x, y, z])
    y_is_x = Slice.from_coefficients([[-1, 1, 0, 0]], [x, y, z])
    diagonal = z_is_zero & y_is_x
    member = sliced.specialize({L: diagonal})
    assert [[int(complex(c).real) for c in row] for row in member.slices.L.value.coefficients()] == \
        [[0, 0, 1, 0], [-1, 1, 0, 0]]

    # a slice with no value yet
    unset = sphere.clone().add_slice(dimension=2, name='L')
    assert not unset.has_every_parameter_value()
    try:
        unset.eval(np.array([0.5 + 0.1j, 0.3 - 0.2j, 0.7 + 0.4j]))
        raise AssertionError('a system with a slice that has no value was evaluated')
    except bertini.InvalidOperation:
        pass
    assert unset.specialize({unset.slices.L: witness_slice}).has_every_parameter_value()
    assert unset.is_same_family(sliced)

    # the generic member, solved from scratch, and the family's parameter homotopy
    result_first = bertini.solve(sliced, show_progress=False)
    assert result_first.num_paths == 2 and len(result_first.solutions) == 2
    solver = bertini.HomotopySolver(bertini.parameter_homotopy(sliced, gamma='none'))

    # move the whole slice
    result_moved = solver.solve(result_first, target_parameters={L: diagonal}, show_progress=False)
    print(result_moved.moved_parameters)
    print(rounded(result_moved.solutions))

    # move one linear form and hold the other
    result_moved = solver.solve(result_first, target_parameters={L[-1]: y_is_x}, show_progress=False)
    print(result_moved.moved_parameters)
    held = witness_slice[0]
    for solution in result_moved.solutions:
        point = np.array([complex(c) for c in solution])
        assert abs(point[1] - point[0]) < 1e-10                  # on the moved form, y = x
        assert abs(complex(held.eval(point)[0])) < 1e-10        # on the held form
        assert abs(point @ point - 1) < 1e-10                    # on the sphere

    # parallel slices
    for height in (Fraction(0), Fraction(1, 2), Fraction(3, 5)):
        result = solver.solve(result_first, target_parameters={L: diagonal.translated([0, 0, height])},
                              show_progress=False)
        print(height, rounded(result.solutions))


if __name__ == '__main__':
    main()
