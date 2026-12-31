"""Each condition measure says in its name which coordinates it is in (ADR-0110, as ADR-0069 for the
accuracy estimates).

``condition_number_internal_coords`` and ``singular_values_internal_coords`` are measured on the
solver's homogenized system, at the endpoint scaled to unit length in each variable group, as the
conjugate patch there would measure them; the first is what ``condition_number_threshold`` is
compared with.  ``condition_number_user_coords`` and ``singular_values_user_coords`` are those of
the caller's own Jacobian at the caller's own point.  The bare names ``condition_number`` and
``singular_values`` held the internal ones, and beside the user's read as the user's; they are
retired, and say so when read.
"""

import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.config import writable_fields


def _metadata():
    pb.random.set_random_seed(1)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x ** 2 + y ** 2 - 1, x - y])
    solver = ZeroDimSolver(system)
    result = solver.solve(show_progress=False)
    return list(result.paths.metadata)


def test_both_measures_are_there_under_their_names():
    for m in _metadata():
        assert len(m.endgame.singular_values_internal_coords) == 2    # one per function
        assert len(m.endgame.singular_values_user_coords) == 2
        assert float(m.endgame.condition_number_internal_coords) >= 1
        assert float(m.endgame.condition_number_user_coords) >= 1


@pytest.mark.parametrize('bare, successors', [
    ('condition_number', ('condition_number_internal_coords', 'condition_number_user_coords')),
    ('singular_values', ('singular_values_internal_coords', 'singular_values_user_coords')),
])
def test_the_bare_names_are_retired_and_say_what_to_read(bare, successors):
    m = _metadata()[0]
    with pytest.raises(RuntimeError) as refusal:
        getattr(m, bare)
    for successor in successors:
        assert successor in str(refusal.value)
    # getattr with a default swallows an AttributeError, not this
    with pytest.raises(RuntimeError):
        getattr(m, bare, None)


def test_the_retired_names_are_not_fields():
    endgame_fields = writable_fields(type(_metadata()[0].endgame))
    assert 'condition_number_internal_coords' in endgame_fields
    assert 'condition_number_user_coords' in endgame_fields
    assert 'condition_number' not in endgame_fields
    assert 'condition_number' not in writable_fields(type(_metadata()[0]))
    assert 'singular_values' not in pb.nag_algorithm.DATAFRAME_COLUMNS
