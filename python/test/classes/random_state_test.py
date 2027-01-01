"""Getting and setting the random state (bertiniteam/b2#518): the draws after set_random_state are
the draws that followed get_random_state, so a computation written out between its stages continues
with the numbers an uninterrupted run would have drawn.  A solve's seed comes from the master seed
and what is asked, and from nothing else (ADR-0130)."""
import hashlib
import pickle

import pytest

import bertini
from bertini.random import RandomState, get_random_state, set_random_state


def _digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def _draws_from_here():
    """A homotopy's worth of draws of every kind: vectors, the seed of a solve, a matrix."""
    return (repr(list(bertini.random.random_vector(3))),
            bertini.random._seed_for_a_solve(_digest('asked')),
            repr(bertini.random.random_matrix(2, 3, orthonormal=False).tolist()),
            repr(bertini.random.random_real()))


def _circle_and_line():
    x, y = bertini.variables(['x', 'y'])
    system = bertini.System()
    system.add_variable_group(x, y)
    system.add_functions([x**2 + y**2 - 1, x - y])
    return system


def test_a_state_set_again_draws_what_followed_getting_it():
    bertini.random.set_random_seed(1042)
    _draws_from_here()
    state = get_random_state()
    after_getting_it = _draws_from_here()

    bertini.random.set_random_seed(77)
    _draws_from_here()
    set_random_state(state)
    assert _draws_from_here() == after_getting_it
    assert bertini.random.get_random_seed() == 1042


def test_a_solve_after_setting_a_state_finds_what_the_solve_after_getting_it_found():
    system = _circle_and_line()

    def solved():
        solver = bertini.nag_algorithm.ZeroDimSolver(system)
        result = solver.solve()
        return sorted(repr([complex(c) for c in s]) for s in result.paths.endpoints)

    bertini.random.set_random_seed(3)
    _draws_from_here()
    state = get_random_state()
    after_getting_it = (solved(), _draws_from_here())

    _draws_from_here()
    set_random_state(state)
    assert (solved(), _draws_from_here()) == after_getting_it


def test_a_state_saved_between_solves_and_set_again_repeats_the_solves_after_it():
    system = _circle_and_line()
    bertini.random.set_random_seed(19)
    bertini.solve(system, show_progress=False)
    saved = RandomState.from_text(get_random_state().to_text())
    next_solve = bertini.solve(system, show_progress=False)
    bertini.random.set_random_seed(20)
    assert bertini.solve(system, show_progress=False).run_id != next_solve.run_id

    set_random_state(saved)
    assert bertini.solve(system, show_progress=False).run_id == next_solve.run_id


def test_a_state_holds_the_seed_and_compares_by_its_fields():
    bertini.random.set_random_seed(5)
    state = get_random_state()
    assert (state.global_seed, state.seed_chosen) == (5, True)
    assert not hasattr(state, 'times_asked')
    assert get_random_state() == state
    _draws_from_here()
    assert get_random_state() != state


def test_a_state_prints_its_seed():
    bertini.random.set_random_seed(5)
    assert repr(get_random_state()) == '<RandomState: global seed 5>'
    assert repr(RandomState()) == '<RandomState: no seed chosen>'


def test_a_state_built_field_by_field_draws_as_one_got():
    bertini.random.set_random_seed(11)
    _draws_from_here()
    got = get_random_state()
    after_getting_it = _draws_from_here()

    built = RandomState()
    built.global_seed = got.global_seed
    built.seed_chosen = got.seed_chosen
    built.draw_stream = got.draw_stream
    bertini.random.set_random_seed(12)
    set_random_state(built)
    assert _draws_from_here() == after_getting_it


def test_a_state_goes_through_text_and_pickle():
    bertini.random.set_random_seed(13)
    _draws_from_here()
    state = get_random_state()
    text = state.to_text()
    assert text.startswith('b2randstate/1\nglobal_seed 13\nseed_chosen 1\ndraw_stream ')
    assert RandomState.from_text(text) == state
    assert pickle.loads(pickle.dumps(state)) == state


def test_a_text_that_is_not_a_state_is_refused():
    bertini.random.set_random_seed(9)
    text = get_random_state().to_text()
    with_an_ordinal = text.replace('draw_stream', 'solve_ordinal 1\ndraw_stream')
    with_counts = text.replace('draw_stream', 'times_asked 0\ndraw_stream')
    for bad in ('', 'global_seed 9', text.replace('b2randstate/1', 'b2randstate/2'),
                text.split('draw_stream')[0], with_an_ordinal, with_counts):
        with pytest.raises(ValueError, match='b2randstate/1'):
            RandomState.from_text(bad)


def test_the_solve_seed_chain_is_gone():
    assert not hasattr(bertini.random, 'advance_solve_seed')
    assert not hasattr(bertini.random, 'derive_solve_seed')
    assert not hasattr(RandomState(), 'solve_ordinal')


def test_a_solve_seed_depends_on_the_master_seed_and_what_is_asked_and_nothing_else():
    asked_a, asked_b = _digest('one solve'), _digest('another solve')
    bertini.random.set_random_seed(42)
    a = bertini.random._seed_for_a_solve(asked_a)
    b = bertini.random._seed_for_a_solve(asked_b)
    assert a != b and 0 not in {a, b}
    assert bertini.random._seed_for_a_solve(asked_a) == a      # asked again, the same seed

    bertini.random.set_random_seed(42)
    assert bertini.random._seed_for_a_solve(asked_b) == b
    assert bertini.random._seed_for_a_solve(asked_a) == a
    bertini.random.set_random_seed(43)
    assert bertini.random._seed_for_a_solve(asked_a) != a


def test_inside_the_scope_of_a_seed_the_global_seed_is_that_seed_and_afterwards_all_is_as_it_was():
    bertini.random.set_random_seed(21)
    bertini.random.random_real()
    before = get_random_state()
    with bertini.random._ScopedSolveSeed(977):
        assert bertini.random.get_random_seed() == 977
        bertini.random.random_real()
    assert get_random_state() == before
