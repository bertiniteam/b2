"""A path's metadata as exact JSON, and back (bertiniteam/b2#521): every field of every stage reads
back equal, so a program that keeps solutions between runs keeps what b2 knew about them."""
import copy
import json
import pickle
from fractions import Fraction

import pytest

import bertini as pb
from bertini import ZeroDimSolver

STAGES = ('pre_endgame', 'midpath', 'endgame', 'endpoint', 'solution')
WHOLE_PATH_FIELDS = ('path_index', 'time_seconds', 'error_message')


def _metadata(mptype, max_num_steps=None):
    """The metadata of every path of a small solve.  With ``max_num_steps``, every track to the
    endgame boundary runs out of steps, so each one has the point it stopped at."""
    pb.random.set_random_seed(4)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([x ** 2 + y ** 2 - 1, x - y])
    solver = ZeroDimSolver(system, mptype=mptype)
    if max_num_steps is not None:
        # three steps of at most 1/2 could cover the 9/10 to the boundary, so the solve is not
        # refused; but steps begin at 1/10 and grow only after five successes in a row
        solver.update(max_num_steps=max_num_steps, max_step_size=Fraction(1, 2))
    result = solver.solve(show_progress=False)
    return list(result.paths.metadata)


def _fields(stage):
    """Every field a stage's metadata answers, found on its class, so a field added later is
    compared too."""
    cls = type(stage)
    return [name for name in dir(cls) if not name.startswith('_') and isinstance(getattr(cls, name), property)]


def _as_text(value):
    """A field's value as text to compare: a vector, or a list of them, as the list of its entries."""
    if hasattr(value, '__len__') and not isinstance(value, str):
        return repr([_as_text(entry) if hasattr(entry, '__len__') else entry for entry in value])
    return repr(value)


def _same_stage(stage_a, stage_b, stage):
    assert type(stage_a) is type(stage_b), stage
    names = _fields(stage_a)
    assert names, stage
    for name in names:
        assert _as_text(getattr(stage_a, name)) == _as_text(getattr(stage_b, name)), stage + '.' + name


def _same(a, b):
    for name in WHOLE_PATH_FIELDS:
        assert repr(getattr(a, name)) == repr(getattr(b, name)), name
    for stage in STAGES:
        _same_stage(getattr(a, stage), getattr(b, stage), stage)


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_solves_metadata_reads_back_equal_in_every_field(mptype):
    for m in _metadata(mptype):
        text = m.to_json()
        metadata_loaded = type(m).from_json(text)
        _same(metadata_loaded, m)
        assert metadata_loaded.to_json() == text


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_metadata_pickles_and_copies_whole(mptype):
    """Every field, the read-only ones too: the singular values and the point a path stopped at
    were dropped when pickling went through the writable fields."""
    metadata = _metadata(mptype)
    assert any(len(m.endgame.singular_values_internal_coords) for m in metadata)
    assert any(len(m.endgame.singular_values_user_coords) for m in metadata)
    assert any(len(m.endgame.samples) for m in metadata)
    for m in metadata:
        for metadata_loaded in (pickle.loads(pickle.dumps(m)), copy.copy(m), copy.deepcopy(m)):
            _same(metadata_loaded, m)


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_the_solves_here_give_every_read_only_field_something_to_lose(mptype):
    """The stage tests below would pass on empty fields; these solves fill them."""
    succeeded, abandoned = _metadata(mptype), _metadata(mptype, max_num_steps=3)
    assert any(len(m.endgame.samples) for m in succeeded)
    assert any(len(m.endgame.singular_values_internal_coords) for m in succeeded)
    assert any(len(m.endgame.singular_values_user_coords) for m in succeeded)
    assert all(len(m.pre_endgame.latest_path_point) for m in abandoned)


@pytest.mark.parametrize('stage', STAGES)
@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_stage_held_alone_pickles_and_copies_whole(mptype, stage):
    """A stage held alone, and not inside a whole path's metadata, lost its read-only fields (the
    samples, the singular values, the point a track stopped at) when it was pickled or copied."""
    for m in _metadata(mptype) + _metadata(mptype, max_num_steps=3):
        held = getattr(m, stage)
        for stage_loaded in (pickle.loads(pickle.dumps(held)), copy.copy(held), copy.deepcopy(held)):
            _same_stage(stage_loaded, held, stage)


@pytest.mark.parametrize('stage', STAGES)
@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_stages_text_is_its_part_of_the_whole_paths_text(mptype, stage):
    for m in _metadata(mptype) + _metadata(mptype, max_num_steps=3):
        held = getattr(m, stage)
        text = held.to_json()
        assert json.loads(text) == json.loads(m.to_json())[stage]
        stage_loaded = type(held).from_json(text)
        _same_stage(stage_loaded, held, stage)
        assert stage_loaded.to_json() == text


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_what_an_endpoint_says_about_itself_is_in_the_endpoint_object_and_only_there(mptype):
    metadata = _metadata(mptype)
    assert any(m.endpoint.is_finite and m.endpoint.is_real for m in metadata)   # something to lose
    for m in metadata:
        whole = json.loads(m.to_json())
        assert whole['endpoint'] == {'is_finite': m.endpoint.is_finite,
                                     'is_real': m.endpoint.is_real,
                                     'is_nonsolution': m.endpoint.is_nonsolution}
        for fact in ('is_finite', 'is_real', 'is_nonsolution'):
            assert fact not in whole['solution']
        assert type(m).from_json(m.to_json()).endpoint == m.endpoint


@pytest.mark.parametrize('stage', STAGES)
def test_text_that_is_not_such_a_stage_is_refused(stage):
    cls = type(getattr(_metadata('double')[0], stage))
    with pytest.raises(ValueError, match=stage):
        cls.from_json('not json')
    with pytest.raises(ValueError, match=stage):
        cls.from_json('{}')


def test_text_that_is_not_such_metadata_is_refused():
    """b2meta/1, the flat metadata from before it was kept stage by stage, is not read."""
    m = _metadata('double')[0]
    with pytest.raises(ValueError, match='b2meta/2'):
        type(m).from_json('{"format": "b2meta/1"}')
    with pytest.raises(ValueError):
        type(m).from_json('not json')
