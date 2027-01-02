"""What a path's metadata says, and the columns a table of solutions has.

- A path's metadata is one object for each stage of the solve; the two stages that are about the
  path as a whole, ``midpath`` and ``solution``, are columns of ``to_dataframe`` field for field, so
  a program that reads the table misses none of them (b2#497).
- ``to_dataframe`` has the columns ``DATAFRAME_COLUMNS`` names, in that order, and each holds what its
  name says.
- A path has a cycle number exactly when its endgame succeeded; otherwise it is None, not 0
  (b2#536).
- ``solution_index`` and ``cycle_num`` are retired, and reading either says what to read instead
  (b2#543, b2#536).
"""

import numpy as np
import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.nag_algorithm import DATAFRAME_COLUMNS

METADATA_CLASSES = (pb.nag_algorithm.ZeroDimMetaDataDoublePrec,
                    pb.nag_algorithm.ZeroDimMetaDataMultiPrec)


def _readable_fields(cls):
    """The properties a metadata object answers: the retired ones raise when read."""
    m = cls()
    names = []
    for name in dir(cls):
        if name.startswith('_') or not isinstance(getattr(cls, name), property):
            continue
        try:
            getattr(m, name)
        except RuntimeError:
            continue
        names.append(name)
    return names


@pytest.mark.parametrize('cls', METADATA_CLASSES)
def test_the_metadata_holds_one_object_for_each_stage(cls):
    m = cls()
    assert type(m.pre_endgame).__name__.startswith('TrackMetaData')
    assert type(m.midpath).__name__ == 'MidpathMetaData'
    assert type(m.endgame).__name__.startswith('EndgameMetaData')
    assert type(m.endpoint).__name__ == 'EndpointMetaData'
    assert type(m.solution).__name__ == 'SolutionMetaData'


@pytest.mark.parametrize('stage', [pb.nag_algorithm.MidpathMetaData, pb.nag_algorithm.EndpointMetaData,
                                   pb.nag_algorithm.SolutionMetaData])
def test_every_field_of_the_whole_path_stages_is_a_column(stage):
    assert set(_readable_fields(stage)) <= set(DATAFRAME_COLUMNS)


def test_the_column_list_is_public():
    assert 'DATAFRAME_COLUMNS' in pb.nag_algorithm.__all__
    assert len(set(DATAFRAME_COLUMNS)) == len(DATAFRAME_COLUMNS)
    assert DATAFRAME_COLUMNS[0] == 'solution' and DATAFRAME_COLUMNS[-1] == 'system'
    assert 'singular_values_internal_coords' in DATAFRAME_COLUMNS


@pytest.mark.parametrize('cls', METADATA_CLASSES)
@pytest.mark.parametrize('retired, successor', [('solution_index', 'path_index'),
                                                ('cycle_num', 'cycle_number')])
def test_a_retired_field_says_what_to_read_instead(cls, retired, successor):
    with pytest.raises(RuntimeError, match=successor):
        getattr(cls(), retired)


def _solve_with_paths_to_infinity(endgame):
    """A double root at (1, 1), a simple one at (-2, -1/2), and three paths to infinity."""
    pb.random.seed(7)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1) ** 2 * (x + 2), x * y - 1])
    solver = ZeroDimSolver(system, endgame=endgame, mptype='double')
    return solver.solve(show_progress=False)


@pytest.mark.parametrize('endgame', ['cauchy', 'powerseries'])
def test_a_path_has_a_cycle_number_exactly_when_its_endgame_succeeded(endgame):
    result = _solve_with_paths_to_infinity(endgame)
    with_one = without = 0
    for m in result.paths.metadata:
        if m.endgame.success_code == pb.SuccessCode.Success:
            assert isinstance(m.endgame.cycle_number, int) and m.endgame.cycle_number >= 1, m.path_index
            with_one += 1
        else:
            assert m.endgame.cycle_number is None, m.path_index
            without += 1
    assert with_one > 0 and without > 0


def test_no_cycle_number_survives_json_and_pickling():
    import pickle
    result = _solve_with_paths_to_infinity('cauchy')
    m = next(m for m in result.paths.metadata if m.endgame.cycle_number is None)
    assert type(m).from_json(m.to_json()).endgame.cycle_number is None
    assert pickle.loads(pickle.dumps(m)).endgame.cycle_number is None


def test_the_cycle_number_can_be_set_and_cleared():
    m = pb.nag_algorithm.EndgameMetaDataDoublePrec()
    assert m.cycle_number is None
    m.cycle_number = 3
    assert m.cycle_number == 3
    m.cycle_number = None
    assert m.cycle_number is None


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_stages_dict_holds_its_vectors_and_gives_the_stage_back(mptype):
    """to_dict carries every stored field of a stage, the vectors among them, and from_dict
    gives back an equal stage.  A path's totals are functions of its stages and stay out."""
    pb.random.seed(7)
    x, y = pb.variables(['x', 'y'])
    system = pb.System()
    system.add_variable_group([x, y])
    system.add_functions([(x - 1) ** 2 * (x + 2), x * y - 1])
    result = ZeroDimSolver(system, mptype=mptype).solve(show_progress=False)

    vectors = {'pre_endgame': ['latest_path_point'],
               'endgame': ['latest_path_point', 'singular_values_internal_coords',
                           'singular_values_user_coords']}
    nonempty = set()
    for m in result.paths.metadata:
        for stage_name, names in vectors.items():
            stage = getattr(m, stage_name)
            as_dict = stage.to_dict()
            for name in names:
                assert name in as_dict, (stage_name, name)
                assert len(as_dict[name]) == len(getattr(stage, name))
                if len(as_dict[name]):
                    nonempty.add((stage_name, name))
            assert type(stage).from_dict(as_dict) == stage, (m.path_index, stage_name)
    assert ('endgame', 'latest_path_point') in nonempty
    assert ('endgame', 'singular_values_internal_coords') in nonempty

    whole = result.paths.metadata[0].to_dict()
    assert 'max_precision_used' not in whole and 'latest_path_point' not in whole


def test_the_metadata_is_named_for_paths():
    """b2#540: it describes every path, the ones that reached no solution among them."""
    result = _solve_with_paths_to_infinity('cauchy')
    assert not hasattr(result, 'solution_metadata')
    metadata = result.paths.metadata
    assert len(metadata) == len(result.paths) == len(result.paths.endpoints)
    assert type(metadata[0]).__name__ == 'ZeroDimMetaDataDoublePrec'


def test_a_paths_index_is_its_endpoints_position_among_the_endpoints():
    result = _solve_with_paths_to_infinity('cauchy')
    for k, m in enumerate(result.paths.metadata):
        assert m.path_index == k
        assert result.paths[k].metadata.path_index == k
        assert result.paths[k].index == k


def test_two_runs_of_one_solve_have_equal_metadata_whatever_time_they_took():
    """A wall-clock time is not a fact about what was computed: == leaves the times out, as the C++
    structs' does, and compares everything else, the fields that are read-only in Python included."""
    first, again = _solve_with_paths_to_infinity('powerseries'), _solve_with_paths_to_infinity('powerseries')
    for a, b in zip(first.paths, again.paths):
        assert a.metadata == b.metadata
        assert not (a.metadata != b.metadata)
        assert a.metadata.pre_endgame == b.metadata.pre_endgame
        assert a.metadata.endgame == b.metadata.endgame

    import copy
    whole = first.paths[0].metadata
    stage = copy.copy(whole.pre_endgame)            # a copy: the attribute is the stage inside the whole
    stage.time_seconds += 1.0                       # another time, the same track
    assert stage == whole.pre_endgame
    stage.num_successful_steps += 1                 # another track
    assert stage != whole.pre_endgame
    assert first.paths[0].metadata != first.paths[1].metadata      # another path: its index differs
    assert (whole == 3) is False and (whole != 3) is True


def test_the_totals_of_a_path_are_those_of_its_two_tracks():
    result = _solve_with_paths_to_infinity('cauchy')
    for m in result.paths.metadata:
        assert m.num_successful_steps == m.pre_endgame.num_successful_steps + m.endgame.num_successful_steps
        assert m.num_failed_steps == m.pre_endgame.num_failed_steps + m.endgame.num_failed_steps
        assert m.max_precision_used == max(m.pre_endgame.max_precision_used, m.endgame.max_precision_used)
        assert m.precision_changed == (m.pre_endgame.precision_changed or m.endgame.precision_changed)


def test_the_dataframe_has_the_columns_the_list_names():
    pd = pytest.importorskip('pandas')
    result = _solve_with_paths_to_infinity('cauchy')
    frame = result.to_dataframe(omit_infinite=False, merge_multiplicities=False)
    assert isinstance(frame, pd.DataFrame)
    assert tuple(frame.columns) == DATAFRAME_COLUMNS
    assert str(frame.cycle_number.dtype) == 'Int64'    # whole numbers, with none as <NA>
    succeeded = frame.endgame_success_code == pb.SuccessCode.Success
    assert (~succeeded).any() and succeeded.any()
    assert frame.cycle_number[~succeeded].isna().all()
    assert (frame.cycle_number[succeeded] >= 1).all()


def _same(a, b):
    """Whether two cells hold the same value: equal, both NaN, or equal arrays or lists of arrays."""
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(np.asarray(a), np.asarray(b))
    if a is None or b is None:
        return a is None and b is None
    if a == b:
        return True
    try:
        return bool(np.isnan(a) and np.isnan(b))
    except TypeError:
        return False


def test_each_column_holds_what_its_name_says():
    """Read each column against the place in the metadata it names, written out here and not
    taken from the table the library uses, so that a column read from the wrong place is caught.
    A fact the metadata keeps for each stage is the whole path's in the table."""
    pd = pytest.importorskip('pandas')
    result = _solve_with_paths_to_infinity('cauchy')
    frame = result.to_dataframe(omit_infinite=False, merge_multiplicities=False)
    assert len(frame) == len(result.paths)
    for (_, row), m in zip(frame.iterrows(), result.paths.metadata):
        ended_it = m.endgame if m.pre_endgame.success_code == pb.SuccessCode.Success else m.pre_endgame
        expected = {
            'path_index': m.path_index,
            'is_finite': m.endpoint.is_finite,
            'is_real': m.endpoint.is_real,
            'is_singular': m.solution.is_singular,
            'is_nonsolution': m.endpoint.is_nonsolution,
            'crossing_detected': m.midpath.crossing_detected,
            'crossing_unresolved': m.midpath.crossing_unresolved,
            'num_times_tracked_again': m.midpath.num_times_tracked_again,
            'multiplicity': m.solution.multiplicity,
            'is_solution_representative': m.solution.is_solution_representative,
            'condition_number_internal_coords': m.endgame.condition_number_internal_coords,
            'singular_values_internal_coords': m.endgame.singular_values_internal_coords,
            'condition_number_user_coords': m.endgame.condition_number_user_coords,
            'singular_values_user_coords': m.endgame.singular_values_user_coords,
            'function_residual': m.endgame.function_residual,
            'newton_residual': m.endgame.newton_residual,
            'accuracy_estimate_internal_coords': m.endgame.accuracy_estimate_internal_coords,
            'accuracy_estimate_user_coords': m.endgame.accuracy_estimate_user_coords,
            'precision_digits': m.endgame.precision_digits,
            'accuracy_digits': m.endgame.accuracy_digits,
            'endgame_success_code': m.endgame.success_code,
            'pre_endgame_success_code': m.pre_endgame.success_code,
            'latest_time_used': ended_it.latest_time_used,
            'precision_changed': m.pre_endgame.precision_changed or m.endgame.precision_changed,
            'max_precision_used': max(m.pre_endgame.max_precision_used, m.endgame.max_precision_used),
            'path_time_seconds': m.time_seconds,
            'num_successful_steps': m.pre_endgame.num_successful_steps + m.endgame.num_successful_steps,
            'num_failed_steps': m.pre_endgame.num_failed_steps + m.endgame.num_failed_steps,
            'latest_path_point': ended_it.latest_path_point,
            'wall_clock_limit_seconds': m.pre_endgame.wall_clock_limit_seconds,
            'error_message': m.error_message,
        }
        for column, value in expected.items():
            assert _same(row[column], value), (m.path_index, column)
        cycle = row['cycle_number']     # a nullable integer column holds pandas' NA for none
        assert (cycle is pd.NA and m.endgame.cycle_number is None) or cycle == m.endgame.cycle_number
        assert row['time_of_first_prec_increase'] == m.time_of_first_prec_increase
        assert row['system'] is not None
