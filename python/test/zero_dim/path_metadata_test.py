"""What a path's metadata says, and its list of fields.

- The public ``PATH_METADATA_FIELDS`` names every field the metadata has, so a program that captures
  all of a path's metadata, and ``to_dataframe``, miss none of them (b2#497).
- A path has a cycle number exactly when its endgame succeeded; otherwise it is None, not 0
  (b2#536).
- ``solution_index`` and ``cycle_num`` are retired, and reading either says what to read instead
  (b2#543, b2#536).
"""

import pytest

import bertini as pb
from bertini import ZeroDimSolver
from bertini.nag_algorithm import PATH_METADATA_FIELDS

METADATA_CLASSES = (pb.nag_algorithm.PathMetaDataDoublePrec,
                    pb.nag_algorithm.PathMetaDataMultiPrec)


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
def test_the_field_list_names_every_field_the_metadata_has(cls):
    assert sorted(PATH_METADATA_FIELDS) == sorted(_readable_fields(cls))
    assert len(set(PATH_METADATA_FIELDS)) == len(PATH_METADATA_FIELDS)


def test_the_field_list_is_public():
    assert 'PATH_METADATA_FIELDS' in pb.nag_algorithm.__all__
    assert 'singular_values_internal_coords' in PATH_METADATA_FIELDS


@pytest.mark.parametrize('cls', METADATA_CLASSES)
@pytest.mark.parametrize('retired, successor', [('solution_index', 'path_index'),
                                                ('cycle_num', 'cycle_number')])
def test_a_retired_field_says_what_to_read_instead(cls, retired, successor):
    with pytest.raises(RuntimeError, match=successor):
        getattr(cls(), retired)


def _solve_with_paths_to_infinity(endgame):
    """A double root at (1, 1), a simple one at (-2, -1/2), and three paths to infinity."""
    pb.random.set_random_seed(7)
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
    for m in result.path_metadata():
        if m.endgame_success_code == pb.SuccessCode.Success:
            assert isinstance(m.cycle_number, int) and m.cycle_number >= 1, m.path_index
            with_one += 1
        else:
            assert m.cycle_number is None, m.path_index
            without += 1
    assert with_one > 0 and without > 0


def test_no_cycle_number_survives_json_and_pickling():
    import pickle
    result = _solve_with_paths_to_infinity('cauchy')
    m = next(m for m in result.path_metadata() if m.cycle_number is None)
    assert type(m).from_json(m.to_json()).cycle_number is None
    assert pickle.loads(pickle.dumps(m)).cycle_number is None


def test_the_cycle_number_can_be_set_and_cleared():
    m = pb.nag_algorithm.PathMetaDataDoublePrec()
    assert m.cycle_number is None
    m.cycle_number = 3
    assert m.cycle_number == 3
    m.cycle_number = None
    assert m.cycle_number is None


def test_the_metadata_is_named_for_paths():
    """b2#540: it describes every path, the ones that reached no solution among them."""
    result = _solve_with_paths_to_infinity('cauchy')
    assert not hasattr(result, 'solution_metadata')
    metadata = result.path_metadata()
    assert len(metadata) == len(result.paths) == len(result.all_solutions())
    assert type(metadata[0]).__name__ == 'PathMetaDataDoublePrec'


def test_a_paths_index_is_its_endpoints_position_among_all_solutions():
    result = _solve_with_paths_to_infinity('cauchy')
    for k, m in enumerate(result.path_metadata()):
        assert m.path_index == k
        assert result.paths[k].metadata.path_index == k
        assert result.paths[k].index == k


def test_a_path_record_from_before_5_0_reads_its_cycle_number_the_same_way():
    from bertini.records import _recorded_cycle_number
    assert _recorded_cycle_number({'cycle_number': 3}) == 3
    assert _recorded_cycle_number({'cycle_number': None}) is None
    assert _recorded_cycle_number({'cycle_num': 2}) == 2       # written before 5.0
    assert _recorded_cycle_number({'cycle_num': 0}) is None    # its 0 meant none


def test_the_dataframe_has_a_column_for_every_field():
    pd = pytest.importorskip('pandas')
    result = _solve_with_paths_to_infinity('cauchy')
    frame = result.to_dataframe(omit_infinite=False, merge_multiplicities=False)
    assert isinstance(frame, pd.DataFrame)
    for name in PATH_METADATA_FIELDS:
        assert name in frame.columns, name
    assert str(frame.cycle_number.dtype) == 'Int64'    # whole numbers, with none as <NA>
    succeeded = frame.endgame_success_code == pb.SuccessCode.Success
    assert (~succeeded).any() and succeeded.any()
    assert frame.cycle_number[~succeeded].isna().all()
    assert (frame.cycle_number[succeeded] >= 1).all()
