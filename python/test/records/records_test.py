# This file is part of Bertini 2.
#
# python/test/records/records_test.py is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any later
# version.
#
# Bertini 2 is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY.
# See the GNU General Public License for more details.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license, as well as COPYING.

"""The casual records surface (arc rung 5): solve / save / load, the Solution type,
and ensure-answered recall.  Correctness of the seam lives in C++
(test_nag_algorithms/zero_dim_records); these pin the Python feel."""

import json
import math
import os

import numpy as np
import pytest

import bertini as pb
from bertini import Variable, VariableGroup, System


def circle_line():
    x, y = Variable('x'), Variable('y')
    s = System()
    s.add_variable_group(VariableGroup([x, y]))
    s.add_function(x**2 + y**2 - 1)
    s.add_function(x - y)
    return s


def solved_from(homotopy, start, seed=None, directory=None):
    """One solve of a HomotopySolver made from `homotopy`, a straight-line homotopy record, from the
    start points `start`, recorded where `directory` says if it does."""
    if seed is not None:
        pb.random.set_random_seed(seed)
    solver = pb.nag_algorithm.HomotopySolver(homotopy)
    if directory is not None:
        solver.record_to(directory)
    return solver.solve(start)


def test_bertini_solve_returns_a_zero_dim_result(tmp_path):
    from bertini.records import ZeroDimResult, Solutions
    r = pb.solve(circle_line(), seed=42, directory=str(tmp_path / 'records'))
    assert isinstance(r, ZeroDimResult)
    # ...with views of its solutions and of its paths
    assert isinstance(r.solutions, Solutions)
    for name in ('real', 'singular', 'nonsingular'):
        assert isinstance(getattr(r.solutions, name), Solutions)
    for name in ('infinite', 'failed', 'nonsolutions'):
        assert isinstance(getattr(r.paths, name), pb.nag_algorithm.Paths)
    # ...and the result itself is not a list of its solutions: what is counted is said
    assert len(r.solutions) == 2
    with pytest.raises(TypeError):
        len(r)


def test_homotopy_solver_also_produces_a_zerodim_result():
    # both solver families give a zero-dimensional answer (isolated points), so both wrap a
    # ZeroDimResult -- the name is about the answer's dimensionality, not the solver.
    from bertini.records import ZeroDimResult
    import bertini.nag_algorithm as nag
    x = Variable('x')
    gen = System(); gen.add_variable_group(VariableGroup([x])); gen.add_function(x * x - 2)
    gsol = pb.ZeroDimSolver(gen)
    gr = gsol.solve()
    assert isinstance(gr, ZeroDimResult)                             # ZeroDimSolver

    tgt = System(); tgt.add_variable_group(VariableGroup([x])); tgt.add_function(x * x - 3)
    H = nag.straight_line_homotopy(tgt, gen, gamma=1)
    hr = nag.HomotopySolver(H).solve(gr.solutions)
    assert isinstance(hr, ZeroDimResult)                             # HomotopySolver too
    assert len(hr.solutions) == 2 and len(hr.solutions.real) == 2    # +-sqrt(3)


def test_homotopy_solver_from_different_starts_is_never_recalled(tmp_path):
    """The same homotopy from DIFFERENT start points is a different solve: recording the first
    must not answer the second with the first's endpoints, and the same start points still
    recall.  H(x, t) = x^2 - (9 - 5t) carries +2 to +3 and -2 to -3."""
    import bertini.nag_algorithm as nag
    x, t = Variable('x'), Variable('t')
    H = System(); H.add_variable_group(VariableGroup([x])); H.add_function(x * x - (9 - 5 * t))
    H.add_path_variable(t)
    tgt = System(); tgt.add_variable_group(VariableGroup([x])); tgt.add_function(x * x - 9)
    d = str(tmp_path / 'records')

    def from_(value):
        # one seed for every solve, so the start points are all that differs between asks
        pb.random.set_random_seed(11)
        solver = nag.HomotopySolver(H, target=tgt)
        solver.record_to(d)
        result = solver.solve([np.array([pb.multiprec.complex_mp(value)])])
        return complex(result.solutions[0][0]), result.num_paths_recalled, result.run_id

    plus, recalled_plus, run_plus = from_(2)
    minus, recalled_minus, run_minus = from_(-2)
    assert recalled_minus == 0 and run_minus != run_plus
    assert abs(plus - 3) < 1e-8 and abs(minus + 3) < 1e-8

    again, recalled_again, run_again = from_(2)
    assert recalled_again == 1 and run_again == run_plus and abs(again - plus) < 1e-14


def test_zerodim_result_categories_for_a_multiple_root():
    # {x^2, y^2}: one distinct finite solution (0,0), singular (multiplicity 4)
    x, y = Variable('x'), Variable('y')
    s = System(); s.add_variable_group(VariableGroup([x, y]))
    s.add_function(x * x); s.add_function(y * y)
    solutions = pb.ZeroDimSolver(s).solve().solutions
    assert len(solutions) == 1                     # distinct, not the 4 coincident copies
    assert len(solutions.singular) == 1 and len(solutions.nonsingular) == 0
    assert len(solutions) == len(solutions.real)   # (0,0) is real
    assert solutions[0].multiplicity == 4 == len(solutions[0].paths)


def test_solve_records_and_rerun_recalls(tmp_path):
    d = str(tmp_path / 'records')
    first = pb.solve(circle_line(), seed=42, directory=d)
    assert len(first.solutions) == 2
    assert first.num_paths_recalled == 0
    assert first.run_id

    again = pb.solve(circle_line(), seed=42, directory=d)
    assert again.num_paths_recalled == 2          # ensure-answered: nothing recomputed
    assert again.run_id == first.run_id
    for a, b in zip(first.solutions, again.solutions):
        assert all(abs(complex(u) - complex(v)) < 1e-12 for u, v in zip(a, b))


def test_bare_solver_solve_returns_a_zero_dim_result(tmp_path):
    # the bare solver records ITSELF, so solve() hands back the same records-aware ZeroDimResult
    # bertini.solve returns -- no dependence on the records-layer convenience.
    from bertini.records import ZeroDimResult
    d = str(tmp_path / 'records')
    solver = pb.ZeroDimSolver(circle_line())
    solver.record_to(d)
    result = solver.solve()
    assert isinstance(result, ZeroDimResult)
    assert len(result.solutions) == 2
    assert result.run_id                         # it recorded on its own
    assert result.directory == d
    assert result.num_paths_recalled == 0
    assert not hasattr(result, 'solver')         # a result does not hold the solver that made it


def test_the_solver_holds_no_result_after_solve_returns(tmp_path):
    # the result is what solve() returned; the solver has none to give again
    d = str(tmp_path / 'records')
    solver = pb.ZeroDimSolver(circle_line())
    solver.record_to(d)
    result = solver.solve()
    assert not hasattr(solver, 'result')
    assert not hasattr(pb.ZeroDimResult, 'from_solver')
    assert result.run_id and len(result.solutions) == 2


def test_bare_solver_result_recalls_like_bertini_solve(tmp_path):
    # the bare solver's own recall shows up in its result's num_paths_recalled
    d = str(tmp_path / 'records')
    pb.random.set_random_seed(7)
    first = pb.ZeroDimSolver(circle_line())
    first.record_to(d)
    r1 = first.solve()
    assert r1.num_paths_recalled == 0

    pb.random.set_random_seed(7)
    second = pb.ZeroDimSolver(circle_line())
    second.record_to(d)
    r2 = second.solve()
    assert r2.run_id == r1.run_id                # same ask -> same run, recalled
    assert r2.num_paths_recalled == 2


def test_solutions_are_points_that_remember(tmp_path):
    r = pb.solve(circle_line(), seed=42, directory=str(tmp_path / 'records'))
    s = r.solutions[0]
    assert isinstance(s, pb.Solution)
    assert s.provenance == {'run': r.run_id, 'index': s.provenance['index']}
    # behaves like the array you expect
    assert abs(complex(s[0])) == pytest.approx(2 ** -0.5, abs=1e-8)
    # a derived point is a NEW point: provenance honestly absent
    doubled = 2 * s
    assert doubled.provenance is None


def test_save_and_load_round_trip(tmp_path):
    d = str(tmp_path / 'records')
    r = pb.solve(circle_line(), seed=42, directory=d)

    pb.save('my favorites', r, directory=d)
    pb.save('notes', {'count': 2, 'nice': True}, directory=d)

    everything = pb.load(directory=d)
    assert 'my favorites' in everything and 'notes' in everything
    assert 'solutions [run %s]' % r.run_id in everything   # solve auto-declares

    favorites = pb.load('my favorites', directory=d)
    assert len(favorites['points']) == 2
    pt = favorites['points'][0]
    assert pt['status'] == 'success'
    # endpoints are recorded in INTERNAL coordinates (homogenized: x, y + hom var),
    # the representation restart needs; user-coordinate rendering is a noted follow-up
    assert {'x', 'y'} <= set(pt['coordinates'])
    assert pb.load('notes', directory=d)['value'] == {'count': 2, 'nice': True}


def _run_headers(d):
    """All run-header records in a directory, oldest first."""
    headers = []
    for journal in sorted((d / 'history').glob('*.jsonl')):
        for line in journal.read_text().splitlines():
            if line.strip():
                rec = json.loads(line)
                if rec.get('kind') == 'run':
                    headers.append(rec)
    return headers


def test_seedless_solve_records_a_self_sufficient_seed(tmp_path):
    """A seedless mid-session solve must not depend on the session's earlier draw
    history: the seed it records is an EFFECTIVE seed captured from the stream at
    solve start, and replaying it standalone reproduces the identical run."""
    pb.random.set_random_seed(1001)
    pb.solve(circle_line(), directory=str(tmp_path / 'warmup'))   # draw history happens

    mid = pb.solve(circle_line(), directory=str(tmp_path / 'mid'))
    (header,) = _run_headers(tmp_path / 'mid')
    recorded_seed = header['ask']['seed']
    assert recorded_seed != 1001   # the session master would under-determine this run

    # a FRESH context: the recorded seed alone rebuilds the identical homotopy => the
    # identical ask => the identical run id (a separate directory, so this is a
    # recomputation, not a recall)
    replay = pb.solve(circle_line(), seed=recorded_seed, directory=str(tmp_path / 'replay'))
    assert replay.run_id == mid.run_id
    (replay_header,) = _run_headers(tmp_path / 'replay')
    assert replay_header['ask']['homotopy'] == header['ask']['homotopy']


def test_consecutive_seedless_solves_of_one_system_are_one_run(tmp_path):
    """Two seedless solves of the same system under one master seed are the same ask, so the
    same run: the second is recalled (ADR-0130).  Another master seed gives another run."""
    pb.random.set_random_seed(2002)
    d = str(tmp_path / 'records')
    first = pb.solve(circle_line(), directory=d)
    second = pb.solve(circle_line(), directory=d)
    assert second.run_id == first.run_id
    assert second.num_paths_recalled == second.num_paths
    seeds = [h['ask']['seed'] for h in _run_headers(tmp_path / 'records')]
    assert len(seeds) == 1

    pb.random.set_random_seed(2003)
    independent = pb.solve(circle_line(), directory=d)
    assert independent.run_id != first.run_id
    assert independent.num_paths_recalled == 0


def test_killed_seedless_session_reruns_skip_ahead(tmp_path):
    """The resume story for a seedless multi-solve script: each solve's seed comes from the
    master and what it is asked, so rerunning the SAME script (same master) re-derives the
    same seeds -- everything already answered recalls, and work picks up exactly where the
    kill landed."""
    d = str(tmp_path / 'records')

    # session 1: the script means to solve three members, but dies after two
    pb.random.set_random_seed(3003)
    pb.solve(circle_line_r(2), directory=d)
    pb.solve(circle_line_r(3), directory=d)
    # -- kill --

    # session 2: rerun the whole script verbatim; the first two recall in full,
    # only the third is computed
    pb.random.set_random_seed(3003)
    r1 = pb.solve(circle_line_r(2), directory=d)
    r2 = pb.solve(circle_line_r(3), directory=d)
    r3 = pb.solve(circle_line_r(5), directory=d)
    assert r1.num_paths_recalled == 2 and r2.num_paths_recalled == 2
    assert r3.num_paths_recalled == 0


def test_tracked_homotopy_is_archived_and_self_verifies(tmp_path):
    """The homotopy a caller built and solved is archived beside the target -- for a user-built
    (chained) homotopy the archived encoding is the ONLY complete record of it.  The homotopy a
    plain solve built from its seed is not: it is built again from the target and the seed."""
    import hashlib
    from bertini.nag_algorithm import straight_line_homotopy

    d = tmp_path / 'records'
    prior = pb.solve(circle_line_r(2), seed=42, directory=str(d))
    target = circle_line_r(3)
    solved_from(straight_line_homotopy(target, circle_line_r(2), gamma='random'), prior, directory=str(d))

    plain, given = [h for h in _run_headers(d) if 'start_system' in h], [h for h in _run_headers(d) if 'start_system' not in h]
    assert len(plain) == 1 and len(given) == 1
    assert not pb.records._directory(d).has_definition(plain[0]['ask']['homotopy'])
    for header in given:
        for key in ('target', 'homotopy'):
            digest = header['ask'][key]
            shard = d / 'definitions' / 'systems' / digest[:2]
            (path,) = shard.glob('*-%s.json' % digest)
            stored = json.loads(path.read_text())
            encoding = stored['encoding']
            assert hashlib.sha256(encoding.encode()).hexdigest() == digest
        # the tracked homotopy is a different system from the target, and has the
        # path variable the target lacks
        assert header['ask']['homotopy'] != header['ask']['target']


def test_seeded_session_of_bare_solves_replays_exactly(ambient_records):
    """The eigenvalue-tutorial regression, distilled: seed up top, build-and-solve a
    sequence of systems (same formulations twice), rerun the whole script -- the
    records must gain NOTHING but recall narrations.  Requires both fixes it found:
    a solve leaves the session as it found it (precision + RNG restored, so recall
    and compute perturb identically), and the ask's target is the USER's pristine
    system (never the per-solve-patched preparation)."""
    d = ambient_records

    def script():
        pb.random.set_random_seed(9099)   # seeded up top: the whole run is seeded
        for build in (circle_line, lambda: circle_line_r(3), circle_line):
            solver = pb.ZeroDimSolver(build(), mptype='adaptive')
            solver.solve()

    script()
    systems = sorted(f.name for f in d.glob('definitions/systems/*/*.json'))
    runs = sorted(f.name for f in d.glob('runs/*/*.jsonl'))
    # the 2 distinct user targets and nothing the seed makes again; the third solve asks what the
    # first asked, so it is that run, recalled: 2 runs, each two files
    assert len(systems) == 2 and len(runs) == 4

    script()                              # the rerun: nothing new but the narration
    assert sorted(f.name for f in d.glob('definitions/systems/*/*.json')) == systems
    assert sorted(f.name for f in d.glob('runs/*/*.jsonl')) == runs
    recalls = [rec for j in d.glob('history/*.jsonl')
               for rec in map(json.loads, j.read_text().splitlines())
               if rec.get('kind') == 'recall']
    assert len(recalls) == 1 + 3 and all(r['num_computed'] == 0 for r in recalls)


def test_recall_events_narrate_reasks(tmp_path):
    """A recalled ask WAS asked: the re-ask leaves one recall line in history (with
    counts), a fresh solve leaves none, and runs() surfaces the tally.  Points are
    never marked -- a point is computed exactly once, ever; 'recalled' is a session
    property, narrated in history."""
    d = str(tmp_path / 'records')
    pb.solve(circle_line(), seed=42, directory=d)

    def recall_lines():
        return [rec for journal in (tmp_path / 'records' / 'history').glob('*.jsonl')
                for rec in map(json.loads, journal.read_text().splitlines())
                if rec.get('kind') == 'recall']

    assert recall_lines() == []                    # fresh: the run header is the story

    again = pb.solve(circle_line(), seed=42, directory=d)
    (event,) = recall_lines()
    assert event['run'] == again.run_id
    assert event['num_recalled'] == 2 and event['num_computed'] == 0
    assert 'when' in event and 'producer' in event

    table = pb.recorded_solves(directory=d)
    assert int(table[table['run'] == again.run_id]['recalls'].iloc[0]) == 1

    pb.solve(circle_line(), seed=42, directory=d)  # third ask: the tally grows
    table = pb.recorded_solves(directory=d)
    assert int(table[table['run'] == again.run_id]['recalls'].iloc[0]) == 2


def test_records_are_plain_json(tmp_path):
    """The no-special-software property, from Python's side: raw json suffices."""
    d = tmp_path / 'records'
    pb.solve(circle_line(), seed=7, directory=str(d))

    assert (d / 'README.txt').exists()

    kinds = []
    for journal in (d / 'history').glob('*.jsonl'):
        for line in journal.read_text().splitlines():
            if line.strip():
                kinds.append(json.loads(line)['kind'])
    # history holds what was asked, when -- never the computed paths themselves
    assert 'run' in kinds and 'result' in kinds
    assert 'track' not in kinds and 'path' not in kinds

    # the run's record is two files in runs/<2 hex>/: the run's file, header line first, and the
    # paths file, the names of the fields first and then a row for each path
    assert not (d / 'results').exists()
    (run_file,) = [p for p in (d / 'runs').glob('*/*.jsonl') if not p.name.endswith('.paths.jsonl')]
    (paths_file,) = (d / 'runs').glob('*/*.paths.jsonl')
    assert paths_file.name == run_file.name[:-len('.jsonl')] + '.paths.jsonl'
    run_kinds = [json.loads(line)['kind'] for line in run_file.read_text().splitlines() if line.strip()]
    assert run_kinds == ['header', 'path_table', 'midpath', 'answers', 'target']
    fields, *rows = [json.loads(line) for line in paths_file.read_text().splitlines() if line.strip()]
    assert fields['kind'] == 'fields' and fields['fields'][:2] == ['path_index', 'status']
    assert len(rows) == 2 and all(len(row) == len(fields['fields']) for row in rows)
    # a run's history line names both files
    (run_line,) = [json.loads(line) for j in (d / 'history').glob('*.jsonl')
                   for line in j.read_text().splitlines() if json.loads(line).get('kind') == 'run']
    assert (d / run_line['run_file']) == run_file and (d / run_line['paths_file']) == paths_file


def test_nameless_save(tmp_path):
    d = str(tmp_path / 'records')
    r = pb.solve(circle_line(), seed=42, directory=d)
    name = pb.save(r, directory=d)               # save(stuff): magic happens
    assert name.startswith('saved ')
    assert len(pb.load(name, directory=d)['points']) == 2


def test_ambient_directory_resolution(tmp_path, monkeypatch):
    assert pb.records_dir() == 'bertini_records'            # where records would go ...
    assert pb.recording() is False                          # ... if anybody asked for them
    monkeypatch.setenv('BERTINI_RECORDS_DIR', str(tmp_path / 'ambient'))
    assert pb.records_dir() == str(tmp_path / 'ambient')
    assert pb.recording() is True


def test_nothing_is_recorded_unless_asked(tmp_path, monkeypatch):
    """Recording is opt-in (ADR-0091): no face of the library writes a file by default."""
    from bertini.nag_algorithm import straight_line_homotopy
    monkeypatch.chdir(tmp_path)
    r = pb.solve(circle_line(), seed=42)
    assert len(r.solutions) == 2 and r.directory is None
    assert pb.ZeroDimSolver(circle_line()).solve().directory is None
    # a chained solve from raw points used to file the points even with recording off
    A, B = circle_line_r(1), circle_line_r(4)
    raw = [np.array([2 ** -0.5 + 0j, 2 ** -0.5 + 0j])]
    for _ in range(2):
        assert len(solved_from(straight_line_homotopy(B, A, gamma='random'), raw, seed=7).solutions) == 1
        pb.recording(False)                                  # and again, explicitly off
    assert list(tmp_path.iterdir()) == []


def test_recording_true_records_into_bertini_records(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    pb.recording(True)
    assert pb.recording() is True
    pb.solve(circle_line(), seed=42)
    assert (tmp_path / 'bertini_records' / 'history').is_dir()
    assert pb.solve(circle_line(), seed=42).num_paths_recalled == 2


def test_switching_off_and_on_keeps_the_directory_the_environment_named(tmp_path, monkeypatch):
    monkeypatch.setenv('BERTINI_RECORDS_DIR', str(tmp_path / 'from_shell'))
    pb.recording(False)
    assert pb.recording() is False
    pb.recording(True)
    assert pb.records_dir() == str(tmp_path / 'from_shell')
    assert os.environ['BERTINI_RECORDS_DIR'] == str(tmp_path / 'from_shell')


def test_records_dir_is_the_ambient_switch_for_bare_solvers(tmp_path):
    """bertini.records_dir(path): the one line that turns recording on for the bare solver
    classes too -- the path is exported to BERTINI_RECORDS_DIR, which the solvers' ambient
    attach reads; recording(False) still wins."""
    d = tmp_path / 'ambient_records'
    pb.records_dir(str(d))                                  # the one line
    assert pb.recording() is True
    assert os.environ['BERTINI_RECORDS_DIR'] == str(d)

    solver = pb.ZeroDimSolver(circle_line(), mptype='adaptive')
    solver.solve()                                          # bare solver, no directory named
    assert (d / 'history').exists()
    assert list((d / 'runs').glob('*/*.paths.jsonl'))       # the paths landed too

    # off holds until recording(True), which picks up the directory set in between
    pb.recording(False)
    pb.records_dir(str(tmp_path / 'elsewhere'))
    assert pb.recording() is False
    assert os.environ['BERTINI_RECORDS_DIR'] == 'none'
    pb.recording(True)
    assert os.environ['BERTINI_RECORDS_DIR'] == str(tmp_path / 'elsewhere')


def test_bare_solvers_record_and_recall_when_recording(ambient_records):
    """With recording on, a bare ZeroDimSolver (and HomotopySolver -- same engine, same
    seam) records to the ambient directory, and an identical rerun recalls."""
    pb.random.set_random_seed(4004)
    solver = pb.ZeroDimSolver(circle_line(), mptype='adaptive')
    solver.solve()
    assert (ambient_records / 'history').exists()
    assert solver.records_path() == str(ambient_records)

    pb.random.set_random_seed(4004)
    again = pb.ZeroDimSolver(circle_line(), mptype='adaptive')
    assert again.solve().num_paths_recalled == 2

    pb.recording(False)
    bare = pb.ZeroDimSolver(circle_line(), mptype='adaptive')
    bare.solve()
    assert bare.records_path() is None


def test_start_points_that_agree_in_double_are_different_asks(tmp_path):
    """Raw start points are identified by their exact text.  They were rounded to double
    first, so a solve from a nearby multiprecision point was answered with the other's
    results."""
    from bertini.nag_algorithm import straight_line_homotopy
    from bertini.multiprec import complex_mp
    d = tmp_path / 'records'
    A, B = circle_line_r(1), circle_line_r(4)
    H = straight_line_homotopy(B, A, gamma='random')
    half = '0.70710678118654752440084436210'     # 1/sqrt(2)
    near = '0.70710678118654752440084430000'     # the same double
    assert float(half) == float(near)
    results = [solved_from(H, [np.array([complex_mp(v), complex_mp(v)], dtype=np.dtype(complex_mp))],
                           seed=7, directory=str(d))
               for v in (half, near)]
    assert results[0].run_id != results[1].run_id
    assert results[1].num_paths_recalled == 0

    # and each run cites its own filed points: the definitions are content-addressed, so two ids
    # are two different texts, each the exact points it was given
    filed = {}
    for journal in (d / 'history').glob('*.jsonl'):
        for line in journal.read_text().splitlines():
            rec = json.loads(line)
            if rec.get('kind') == 'given' and rec.get('role') == 'start_points':
                filed[rec['run']] = rec['source']
    assert set(filed) == {results[0].run_id, results[1].run_id}
    assert filed[results[0].run_id] != filed[results[1].run_id]


def test_an_unrecorded_solve_has_the_run_id_the_same_solve_has_when_recorded(tmp_path):
    """The run id is the digest of the ask, so it does not need a records directory."""
    unrecorded = pb.solve(circle_line(), seed=42)
    recorded = pb.solve(circle_line(), seed=42, directory=str(tmp_path / 'records'))
    assert unrecorded.directory is None and recorded.directory is not None
    assert len(unrecorded.run_id) == 16
    assert unrecorded.run_id == recorded.run_id
    assert repr(unrecorded) == 'ZeroDimResult(2 solutions)'   # only a recorded result shows its run


def test_an_unrecorded_solve_can_still_be_saved(tmp_path):
    d = str(tmp_path / 'records')
    r = pb.solve(circle_line(), seed=42)
    assert r.directory is None
    pb.save('kept', r, directory=d)
    points = pb.load('kept', directory=d)['points']
    assert len(points) == 2 and all(p['provenance'] is None for p in points)
    saved = sorted(float(p['coordinates']['coordinate_0'][0]) for p in points)
    assert saved == pytest.approx(sorted(float(s.real[0]) for s in r.solutions))


def test_the_index_is_written_only_on_request(tmp_path):
    d = tmp_path / 'records'
    r = pb.solve(circle_line(), seed=42, directory=str(d))
    assert not (d / 'INDEX.txt').exists()
    assert pb.records.refresh_index(str(d)) == str(d / 'INDEX.txt')
    assert r.run_id in (d / 'INDEX.txt').read_text()


def test_annotate_renders_beside_the_point(tmp_path):
    """annotate(sol, key, value): margin notes land in the records by the point."""
    d = str(tmp_path / 'records')
    r = pb.solve(circle_line(), seed=42, directory=d)
    sol = r.solutions[0]
    pb.annotate(sol, 'projection', 1.5, directory=d)
    pb.annotate(sol, 'the one i meant', True, directory=d)
    pb.save('picked', r, directory=d)

    entry = pb.load('picked', directory=d)
    by_index = {p['provenance']['index']: p for p in entry['points']}
    notes = by_index[sol.provenance['index']]['annotations']
    assert notes['projection'] == 1.5
    assert notes['the one i meant'] is True
    assert sol.annotations['projection'] == 1.5      # the live object learns it too

    # newest wins per (point, key)
    pb.annotate(sol, 'projection', 2.5, directory=d)
    entry = pb.load('picked', directory=d)
    by_index = {p['provenance']['index']: p for p in entry['points']}
    assert by_index[sol.provenance['index']]['annotations']['projection'] == 2.5


def test_annotate_without_provenance_is_an_error(tmp_path):
    with pytest.raises(ValueError):
        pb.annotate(np.array([1.0, 2.0]), 'key', 'value', directory=str(tmp_path / 'r'))


# --- chains and givens (rung 6) --------------------------------------------------------

def circle_line_r(r2):
    x, y = Variable('x'), Variable('y')
    s = System()
    s.add_variable_group(VariableGroup([x, y]))
    s.add_function(x**2 + y**2 - r2)
    s.add_function(x - y)
    return s


def test_chained_solve_names_its_start_points_in_the_earlier_runs_answers(tmp_path):
    """A HomotopySolver solving from r1's solutions: the run's path table names r1, whose answers hold
    the points, and each path's solution of it; every new track's start is a point_ref into r1 --
    the provenance chain is walkable back to the beginning."""
    from bertini.nag_algorithm import straight_line_homotopy
    d = str(tmp_path / 'records')
    A = circle_line_r(1)
    r1 = pb.solve(A, seed=42, directory=d)

    B = circle_line_r(4)
    r2 = solved_from(straight_line_homotopy(B, A, gamma='random'), r1, seed=42, directory=d)
    assert len(r2.solutions) == 2
    assert {abs(round(complex(s[0]).real, 10)) for s in r2.solutions} == {round(2 ** 0.5, 10)}

    run_file = tmp_path / 'records' / 'runs' / r2.run_id[:2] / (r2.run_id + '.jsonl')
    path_table = next(json.loads(line) for line in run_file.read_text().splitlines()
                      if json.loads(line)['kind'] == 'path_table')
    starts = path_table['start_points_came_from']
    assert starts['kind'] == 'solutions_of_a_run' and starts['run'] == r1.run_id
    assert 'start_points' not in path_table
    t = pb.tracks(run=r2.run_id, directory=d)
    assert set(t['start_kind']) == {'point_ref'} and set(t['start_run']) == {r1.run_id}


def test_chained_solve_recalls_on_rerun(tmp_path):
    """A chained ask is an ask like any other: the identical rerun computes nothing."""
    from bertini.nag_algorithm import straight_line_homotopy
    d = str(tmp_path / 'records')
    A = circle_line_r(1)
    B = circle_line_r(4)

    def chained_from(start):
        # the master seed first: the homotopy draws its gamma when it is made, and bertini.solve
        # given a seed leaves the master seed and the stream as they were
        pb.random.set_random_seed(7)
        return solved_from(straight_line_homotopy(B, A, gamma='random'), start, directory=d)

    r1 = pb.solve(A, seed=42, directory=d)
    first = chained_from(r1)
    assert first.num_paths_recalled == 0

    r1b = pb.solve(A, seed=42, directory=d)      # recalls r1
    assert r1b.num_paths_recalled == 2
    again = chained_from(r1b)
    assert again.run_id == first.run_id
    assert again.num_paths_recalled == 2


def test_raw_start_points_become_a_given(tmp_path):
    """Raw start points (no provenance) are archived as a given: provenance bottoms out
    honestly at data the user supplied."""
    from bertini.nag_algorithm import straight_line_homotopy
    d = str(tmp_path / 'records')
    A = circle_line_r(1)
    B = circle_line_r(4)
    raw = [np.array([2 ** -0.5 + 0j, 2 ** -0.5 + 0j]),
           np.array([-(2 ** -0.5) + 0j, -(2 ** -0.5) + 0j])]
    r = solved_from(straight_line_homotopy(B, A, gamma='random'), raw, seed=7, directory=d)
    assert len(r.solutions) == 2

    givens = []
    for journal in (tmp_path / 'records' / 'history').glob('*.jsonl'):
        for line in journal.read_text().splitlines():
            rec = json.loads(line)
            if rec.get('kind') == 'given':
                givens.append(rec)
    run_file = tmp_path / 'records' / 'runs' / r.run_id[:2] / (r.run_id + '.jsonl')
    starts = next(json.loads(line) for line in run_file.read_text().splitlines()
                  if json.loads(line)['kind'] == 'path_table')['start_points_came_from']
    assert len(givens) == 1 and givens[0]['role'] == 'start_points'
    assert starts == {'kind': 'given_ref', 'given': givens[0]['source']}
    # a reader gives each path its index in the given
    paths = [rec for rec in pb.records._scan_results(d, run=r.run_id) if rec['kind'] == 'path']
    assert sorted(p['start']['index'] for p in paths) == [0, 1]
    assert givens[0]['run'] == r.run_id
    # the given's definition is plain json, coordinates readable without bertini, filed by kind
    # with the FULL digest in the filename and an honest extension
    gid = givens[0]['source']
    found = list((tmp_path / 'records' / 'definitions').rglob('*%s.json' % gid))
    assert len(found) == 1
    body = json.loads(found[0].read_text())
    assert len(body['points']) == 2


def test_depth_4_provenance_walk(tmp_path):
    """Rung 6 acceptance: four chained solves; the final point's provenance walks back
    through three point_refs to a canonical start label -- all the way to the beginning."""
    from bertini.nag_algorithm import straight_line_homotopy
    d = str(tmp_path / 'records')

    radii = [1, 4, 9, 16]
    systems = [circle_line_r(r) for r in radii]
    results = [pb.solve(systems[0], seed=42, directory=d)]
    homotopies = []
    for prior, target in zip(systems, systems[1:]):
        homotopies.append(straight_line_homotopy(target, prior, gamma='random'))
        results.append(solved_from(homotopies[-1], results[-1], seed=42, directory=d))
    assert all(len(r.solutions) == 2 for r in results)

    trail = pb.provenance(results[-1].solutions[0], directory=d)
    runs_walked = [hop['run'] for hop in trail if 'run' in hop]
    assert runs_walked == [r.run_id for r in reversed(results)]   # depth 4
    assert trail[-1]['kind'] == 'start_label'                     # the beginning

    # recorded_solutions reads the records cold (no solver object): chains from ANY run
    cold = pb.recorded_solutions(results[1].run_id, directory=d)
    assert len(cold) == 2
    assert {c.provenance['index'] for c in cold} == {0, 1}
    # each is a solution as the run's answers say it, with its run, its index and its path's key, so a
    # solve from them is the same ask as the solve from results[1]'s own solutions, and recalls it
    assert [c.index for c in cold] == [s.index for s in results[1].solutions]
    resumed = solved_from(homotopies[1], cold, seed=42, directory=d)
    assert resumed.run_id == results[2].run_id
    assert resumed.num_paths_recalled == resumed.num_paths


def test_recording_off_wins_over_a_named_directory(tmp_path):
    """bertini.recording(False): solve runs bare even when told where to record -- nothing
    written, nothing consulted, provenance honestly absent."""
    d = tmp_path / 'records'
    pb.recording(False)
    r = pb.solve(circle_line(), seed=42, directory=str(d))
    assert len(r.solutions) == 2
    assert r.directory is None and r.solutions[0].provenance is None
    assert not d.exists()

    pb.recording(True)
    r2 = pb.solve(circle_line(), seed=42, directory=str(d))
    assert r2.run_id and d.exists()


# --- navigation / visualization tools ---------------------------------------------------

def _small_chain(tmp_path):
    from bertini.nag_algorithm import straight_line_homotopy
    d = str(tmp_path / 'records')
    members = [circle_line_r(r2) for r2 in (1, 4, 9)]
    results = [pb.solve(members[0], seed=42, directory=d)]
    for prev, tgt in zip(members, members[1:]):
        results.append(solved_from(straight_line_homotopy(tgt, prev, gamma='random'),
                                   results[-1], seed=42, directory=d))
    return d, results


def test_recorded_solves_and_tracks_dataframes(tmp_path):
    pytest.importorskip('pandas')
    d, results = _small_chain(tmp_path)

    r = pb.recorded_solves(directory=d)
    assert len(r) == 3
    assert r['is_complete'].all()
    assert set(r['run']) == {res.run_id for res in results}
    # bertini.solve ran under the seed it was given; each later link derived its own seed from what
    # it was asked, so the three seeds differ
    seed_of = dict(zip(r['run'], r['seed']))
    assert (r['num_paths'] == 2).all() and seed_of[results[0].run_id] == 42
    assert len(set(r['seed'])) == 3
    assert r['producer_version'].notna().all()

    t = pb.tracks(directory=d)
    assert len(t) == 6 and (t['status'] == 'success').all()
    assert str(t['cycle_number'].dtype) == 'Int64' and (t['cycle_number'] >= 1).all()
    kinds = t.groupby('run')['start_kind'].agg(set)
    assert kinds[results[0].run_id] == {'start_label'}
    assert kinds[results[1].run_id] == {'point_ref'}

    # coordinates stay OUT of the table unless asked (scale guard)
    assert 'endpoint_user' not in t.columns
    tc = pb.tracks(run=results[0].run_id, directory=d, coordinates=True)
    assert len(tc) == 2 and len(tc['endpoint_user'].iloc[0]) == 2


def test_provenance_graph_and_chain_plot(tmp_path):
    pytest.importorskip('pandas')
    nx = pytest.importorskip('networkx')
    matplotlib = pytest.importorskip('matplotlib')
    matplotlib.use('Agg')
    d, results = _small_chain(tmp_path)

    g = pb.provenance_graph(directory=d)
    # 2 origins + 2 points x 3 runs; each run contributes 2 edges
    assert g.number_of_nodes() == 8 and g.number_of_edges() == 6
    # walk one lineage through the graph: final endpoint reaches an origin
    final = (results[-1].run_id, 0)
    ancestors = nx.ancestors(g, final)
    assert any(len(a) == 3 and a[0] == 'start_label' for a in ancestors)

    ax = pb.plot_chain(directory=d)                        # per-path drawing
    assert ax.figure is not None
    ax2 = pb.plot_chain(directory=d, max_paths_drawn=1)    # aggregation fallback
    assert 'aggregated' in ax2.get_title()
    import matplotlib.pyplot as plt
    plt.close('all')


def test_chained_deficient_target_paths_never_junk_success(tmp_path):
    # Regression pin for the Cauchy pole-blindness junk-success bug (PR #70): on raw
    # affine user homotopies toward deficient targets, the endgame must never report
    # Success at a non-root -- deficient paths truncate as diverging instead.
    from bertini.nag_algorithm import straight_line_homotopy
    from bertini import Variable
    x, y = Variable('x'), Variable('y')
    A = System(); A.add_variable_group(VariableGroup([x, y]))
    A.add_function(x**2 - 1); A.add_function(x * y - 1)
    B = System(); B.add_variable_group(VariableGroup([x, y]))
    B.add_function(x**2 - 1); B.add_function(y * (x + 1) - 1)   # deficient: 1 finite root

    d = str(tmp_path / 'records')
    r1 = pb.solve(A, seed=42, directory=d)
    r2 = solved_from(straight_line_homotopy(B, A, gamma='random'), r1, seed=42, directory=d)
    successful = [m for m in r2.paths.metadata if m.endgame.success_code == pb.SuccessCode.Success]
    assert successful
    for m in successful:
        # a path recorded successful must actually sit on a root
        assert float(m.endgame.function_residual) < 1e-6
    for m in r2.paths.metadata:
        # a path whose endgame failed computed no residual, and says so
        if m.endgame.success_code != pb.SuccessCode.Success:
            assert math.isnan(float(m.endgame.function_residual))


def test_archived_system_reloads_by_digest(tmp_path):
    # the archive stores each system as its canonical encoding; load_system rebuilds it, and
    # the content digest is the proof it is the same object (an interface check -- the
    # reader's coverage of every node and block kind is in the C++ tests)
    d = str(tmp_path / 'records')
    sys = circle_line()
    pb.solve(sys, seed=42, directory=d)

    loaded = pb.records.load_system(sys.content_digest(), d)
    assert loaded.is_same(sys)
    assert loaded.content_digest() == sys.content_digest()
    assert pb.records.load_system(sys.content_digest(), d).is_same(loaded)   # and again

    text = sys.canonical_encoding()
    assert text.startswith('b2sysenc/')
    assert System.from_canonical(text).is_same(sys)

    with pytest.raises(RuntimeError):
        pb.records.load_system('0' * 64, d)                  # nothing filed there
    with pytest.raises(RuntimeError):
        System.from_canonical(text.replace(text.split()[0], 'b2sysenc/999', 1))   # a version this build does not read


# --- tracking a run again from its records alone (#385, #555) ----------------------------

_RETRACK = '''
import json, sys
import bertini as pb
pb.default_precision(47)                       # nothing may lean on this session's state
r = pb.records.retrack(sys.argv[1], directory=sys.argv[2],
                       paths=json.loads(sys.argv[3]))
print(json.dumps([None if p is None else [[repr(c.real), repr(c.imag)] for c in p.tolist()]
                  for p in (path.endpoint_internal_coordinates for path in r.paths)]))
'''


def _retrack_elsewhere(run, directory, paths=None):
    """Retrack in a new process, given only the directory; internal endpoints as exact text."""
    import subprocess
    import sys
    out = subprocess.run([sys.executable, '-c', _RETRACK, run, str(directory), json.dumps(paths)],
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout.splitlines()[-1])


def _exact_endpoints(result):
    return [None if p is None else [[repr(c.real), repr(c.imag)] for c in p.tolist()]
            for p in (path.endpoint_internal_coordinates for path in result.paths)]


def _overdetermined():
    s = circle_line()
    x, y = Variable('x'), Variable('y')
    s.add_function((x - y) * (x + 3 * y - 1))      # squared by a random matrix
    return s


@pytest.mark.parametrize('build', [circle_line, _overdetermined])
@pytest.mark.parametrize('mptype', ['adaptive', 'double', 'multiple'])
@pytest.mark.parametrize('endgame', ['powerseries', 'cauchy'])
def test_a_run_tracks_again_from_its_records_alone(tmp_path, build, mptype, endgame):
    d = tmp_path / 'records'
    solver = pb.ZeroDimSolver(build(), mptype=mptype, endgame=endgame,
                              max_step_size='7/100', path_truncation_threshold=3e4, final_tolerance=1e-9)   # not the defaults
    solver.record_to(str(d))
    result = solver.solve()
    expected = _exact_endpoints(result)

    assert _retrack_elsewhere(result.run_id, d) == expected
    last = len(expected) - 1
    only_last = _retrack_elsewhere(result.run_id, d, paths=[last])
    assert only_last[last] == expected[last]
    assert only_last[:last] == [None] * last


def _homotopy_from_2():
    """x^2 - 4 at t=1 to x^2 - 1 at t=0."""
    x, t = Variable('x'), Variable('t')
    target = System(); target.add_variable_group([x]); target.add_function(x**2 - 1)
    homotopy = System(); homotopy.add_variable_group([x]); homotopy.add_path_variable(t)
    homotopy.add_function((x**2 - 1) * (1 - t) + (x**2 - 4) * t)
    return pb.HomotopySolver(homotopy, target=target)


def test_a_homotopy_solver_run_records_the_points_it_was_given(tmp_path):
    from bertini.multiprec import complex_mp
    d = tmp_path / 'records'
    start = complex_mp('2.0000000000000000001', '1e-19')
    solver = _homotopy_from_2()
    solver.record_to(str(d))
    result = solver.solve([[start], [complex_mp(-2)]])

    header = next(r for r in pb.records._scan_history(d) if r['kind'] == 'run')
    given = next(r for r in pb.records._scan_history(d) if r['kind'] == 'given')
    assert given['source'] == header['start_points'] and given['run'] == result.run_id
    paths = [r for r in pb.records._scan_results(d, run=result.run_id) if r['kind'] == 'path']
    assert sorted((p['start']['kind'], p['start']['given'], p['start']['index']) for p in paths) \
        == [('given_ref', given['source'], 0), ('given_ref', given['source'], 1)]
    assert _retrack_elsewhere(result.run_id, d) == _exact_endpoints(result)


def test_the_start_points_are_filed_before_any_path_is_tracked(tmp_path):
    """A run that dies while tracking can still be reproduced."""
    d = tmp_path / 'records'
    solver = _homotopy_from_2()
    solver.record_to(str(d))
    seen = []

    class Look(pb.nag_algorithm.observers.CustomObserver):
        def Observe(self, event):
            if isinstance(event, pb.nag_algorithm.observers.PathStarted):
                seen.append([r.get('start_points') for r in pb.records._scan_history(d)
                             if r['kind'] == 'run'])
    look = Look()
    solver.add_observer(look)
    solver.solve([[2], [-2]], show_progress=False)
    assert len(seen) == 2
    filed, = seen[0]
    assert pb.records._directory(d).has_definition(filed)


def test_retrack_leaves_the_session_and_the_directory_alone(ambient_records):
    r = pb.solve(circle_line(), seed=42)
    before = sorted((p, p.stat().st_size) for p in ambient_records.rglob('*') if p.is_file())
    state = pb.random.get_random_state()
    again = pb.records.retrack(r)
    assert len(again.solutions) == 2 and again.num_paths_recalled == 0 and again.directory is None
    assert pb.random.get_random_state() == state
    assert pb.recording() is True
    assert sorted((p, p.stat().st_size) for p in ambient_records.rglob('*') if p.is_file()) == before


def test_retrack_says_what_is_missing(tmp_path):
    d = tmp_path / 'records'
    r = pb.solve(circle_line(), seed=42, directory=str(d))
    with pytest.raises(KeyError):
        pb.records.retrack('0123456789abcdef', directory=d)
    with pytest.raises(FileNotFoundError):
        pb.records.retrack(r.run_id, directory=tmp_path / 'nowhere')
    with pytest.raises((IndexError, RuntimeError)):
        pb.records.retrack(r, paths=[99])
    for journal in (d / 'history').glob('*.jsonl'):          # as an earlier version wrote it
        journal.write_text(journal.read_text().replace('"start_system"', '"unknown"'))
    with pytest.raises(ValueError, match='before start points were kept'):
        pb.records.retrack(r)


def _files_under(folder):
    """The files under a folder of a records directory, and none when it is not there."""
    return [p for p in folder.rglob('*') if p.is_file()] if folder.is_dir() else []


def test_a_plain_solve_files_its_system_once_and_nothing_the_seed_makes_again(tmp_path):
    """Ten solves of one system under ten master seeds: ten runs, one system filed, no homotopy,
    no tracked target and no start points.  The run's header and path table say the start system."""
    d = tmp_path / 'records'
    runs = set()
    for master_seed in range(1, 11):
        pb.random.set_random_seed(master_seed)
        runs.add(pb.solve(circle_line(), directory=str(d), show_progress=False).run_id)
    assert len(runs) == 10
    assert len(_files_under(d / 'definitions' / 'systems')) == 1
    assert _files_under(d / 'definitions' / 'start_points') == []
    for header in _run_headers(d):
        assert header['start_system'] == 'total_degree_binomial' == header['ask']['start_system']
        assert 'tracked_target' not in header and 'start_points' not in header
        lines = pb.records._jsonl(pb.records._run_file(d, header['run']))
        assert 'tracked_target' not in lines[0] and lines[0]['start_system'] == 'total_degree_binomial'
        table = next(line for line in lines if line['kind'] == 'path_table')
        assert table['start_points_came_from'] == {'kind': 'start_system'}


def test_a_solve_given_a_seed_leaves_the_random_state_as_it_found_it(tmp_path):
    pb.random.set_random_seed(5)
    pb.random.random_real()
    state = pb.random.get_random_state()
    first = pb.solve(circle_line(), seed=77, show_progress=False)
    assert pb.random.get_random_state() == state
    assert pb.solve(circle_line(), seed=77, show_progress=False).run_id == first.run_id


def test_the_readers_take_a_plain_solves_endpoints_to_the_users_coordinates(tmp_path):
    """With no tracked target filed, the readers dehomogenize with the target's own variable
    structure, as the solve did."""
    d = tmp_path / 'records'
    result = pb.solve(circle_line(), seed=42, directory=str(d), show_progress=False)
    every_path = pb.records.recorded_endpoints(result.run_id, directory=d, status=None)
    assert len(every_path) == len(result.paths)
    for point, path in zip(every_path, result.paths):
        assert np.allclose(np.asarray(point, dtype=complex), np.asarray(path.endpoint, dtype=complex), rtol=0, atol=1e-12)
    tracks = pb.records.tracks(result.run_id, directory=d, coordinates=True)
    assert len(tracks) == len(result.paths)


@pytest.mark.parametrize('startsystem', ['binomial', 'linearproduct', 'mhom'])
@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_a_plain_run_tracks_again_bit_for_bit_for_each_kind_of_start_system(tmp_path, startsystem, mptype):
    d = tmp_path / 'records'
    pb.random.set_random_seed(20270101)
    solver = pb.ZeroDimSolver(circle_line(), mptype=mptype, startsystem=startsystem)
    solver.record_to(str(d))
    result = solver.solve(show_progress=False)
    header, = _run_headers(d)
    assert header['ask']['start_system'] == {'binomial': 'total_degree_binomial', 'linearproduct': 'total_degree_linear_product',
                                             'mhom': 'mhomogeneous'}[startsystem]
    pb.random.set_random_seed(1)                               # the master seed has nothing to do with it
    again = pb.records.retrack(result.run_id, directory=d)
    assert _exact_endpoints(again) == _exact_endpoints(result)
    assert [p.metadata.pre_endgame.num_successful_steps for p in again.paths] \
        == [p.metadata.pre_endgame.num_successful_steps for p in result.paths]


def test_retrack_refuses_a_plain_run_whose_records_were_changed(tmp_path):
    """A filed target that does not reproduce its digest is refused when it is loaded; a seed
    changed in the history builds a homotopy other than the one the ask names, which is refused
    in a sentence."""
    d = tmp_path / 'records'
    result = pb.solve(circle_line(), seed=42, directory=str(d), show_progress=False)

    journals = list((d / 'history').glob('*.jsonl'))
    texts = [journal.read_text() for journal in journals]
    for journal, text in zip(journals, texts):
        journal.write_text(text.replace('"seed":42', '"seed":43'))
    with pytest.raises(RuntimeError, match='builds again'):
        pb.records.retrack(result.run_id, directory=d)
    for journal, text in zip(journals, texts):
        journal.write_text(text)

    # the file of the target holds another system
    target_file, = _files_under(d / 'definitions' / 'systems')
    pb.solve(circle_line_r(2), seed=42, directory=str(tmp_path / 'another'), show_progress=False)
    another, = _files_under(tmp_path / 'another' / 'definitions' / 'systems')
    target_file.write_text(another.read_text())
    with pytest.raises(RuntimeError):
        pb.records.retrack(result.run_id, directory=d)


def _samples_heard(result, paths):
    """What each of the paths' sample collectors heard, as exact text."""
    return {index: ([[repr(complex(c)) for c in sample] for sample in result.paths[index].observers.samples.path_samples()],
                    [repr(complex(t)) for t in result.paths[index].observers.samples.path_times()])
            for index in paths}


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_retrack_gives_chosen_paths_of_a_plain_run_their_samples_again(tmp_path, mptype):
    d = tmp_path / 'records'
    pb.random.set_random_seed(20270102)
    solver = pb.ZeroDimSolver(circle_line(), mptype=mptype)
    solver.record_to(str(d))
    solver.observe_paths(solver.observer_types.SampleSequenceCollector, name='samples')
    result = solver.solve(show_progress=False)
    chosen = [1]
    again = pb.records.retrack(result.run_id, directory=d, paths=chosen,
                               observe_paths={'samples': 'SampleSequenceCollector'})
    heard = _samples_heard(result, chosen)
    assert heard[1][0]                                         # the endgame sampled
    assert _samples_heard(again, chosen) == heard


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_retrack_gives_chosen_paths_of_a_parameter_homotopy_run_their_samples_again(tmp_path, mptype):
    s = Variable('s')
    x, y = Variable('x'), Variable('y')
    family = System()
    family.add_variable_group(VariableGroup([x, y]))
    family.add_parameter(s)
    family.add_functions([x**2 + y**2 - s, x - y])
    d = tmp_path / 'records'
    pb.random.set_random_seed(20270103)
    generic = pb.solve(family.specialize(s=2), seed=7, show_progress=False)
    solver = pb.HomotopySolver(pb.parameter_homotopy(family, gamma='random'), mptype=mptype)
    solver.record_to(str(d))
    solver.observe_paths(solver.observer_types.SampleSequenceCollector, name='samples')
    result = solver.solve(generic, target_parameters={s: 5}, show_progress=False)
    chosen = [0]
    again = pb.records.retrack(result.run_id, directory=d, paths=chosen,
                               observe_paths={'samples': solver.observer_types.SampleSequenceCollector})
    heard = _samples_heard(result, chosen)
    assert heard[0][0]
    assert _samples_heard(again, chosen) == heard


# --- refinements are recorded too (#503) --------------------------------------------------

def test_a_refinement_is_recorded_and_belongs_to_the_chain(ambient_records):
    sys = circle_line()
    solved = pb.solve(sys, seed=42)
    # a solution comes back at the precision of its endpoint (#656), double here; refinement works
    # at the precision of the point it is given, so give it the digits 1e-25 needs
    start = pb.at_precision(solved.solutions[0], 30)
    r = pb.newton_refine(sys, start, tolerance=1e-25)
    assert r.run_id and r.point.provenance == {'run': r.run_id, 'index': 0}

    (rec,) = [x for x in pb.records._scan_results(run=r.run_id) if x['kind'] == 'refine']
    assert [float(s) for s in rec['step_norms']] == r.step_norms
    assert rec['success_code'] == 'Success' and rec['precision_digits'] == r.precision
    header = next(x for x in pb.records._scan_history() if x.get('run') == r.run_id)
    assert header['op'] == 'refine' and 'seed' not in header['ask']
    assert header['ask']['method'] == 'newton'
    assert pb.records.load_system(header['ask']['system']).is_same(sys)

    # the walk back passes through the refinement to the solve, and to its start system
    hops = pb.provenance(r.point)
    assert [h.get('run') for h in hops[:2]] == [r.run_id, solved.run_id]
    assert hops[-1]['kind'] == 'start_label'
    (cold,) = pb.recorded_endpoints(r.run_id)
    assert (np.asarray(cold) == np.asarray(r.point)).all()

    # the same question is one run, and says nothing twice
    before = sum(1 for x in pb.records._scan_history())
    assert pb.newton_refine(sys, start, tolerance=1e-25).run_id == r.run_id
    assert sum(1 for x in pb.records._scan_history()) == before
    assert pb.newton_refine(sys, start, tolerance=1e-24).run_id != r.run_id
    with pytest.raises(ValueError, match='refinement'):
        pb.records.retrack(r.run_id)


def test_a_gauss_newton_refinement_is_recorded_as_one(ambient_records):
    """b2#544: an overdetermined system is refined as it is, and the ask says by which method."""
    x, y = pb.variables(['x', 'y'])
    sys = pb.System()
    sys.add_variable_group([x, y])
    sys.add_functions([x**2 + y**2 - 2, x - y, x * y - 1])     # all through (1, 1)
    r = pb.newton_refine(sys, [1.01, 0.98], tolerance=1e-25)
    assert str(r.code) == 'Success' and r.least_squares
    header = next(x for x in pb.records._scan_history() if x.get('run') == r.run_id)
    assert header['ask']['method'] == 'gauss_newton' and 'seed' not in header['ask']


def test_a_refinement_records_nothing_unless_asked(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    r = pb.newton_refine(circle_line(), [0.7, 0.7], tolerance=1e-25)
    assert r.run_id == '' and r.point.provenance is None
    assert list(tmp_path.iterdir()) == []
    r = pb.newton_refine(circle_line(), [0.7, 0.7], tolerance=1e-25, directory=str(tmp_path / 'd'))
    assert pb.provenance(r.point, directory=tmp_path / 'd')[-1]['kind'] == 'given_ref'


@pytest.mark.parametrize('mptype', ['double', 'adaptive'])
def test_recorded_solutions_and_endpoints_are_the_results_own_read_as_the_records_write_them(tmp_path, mptype):
    """recorded_solutions gives the run's solutions as its answers hold them: the result's own, to
    the last digit, each with its index and its provenance.  recorded_endpoints gives each path's
    endpoint, which a path's row holds in the solver's coordinates, taken to the user's
    coordinates as the solve does: each coordinate of the result's own endpoint, written as the
    records write a number and read back."""
    from bertini.multiprec import complex_mp
    d = str(tmp_path / 'records')
    result = pb.solve(circle_line(), seed=42, directory=d, mptype=mptype)
    solutions = pb.recorded_solutions(result.run_id, directory=d)
    assert len(solutions) == len(result.solutions) == 2
    for point, solution in zip(solutions, result.solutions):
        assert point.index == solution.index and point.provenance == solution.provenance
        assert list(point) == list(solution)

    recorded = pb.recorded_endpoints(result.run_id, directory=d, status=None)
    assert len(recorded) == len(result.paths) == 2

    def as_the_records_write_it(z):
        if mptype == 'double':
            return complex_mp('%.17g' % z.real, '%.17g' % z.imag)
        return complex_mp(repr(z.real), repr(z.imag))

    for point in recorded:
        own = result.paths[point.provenance['index']].endpoint
        assert [as_the_records_write_it(z) for z in own] == list(point)


def test_a_records_directory_of_another_format_is_refused(tmp_path):
    """A b2rec/1 directory is neither read nor written, with a sentence that names the versions that
    read it."""
    d = tmp_path / 'old_records'
    (d / 'results' / 'ab').mkdir(parents=True)
    (d / 'README.txt').write_text('This directory is a structured records directory: the durable, self-contained\n'
                                  'record of numerical algebraic geometry computations (polynomial-system solves by\n'
                                  'homotopy continuation).  Written by bertini2 (record schema b2rec/1; full spec:\n')
    for read in (lambda: pb.tracks(directory=d), lambda: pb.recorded_solves(directory=d), lambda: pb.load(directory=d),
                 lambda: pb.crossing_checks(directory=d), lambda: pb.recorded_endpoints('abcd', directory=d),
                 lambda: pb.recorded_solutions('abcd', directory=d)):
        with pytest.raises(pb.InvalidArgument, match='b2rec/1.*3.x and 4.x'):
            read()
    with pytest.raises(pb.InvalidArgument, match='b2rec/1'):
        pb.solve(circle_line(), seed=42, directory=str(d))
    assert not (d / 'runs').exists()


def test_a_solution_at_another_precision_is_the_same_solution(ambient_records):
    # at_precision copies the point itself: its provenance comes along, in place or copied (#119)
    solved = pb.solve(circle_line(), seed=42)
    point = solved.solutions[0]
    assert point.provenance
    raised = pb.at_precision(point, 50)
    assert type(raised) is type(point) and raised.provenance == point.provenance
    assert pb.precision(raised) == 50
    pb.precision(point, 40)
    assert point.provenance and pb.precision(point) == 40
