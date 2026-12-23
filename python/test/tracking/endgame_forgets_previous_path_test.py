"""An endgame run starts clean: nothing of the previous path is left to be read as this one's."""

import numpy as np
import pytest

import bertini as pb


@pytest.mark.parametrize('endgame_type', [pb.endgame.AMPPowerSeriesEndgame, pb.endgame.AMPCauchyEndgame])
def test_a_failed_run_does_not_report_the_previous_paths_answer(endgame_type):
    # (x - 1)(1 + t x): one path stays at 1, the other is -1/t and goes to infinity
    x, t = pb.Variable('x'), pb.Variable('t')
    homotopy = pb.System()
    homotopy.add_variable_group(pb.VariableGroup([x]))
    homotopy.add_function((x - 1) * (1 + t * x))
    homotopy.add_path_variable(t)

    C = pb.complex_mp
    tracker = pb.AMPTracker(homotopy)   # held: an endgame does not keep its tracker alive
    endgame = endgame_type(tracker, C('0.1'))

    assert endgame.run(np.array([C(1)])) == pb.SuccessCode.Success
    assert abs(complex(endgame.final_approximation()[0]) - 1) < 1e-10

    assert endgame.run(np.array([C(-10)])) != pb.SuccessCode.Success
    left = endgame.final_approximation()
    assert len(left) == 0 or abs(complex(left[0]) - 1) > 1
