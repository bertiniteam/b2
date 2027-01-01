# This file is part of Bertini 2.
#
# python/bertini/_postprocess.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_postprocess.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_postprocess.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Postprocessing a solve's result again: ``postprocess_endgame``.

A zero-dimensional solve ends by postprocessing the endpoints of its endgames: it judges each one
finite or not and real or not, groups the finite ones into solutions, and decides each solution's
multiplicity and whether it is singular, all against the thresholds of its ``post_processing``
config.  None of that tracks a path, so it can be done again, under other thresholds, from the
result alone.
"""

from bertini._pybertini import nag_algorithms as _native


def postprocess_endgame(result, settings=None):
    """A new result whose solutions have been found again, under other thresholds.

    The endpoints of the result's endgames are postprocessed again: each is judged finite or not
    and real or not, the finite ones are grouped into solutions, and each solution's multiplicity
    and whether it is singular are decided anew.  No path is tracked again, so the endpoints, and
    everything the paths computed, are those of ``result``.  ``result`` is left unchanged.

    The thresholds start from the result's own, ``result.post_processing``, the ones its solutions
    were found with, and ``settings`` changes them as a solver's settings change a solver's configs.

    Parameters
    ----------
    result : bertini.ZeroDimResult
        The result of a zero-dimensional solve.
    settings : dict, optional
        The thresholds, in the form a solve's ``settings=`` takes, holding the ``post_processing``
        config alone.  ``{'post_processing': {field: value}}`` changes those fields of the result's
        own thresholds and keeps the others as they were; ``{'post_processing': config}``, where
        ``config`` is a ``PostProcessingConfig``, replaces them all.  ``None`` (the default), or a
        dict without ``post_processing``, keeps the result's own thresholds.

    Returns
    -------
    bertini.ZeroDimResult
        A new result: the same paths and endpoints, with its solutions found again under the
        thresholds, which its ``post_processing`` gives.

    Raises
    ------
    TypeError
        When ``settings`` is not a dict, holds a config other than ``post_processing``, or gives it
        as something other than a config or a dict of fields.
    AttributeError
        When the dict of fields names a field ``PostProcessingConfig`` does not have.

    Examples
    --------
    >>> import bertini
    >>> _ = bertini.random.set_random_seed(2)
    >>> x, y = bertini.variables(['x', 'y'])
    >>> system = bertini.System()
    >>> _ = system.add_variable_group([x, y])
    >>> _ = system.add_functions([(x - 1)**2 * (x + 2), x*y - 1])
    >>> result = bertini.ZeroDimSolver(system, mptype='double').solve(show_progress=False)
    >>> [solution.multiplicity for solution in result.solutions]
    [1, 2]
    >>> result.post_processing.condition_number_threshold
    100000000.0
    >>> stricter = bertini.postprocess_endgame(result, {'post_processing': {'condition_number_threshold': 1}})
    >>> [solution.is_singular for solution in stricter.solutions]
    [True, True]
    >>> stricter.post_processing.condition_number_threshold
    1.0
    """
    thresholds = _post_processing_config_in(result, settings)
    from bertini.records import ZeroDimResult
    postprocessed = _native._postprocess_endgame(result._result, thresholds)
    # The paths, their endpoints and the run they were recorded in are the given result's, so the
    # new result names the same records directory.
    return ZeroDimResult(postprocessed, result.directory)


def _post_processing_config_in(result, settings):
    """The ``PostProcessingConfig`` that ``settings`` makes of ``result``'s own thresholds, or a
    TypeError that says what to give."""
    from bertini.nag_algorithm import PostProcessingConfig
    form = ("settings={'post_processing': {'same_point_tolerance_multiplier': 100}}, or "
            "settings={'post_processing': config} with a PostProcessingConfig")
    if settings is None:
        return result.post_processing
    if not isinstance(settings, dict):
        raise TypeError("settings is a dict of configs, keyed by their names, as a solve's settings= is: "
                        + form + "; got {}".format(type(settings).__name__))
    others = sorted(str(name) for name in settings if name != 'post_processing')
    if others:
        raise TypeError("postprocess_endgame takes only the post_processing config, since it tracks no path "
                        "again; settings also holds {}".format(', '.join(repr(name) for name in others)))
    if 'post_processing' not in settings:
        return result.post_processing
    config = settings['post_processing']
    if isinstance(config, PostProcessingConfig):
        return config
    if isinstance(config, dict):
        return result.post_processing.update(**config)
    raise TypeError("the post_processing config is a PostProcessingConfig or a dict of its fields, not a {}".format(
        type(config).__name__))
