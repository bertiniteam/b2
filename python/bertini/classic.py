# This file is part of Bertini 2.
#
# python/bertini/classic.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/classic.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/classic.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Bertini 1's classic input files, written from a system and a solver.

A classic file has two sections: ``CONFIG``, the settings, and ``INPUT``, the system.  The two come
from different places, and each writes its own (#613):

    text = system.to_classic_input()                     # the system: the body of INPUT
    config = solver.to_classic_config()                  # the solver's settings: the body of CONFIG
    file = bertini.classic.input_file(system, solver)    # a whole file

The settings are written from the configs the solver holds, so the file describes the solve the
solver would run, and the ``bertini2`` command or Bertini 1 can run it (each with its own random
start system).  The classic settings parsers read every setting written back to its value; a
rational setting with no finite decimal, such as 1/3, is written to 40 significant digits with a
comment giving the exact value, since a classic setting is a decimal.
"""

__all__ = ['input_file']


def input_file(system, solver=None):
    """A whole Bertini 1 classic input file: ``CONFIG ... END;`` then ``INPUT ... END;``.

    Parameters
    ----------
    system : bertini.System
        The system to solve, as you built it: it is written in user coordinates (see
        ``System.to_classic_input``).  Pass the system you made the solver from, not the solver's
        homogenized copy.
    solver : a solver, optional
        Whose settings fill the ``CONFIG`` section (``solver.to_classic_config()``).  Without one,
        the section holds only the system's own two settings below, and the solve takes Bertini 1's
        defaults, or the ``bertini2`` command's.

    Returns
    -------
    str
        The text of the file.  Its ``CONFIG`` section ends with the system's coefficient bound and
        degree bound, the two settings that belong to the system rather than to a solver (for a
        system that is not polynomial, the degree bound is left out, with a comment saying why).
    """
    settings = '' if solver is None else solver.to_classic_config()
    return system._classic_input_file(settings)
