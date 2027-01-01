"""Write text archives of Systems in the format before #708 (every holder archived its working
copies), and their values at a point, as fixtures for the test that such archives still load.

Run with a bertini built BEFORE #708.  usage: python make_v0_archives.py OUTDIR
"""
import os
import sys

import bertini

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
bertini.default_precision(30)
bertini.random.set_random_seed(708)

x, y, z = bertini.variables(['x', 'y', 'z'])
vg = bertini.VariableGroup([x, y, z])


def base():
    s = bertini.System()
    s.add_variable_group(vg)
    s.add_functions([x * y - z, x**2 + y**2 + z**2 - 1, x + y + z - bertini.to_symbolic('1/2')])
    return s


systems = {}
# a linear-forms block whose constant terms are subnormal as doubles, one positive, one negative
systems['linear_forms_subnormal'] = bertini.Slice.from_coefficients(
    [[1, -1, -5, '6.9e-312'], [2, '1/3', 1, '-4.2e-315']], vg).as_system()
# a randomization block
systems['randomization'] = bertini.randomize(base(), 2)
# a products-of-linears block
s = base()
s.add_slices_as_products([bertini.Slice.random_complex(vg, 2)])
systems['products_of_linears'] = s
# a patch
s = base()
s.homogenize()
s.auto_patch()
systems['patch'] = s

point3 = [bertini.complex_mp('0.3', '0.2'), bertini.complex_mp('-0.7', '0.1'), bertini.complex_mp('1.1', '-0.4')]
point4 = point3 + [bertini.complex_mp('0.9', '0.05')]

with open(os.path.join(out, 'values.txt'), 'w') as values:
    values.write('# name, then each value of the system at the point (re im), evaluated in double\n')
    values.write('# point: 0.3+0.2i, -0.7+0.1i, 1.1-0.4i, and 0.9+0.05i for the homogenizing variable\n')
    for name, system in systems.items():
        with open(os.path.join(out, name + '.txt'), 'w') as fh:
            fh.write(system.__getstate__())
        point = point4 if system.num_variables() == 4 else point3
        import numpy as np
        v = np.asarray(system.eval(np.array([complex(p) for p in point])))
        values.write(name + ' ' + ' '.join('%r %r' % (complex(c).real, complex(c).imag) for c in v) + '\n')
        print(name, system.num_variables(), len(v))
