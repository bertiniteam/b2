# Licenses of Bertini 2 and of the software it contains

## Bertini 2

Bertini 2 is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version, with the additional terms under its section 7 in `BERTINI2_ADDITIONAL_GPL_TERMS`.  The license is in `GPL-3.0.txt`.

## Software a wheel of Bertini 2 contains

A wheel of Bertini 2 (`pip install bertini2`) contains the libraries below, compiled from their authors' source without changes, each under its own license; the source code of each is where the table says.  The shared libraries are in the wheel's `bertini2.libs/` (Linux, Windows) or `bertini/.dylibs/` (macOS) folder, beside Bertini 2's own `_pybertini` module and `bertini2` command, which load them; the tools that put them there (auditwheel, delocate, delvewheel) rename the files and set where each looks for the others.  Eigen and mimalloc are compiled into Bertini 2 itself.

| Library | Source | License | Text | Wheels |
|---|---|---|---|---|
| GMP | https://gmplib.org | GNU LGPL v3 or later, or GNU GPL v2 or later | `LGPL-3.0.txt`, `GPL-3.0.txt` | all |
| MPFR | https://www.mpfr.org | GNU LGPL v3 or later | `LGPL-3.0.txt`, `GPL-3.0.txt` | all |
| MPC | https://www.multiprecision.org/mpc/ | GNU LGPL v3 or later | `LGPL-3.0.txt`, `GPL-3.0.txt` | all |
| FLINT | https://flintlib.org | GNU LGPL v3 or later | `LGPL-3.0.txt`, `GPL-3.0.txt` | all |
| Boost, Boost.Python among them | https://www.boost.org | Boost Software License 1.0 | `BSL-1.0.txt` | all |
| Eigen | https://gitlab.com/libeigen/eigen | Mozilla Public License 2.0 | `MPL-2.0.txt` | all, compiled in |
| eigenpy | https://github.com/stack-of-tasks/eigenpy | BSD 2-Clause | `third_party/eigenpy-LICENSE` | all |
| mimalloc | https://github.com/microsoft/mimalloc | MIT | `third_party/mimalloc-LICENSE` | all, compiled in |
| GCC runtime (`libgcc_s_seh`) | https://gcc.gnu.org | GNU GPL v3 with the GCC Runtime Library Exception 3.1 | `GPL-3.0.txt`, `third_party/gcc-COPYING.RUNTIME` | Windows |
| MinGW-w64 winpthreads (`libwinpthread`) | https://www.mingw-w64.org | MIT, and BSD 3-Clause for the parts from Lockless Inc. | `third_party/winpthreads-COPYING` | Windows |
| Microsoft Visual C++ runtime (`msvcp140`) | https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist | Microsoft Software License Terms for the Visual C++ 2015 - 2022 Runtime | `third_party/msvc-runtime-LICENSE.TXT` | Windows |

The GNU LGPL v3 is a set of additional permissions to the GNU GPL v3, so both texts go with the libraries under it.

## Software installed beside Bertini 2

Installing a wheel also installs these Python packages, each a package of its own with its own license: NumPy (https://numpy.org, BSD 3-Clause) and tqdm (https://github.com/tqdm/tqdm, MPL 2.0 and MIT).

## Building from source

A build from source uses the same libraries, installed on the machine that builds, and links them the same way.  A build with MPI also uses an MPI implementation of your choice, under its own license.
