Faster multiprecision from Python on Linux
**********************************************

On Linux, a script that tracks paths in multiple precision runs about 9% faster when Python is started with a larger reserve of static thread-local storage:

.. code-block:: bash

    GLIBC_TUNABLES=glibc.rtld.optional_static_tls=65536 python my_script.py

Nothing about the computation changes, only how fast MPFR reaches its own per-thread data.  Double-precision tracking does little MPFR arithmetic and should gain little (it has not been measured).  This page says why, and why the setting has to be made outside Python.  It is a workaround; the fix is the subject of `issue 548 <https://github.com/bertiniteam/b2/issues/548>`_.


Why it helps
==============

MPFR, which does Bertini's multiple-precision arithmetic, keeps per-thread state in thread-local storage: its flags, its exponent range, and its caches of constants such as :math:`\pi` and :math:`\log 2`.  Every MPFR operation reads some of it.

How fast that read is depends on when the library was loaded.  A library loaded when a program starts gets *static* thread-local storage, and a read is a short, fixed sequence of instructions.  Bertini's Python module, and through it MPFR, is loaded when you ``import bertini``, after Python has started.  glibc keeps only a small reserve of static thread-local storage for libraries loaded that late: 512 bytes by default.  MPFR's block alone is 872 bytes, so it goes into *dynamic* thread-local storage, and every read passes through a lookup in the dynamic loader.

The tunable ``glibc.rtld.optional_static_tls`` sets the size of that reserve.  With 64 KB, MPFR's block fits, and its reads take the short path again.

Bertini's command-line program ``bertini2`` loads MPFR at startup, so it never pays this cost and needs no setting.


What it is worth
==================

Measured on one system: 164 variables, tracked with the adaptive-precision tracker at 20 digits, on Linux aarch64 with glibc 2.43.  Five runs with and five without, interleaved:

==========================  ===========================
reserve                      track time, median (range)
==========================  ===========================
default (512 bytes)          20.50 s (20.30 -- 20.60)
65536 bytes                  18.60 s (18.20 -- 18.70)
==========================  ===========================

In a profile of one step, the dynamic-loader lookup was about 20% of the instructions executed.  The saving depends on how much of a computation is MPFR arithmetic, so expect it on multiple-precision work, and little or none on double-precision work.


Why it cannot be set from inside Python
=========================================

glibc reads its tunables once, when the process starts.  By the time any Python code runs, including Bertini's own ``__init__``, the reserve is fixed.  So the variable goes on the command line, in your shell's environment, or in whatever launches Python for you (a job script, a notebook kernel's environment).

It is a glibc setting: it does nothing on macOS or Windows, and nothing on Linux systems whose C library is not glibc (musl, as on Alpine).  Whether macOS and Windows have a cost of their own here has not been measured.
