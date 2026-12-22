"""Check that a macOS bertini2 wheel bundles every library its binaries link, other than macOS's own.

    python tools/check_macos_wheel_bundles.py                # the installed bertini2 distribution
    python tools/check_macos_wheel_bundles.py --root DIR     # an unpacked wheel

The macOS wheels are tested on the runner that built them (ADR-0082), which has the libraries the
build used (Homebrew's, and the prebuilt Boost and eigenpy in /tmp/deps-py) and points
DYLD_FALLBACK_LIBRARY_PATH at them.  So an import there can succeed through a library that delocate
did not bundle, and the wheel would then fail on a user's machine.  This check takes the place of a
fresh machine: it reads the load commands of every Mach-O file in the distribution and fails on any
library that does not resolve inside it, naming the file and the library.

A linked library is accepted when it is macOS's own (under /usr/lib/ or /System/), or when it names
@loader_path/... or @rpath/... and resolves, through the file's own directory or its LC_RPATH
entries, to a file inside the distribution.  Anything else (an absolute path elsewhere, an
@executable_path, an @rpath that resolves nowhere inside) is reported.

Reads Mach-O with macholib (pure Python), so it also runs on Linux against an unpacked wheel.
"""
import argparse
import importlib.metadata
import os
import sys

from macholib import mach_o
from macholib.MachO import MachO

MACH_O_MAGICS = {
    bytes.fromhex(m) for m in ('feedface', 'cefaedfe', 'feedfacf', 'cffaedfe', 'cafebabe', 'bebafeca')
}
LOAD_COMMANDS = {
    getattr(mach_o, name) for name in
    ('LC_LOAD_DYLIB', 'LC_LOAD_WEAK_DYLIB', 'LC_REEXPORT_DYLIB', 'LC_LAZY_LOAD_DYLIB', 'LC_LOAD_UPWARD_DYLIB')
    if hasattr(mach_o, name)
}
SYSTEM_PREFIXES = ('/usr/lib/', '/System/')


def is_mach_o(path):
    """Whether the file starts with a Mach-O (or universal) magic number."""
    with open(path, 'rb') as f:
        return f.read(4) in MACH_O_MAGICS


def command_string(data):
    """The NUL-terminated path a load command carries."""
    return data.split(b'\0', 1)[0].decode()


def inside(path, root):
    """Whether path names an existing file under root."""
    real = os.path.realpath(path)
    return os.path.isfile(real) and os.path.commonpath([real, os.path.realpath(root)]) == os.path.realpath(root)


def problems_of(path, root):
    """The linked libraries of one Mach-O file that do not resolve inside root, as messages."""
    here = os.path.dirname(path)
    problems = []
    for header in MachO(path).headers:
        rpaths = [command_string(data) for lc, _, data in header.commands if lc.cmd == mach_o.LC_RPATH]
        bases = [os.path.join(here, r[len('@loader_path/'):]) if r.startswith('@loader_path/')
                 else here if r == '@loader_path' else r for r in rpaths]
        for lc, _, data in header.commands:
            if lc.cmd not in LOAD_COMMANDS:
                continue
            name = command_string(data)
            if name.startswith(SYSTEM_PREFIXES):
                continue
            if name.startswith('@loader_path/'):
                if inside(os.path.join(here, name[len('@loader_path/'):]), root):
                    continue
                problems.append(f'{name} does not resolve inside the distribution')
            elif name.startswith('@rpath/'):
                rest = name[len('@rpath/'):]
                if any(inside(os.path.join(base, rest), root) for base in bases):
                    continue
                problems.append(f'{name} resolves inside the distribution through none of its rpaths {rpaths}')
            else:
                problems.append(f'{name} is outside the distribution and not part of macOS')
    return problems


def distribution_files(root_dir):
    """Every file to check: all files under an unpacked wheel, or the installed bertini2's files."""
    if root_dir:
        return root_dir, [os.path.join(d, f) for d, _, fs in os.walk(root_dir) for f in fs]
    dist = importlib.metadata.distribution('bertini2')
    root = str(dist.locate_file(''))
    return root, [str(dist.locate_file(f)) for f in dist.files]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--root', help='an unpacked wheel to check, in place of the installed distribution')
    args = parser.parse_args()

    root, files = distribution_files(args.root)
    checked = 0
    failures = {}
    for path in files:
        if not os.path.isfile(path) or not is_mach_o(path):
            continue
        checked += 1
        problems = problems_of(path, root)
        if problems:
            failures[os.path.relpath(path, root)] = problems

    for name, problems in failures.items():
        for problem in problems:
            print(f'{name}: {problem}')
    if checked == 0:
        print('found no Mach-O files to check: is this a macOS bertini2 distribution?')
        return 1
    print(f'{checked} Mach-O files checked; {len(failures)} link a library the distribution does not bundle')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
