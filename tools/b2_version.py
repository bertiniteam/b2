"""The version of this bertini2 build (#623): one answer for the Python metadata, CMake and CI.

The top-level ``VERSION`` file names the release being worked toward, ``X.Y.Z`` or ``X.Y.Z.devK``,
and is edited once per cycle, right after a release, to the next one.  A build's version is

- ``X.Y.Z`` at a commit tagged ``vX.Y.Z`` (a release), or the tag's own version at a pre-release
  tag of it (``vX.Y.Zrc1``);
- ``X.Y.Z.dev<K+N>+g<hash>`` anywhere else, where K is ``VERSION``'s own dev number (0 if it has
  none) and N counts the commits on the first-parent line since the commit that last changed
  ``VERSION`` (about one per merge into develop).  So the number rises along develop, and moving
  ``VERSION`` to ``X.Y.Z.devK`` never makes builds sort below the ones before.  ``.dirty`` is
  appended to the local part when tracked files have uncommitted changes.

``BERTINI2_VERSION`` in the environment wins over all of it, used as given: CI computes the version
once and passes it to every build, so a build in a container or a shallow checkout agrees with the
rest, and anyone can state a version outright.  Where git cannot say (no ``.git``, or a shallow
clone), in order:

1. an sdist's ``PKG-INFO``, which carries the version the sdist was made with;
2. ``.git_archival.txt``, which ``git archive`` and GitHub's downloads fill with the commit
   (``export-subst`` in ``.gitattributes``): ``X.Y.Z.devK+nogit.g<hash>``;
3. ``X.Y.Z.devK+nogit``.

``nogit`` says the build's place along develop is unknown; PEP 440 has no way to say that in the
public part, so the dev number is ``VERSION``'s own.

Run as a script, it prints the version (``--release`` prints ``VERSION``'s content; ``--check``
fails when ``VERSION`` still names a release this commit is already past).  As a
scikit-build-core metadata provider (``[[tool.dynamic-metadata]]`` with
``provider = { path = "tools", module = "b2_version" }`` in ``pyproject.toml``) it gives the wheel's
version.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

_PRERELEASE = re.compile(r'^(?:a|b|rc|\.dev)\d+$')


def release(root=ROOT):
    """The content of ``VERSION``: the release being worked toward, perhaps with a dev number."""
    return (Path(root) / 'VERSION').read_text().strip()


def split(text):
    """``X.Y.Z.devK`` -> (``X.Y.Z``, K); ``X.Y.Z`` -> (``X.Y.Z``, 0)."""
    match = re.fullmatch(r'(.+?)(?:\.dev(\d+))?', text)
    return match.group(1), int(match.group(2) or 0)


def _git(root, *args):
    """Run git in ``root``; the stripped output, or None when git fails or is missing."""
    try:
        result = subprocess.run(['git', '-C', str(root), *args], capture_output=True, text=True,
                                timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    if result.returncode != 0:
        return None
    return result.stdout.strip()


def from_git(root=ROOT):
    """The version git gives, or None when git cannot place this commit."""
    root = Path(root)
    if not (root / '.git').exists():
        return None
    public, start = split(release(root))
    head = _git(root, 'rev-parse', 'HEAD')
    if not head:
        return None
    if _git(root, 'rev-parse', '--is-shallow-repository') == 'true':
        return None    # the count would be of the commits fetched, not of develop's

    # a release, or a pre-release of this one, at this very commit
    tags = (_git(root, 'tag', '--points-at', 'HEAD') or '').split()
    if 'v' + public in tags:
        return public
    for tag in tags:
        if tag.startswith('v' + public) and _PRERELEASE.match(tag[len('v' + public):]):
            return tag[1:]

    bumped = _git(root, 'log', '-1', '--first-parent', '--format=%H', '--', 'VERSION')
    if not bumped:
        return None
    count = _git(root, 'rev-list', '--count', '--first-parent', bumped + '..HEAD')
    if count is None:
        return None
    local = 'g' + head[:9]
    if _git(root, 'status', '--porcelain', '--untracked-files=no'):
        local += '.dirty'
    return '{}.dev{}+{}'.format(public, start + int(count), local)


def from_sdist(root=ROOT):
    """The version an sdist was made with (its ``PKG-INFO``), or None."""
    pkg_info = Path(root) / 'PKG-INFO'
    if not pkg_info.exists():
        return None
    for line in pkg_info.read_text().splitlines():
        if line.startswith('Version:'):
            return line.split(':', 1)[1].strip()
    return None


def from_archive(root=ROOT):
    """``X.Y.Z.devK+nogit.g<hash>`` from a ``git archive`` with its commit stamped in, or None."""
    archival = Path(root) / '.git_archival.txt'
    if not archival.exists():
        return None
    match = re.search(r'^node:\s*([0-9a-f]{9,40})\s*$', archival.read_text(), re.MULTILINE)
    if not match:
        return None    # not stamped: a checkout, not an archive
    public, start = split(release(root))
    return '{}.dev{}+nogit.g{}'.format(public, start, match.group(1)[:9])


def released_already(root=ROOT):
    """The release tag ``vX.Y.Z`` this commit is past, if ``VERSION`` still names that release.

    After a release, ``VERSION`` moves to the next one; until it does, every later build reads
    ``X.Y.Z.devN``, which sorts below the ``X.Y.Z`` already out.  This says when that has happened:
    the tag of ``VERSION``'s release exists and is an ancestor of this commit, but not this commit.
    None when it has not, or git cannot say.
    """
    root = Path(root)
    if not (root / '.git').exists():
        return None
    public, _ = split(release(root))
    tag = 'v' + public
    tagged = _git(root, 'rev-parse', '-q', '--verify', 'refs/tags/' + tag + '^{commit}')
    head = _git(root, 'rev-parse', 'HEAD')
    if not tagged or not head or tagged == head:
        return None
    try:
        past = subprocess.run(['git', '-C', str(root), 'merge-base', '--is-ancestor', tagged, head],
                              capture_output=True, timeout=30).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return None
    return tag if past else None


def version(root=ROOT):
    """This build's version; see the module's description for the rule."""
    stated = os.environ.get('BERTINI2_VERSION', '').strip()
    if stated:
        return stated
    public, start = split(release(root))
    return (from_git(root) or from_sdist(root) or from_archive(root)
            or '{}.dev{}+nogit'.format(public, start))


def dynamic_metadata(settings=None, project=None):
    """The scikit-build-core metadata provider: ``{"version": ...}``.

    Called as ``[[tool.dynamic-metadata]]`` calls a provider (scikit-build-core >= 1.2): with this
    entry's settings, none here, and the project so far; it returns the fields it sets.
    """
    if settings:
        raise ValueError('b2_version takes no settings, not ' + ', '.join(settings))
    return {'version': version()}


if __name__ == '__main__':
    if '--check' in sys.argv[1:]:
        tag = released_already()
        if tag:
            print('VERSION still names {}, which was released as {}: move VERSION to the next release '
                  '(ADR-0101), or every build from here on sorts below it.'.format(release(), tag))
            sys.exit(1)
        sys.exit(0)
    print(release() if '--release' in sys.argv[1:] else version())
