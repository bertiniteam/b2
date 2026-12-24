"""Tests for tools/b2_version.py -- the version of a build (#623).

Each test makes a small git repository of its own.  Run with:

    pytest tools/test_b2_version.py
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import b2_version  # noqa: E402


def git(repo, *args):
    """Run git in ``repo``, as a fixed author, and return its output."""
    # HOME away from the user's, so a global git configuration (commit signing, hooks) stays out
    env = dict(os.environ, GIT_AUTHOR_NAME='t', GIT_AUTHOR_EMAIL='t@t', GIT_COMMITTER_NAME='t',
               GIT_COMMITTER_EMAIL='t@t', HOME=str(repo), GIT_CONFIG_NOSYSTEM='1')
    return subprocess.run(['git', '-C', str(repo), *args], check=True, capture_output=True,
                          text=True, env=env).stdout.strip()


def commit(repo, name, text='x'):
    """Write a file and commit it on the current branch."""
    (repo / name).write_text(text)
    git(repo, 'add', name)
    git(repo, 'commit', '-q', '-m', name)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A repository whose develop has VERSION 5.0.0.dev1 and two more commits after it."""
    monkeypatch.delenv('BERTINI2_VERSION', raising=False)
    root = tmp_path / 'b2'
    root.mkdir()
    git(root, 'init', '-q', '-b', 'develop')
    commit(root, 'VERSION', '5.0.0.dev1\n')
    commit(root, 'a')
    commit(root, 'b')
    return root


def head(repo):
    return git(repo, 'rev-parse', 'HEAD')[:9]


def test_a_build_counts_the_commits_since_version_changed(repo):
    assert b2_version.version(repo) == '5.0.0.dev3+g' + head(repo)


def test_the_number_rises_with_each_commit(repo):
    before = b2_version.version(repo)
    commit(repo, 'c')
    after = b2_version.version(repo)
    assert before.startswith('5.0.0.dev3+') and after.startswith('5.0.0.dev4+')


def test_a_merge_counts_once_along_the_first_parent(repo):
    git(repo, 'checkout', '-q', '-b', 'feature')
    commit(repo, 'f1')
    commit(repo, 'f2')
    commit(repo, 'f3')
    git(repo, 'checkout', '-q', 'develop')
    git(repo, 'merge', '-q', '--no-ff', '-m', 'merge', 'feature')
    assert b2_version.version(repo).startswith('5.0.0.dev4+')


def test_moving_version_to_a_dev_number_starts_from_it(repo):
    commit(repo, 'VERSION', '5.0.0.dev10\n')
    assert b2_version.version(repo).startswith('5.0.0.dev10+')
    commit(repo, 'c')
    assert b2_version.version(repo).startswith('5.0.0.dev11+')


def test_a_version_without_a_dev_number_starts_at_zero(repo):
    commit(repo, 'VERSION', '5.1.0\n')
    assert b2_version.version(repo).startswith('5.1.0.dev0+')


def test_the_release_tag_is_the_plain_release(repo):
    commit(repo, 'VERSION', '5.0.0\n')
    git(repo, 'tag', 'v5.0.0')
    assert b2_version.version(repo) == '5.0.0'


def test_a_prerelease_tag_is_its_own_version(repo):
    commit(repo, 'VERSION', '5.0.0\n')
    git(repo, 'tag', 'v5.0.0rc1')
    assert b2_version.version(repo) == '5.0.0rc1'


def test_a_tag_of_another_release_is_not_this_one(repo):
    git(repo, 'tag', 'v4.0.0')
    assert b2_version.version(repo).startswith('5.0.0.dev3+')


def test_uncommitted_changes_are_marked_dirty(repo):
    (repo / 'a').write_text('changed')
    assert b2_version.version(repo).endswith('.dirty')


def test_an_untracked_file_is_not_dirty(repo):
    (repo / 'new').write_text('new')
    assert not b2_version.version(repo).endswith('.dirty')


def test_the_environment_wins(repo, monkeypatch):
    monkeypatch.setenv('BERTINI2_VERSION', '5.0.0.dev99+gabc')
    assert b2_version.version(repo) == '5.0.0.dev99+gabc'


def test_a_shallow_clone_cannot_count(repo, tmp_path):
    shallow = tmp_path / 'shallow'
    git(tmp_path, 'clone', '-q', '--depth', '1', 'file://' + str(repo), str(shallow))
    assert b2_version.version(shallow) == '5.0.0.dev1+nogit'


def test_an_archive_names_its_commit(repo, tmp_path):
    (repo / '.gitattributes').write_text('.git_archival.txt export-subst\n')
    (repo / '.git_archival.txt').write_text('node: $Format:%H$\n')
    git(repo, 'add', '.gitattributes', '.git_archival.txt')
    git(repo, 'commit', '-q', '-m', 'archival')
    out = tmp_path / 'unpacked'
    out.mkdir()
    archive = tmp_path / 'b2.tar'
    git(repo, 'archive', '-o', str(archive), 'HEAD')
    subprocess.run(['tar', 'xf', str(archive), '-C', str(out)], check=True)
    assert b2_version.version(out) == '5.0.0.dev1+nogit.g' + head(repo)


def test_an_unstamped_archival_file_is_a_checkout(repo):
    (repo / '.git_archival.txt').write_text('node: $Format:%H$\n')
    assert b2_version.from_archive(repo) is None


def test_an_sdist_carries_its_version(tmp_path, monkeypatch):
    monkeypatch.delenv('BERTINI2_VERSION', raising=False)
    (tmp_path / 'VERSION').write_text('5.0.0.dev1\n')
    (tmp_path / 'PKG-INFO').write_text('Metadata-Version: 2.1\nName: bertini2\nVersion: 5.0.0.dev7+g123456789\n')
    assert b2_version.version(tmp_path) == '5.0.0.dev7+g123456789'


def test_nothing_known_is_nogit(tmp_path, monkeypatch):
    monkeypatch.delenv('BERTINI2_VERSION', raising=False)
    (tmp_path / 'VERSION').write_text('5.0.0.dev1\n')
    assert b2_version.version(tmp_path) == '5.0.0.dev1+nogit'


def test_the_scikit_build_core_provider_gives_the_version(monkeypatch):
    monkeypatch.setenv('BERTINI2_VERSION', '5.0.0.dev5+gabc')
    assert b2_version.dynamic_metadata({}, {}) == {'version': '5.0.0.dev5+gabc'}
    with pytest.raises(ValueError):
        b2_version.dynamic_metadata({'regex': 'x'}, {})


def test_a_commit_past_its_release_is_caught(repo):
    commit(repo, 'VERSION', '5.0.0\n')
    git(repo, 'tag', 'v5.0.0')
    assert b2_version.released_already(repo) is None      # at the release itself: fine
    commit(repo, 'c')
    assert b2_version.released_already(repo) == 'v5.0.0'  # past it, VERSION not moved
    commit(repo, 'VERSION', '5.1.0.dev0\n')
    assert b2_version.released_already(repo) is None      # moved: fine


def test_a_dev_version_before_its_release_is_fine(repo):
    assert b2_version.released_already(repo) is None


def test_a_release_tag_elsewhere_is_not_past(repo):
    git(repo, 'checkout', '-q', '-b', 'side')
    commit(repo, 'VERSION', '5.0.0\n')
    git(repo, 'tag', 'v5.0.0')
    git(repo, 'checkout', '-q', 'develop')
    commit(repo, 'VERSION', '5.0.0.dev2\n')
    assert b2_version.released_already(repo) is None      # the tag is not an ancestor
