"""The installed bertini2 carries its license, and the license of every library a wheel contains.

A wheel bundles GMP, MPFR, MPC, FLINT, Boost, eigenpy and more (licenses/THIRD_PARTY_NOTICES.md says
which), and up to 4.0.0 it carried no license text at all.  pyproject.toml's `license-files` puts the
texts into the wheel's dist-info/licenses/ (PEP 639); these tests read them from the installed
package, so a wheel that lost them fails its own test run.
"""

import re
from importlib import metadata

import pytest

NOTICES = "licenses/THIRD_PARTY_NOTICES.md"


@pytest.fixture(scope="module")
def license_files():
    """The license files the installed package's metadata names, each mapped to its text."""
    distribution = metadata.distribution("bertini2")
    names = distribution.metadata.get_all("License-File") or []
    return {name: distribution.read_text(f"licenses/{name}") for name in names}


def test_the_license_is_gpl_3_or_later_with_the_additional_terms():
    assert metadata.metadata("bertini2")["License-Expression"] == (
        "GPL-3.0-or-later AND LicenseRef-Bertini2-Additional-Terms")


def test_every_license_file_is_installed_and_has_text(license_files):
    assert license_files, "the installed bertini2 names no License-File"
    empty = [name for name, text in license_files.items() if not text]
    assert not empty, f"named in the metadata but missing or empty: {empty}"


def test_bertini2s_own_license_is_installed(license_files):
    for name in ("licenses/GPL-3.0.txt", "licenses/BERTINI2_ADDITIONAL_GPL_TERMS", NOTICES):
        assert name in license_files


def test_every_text_the_notices_name_is_installed(license_files):
    """THIRD_PARTY_NOTICES.md names, in backticks, the file holding each library's license text:
    a name in licenses/ (`GPL-3.0.txt`, `BERTINI2_ADDITIONAL_GPL_TERMS`) or in licenses/third_party/."""
    quoted = re.findall(r"`([^`\s]+)`", license_files[NOTICES])
    named = {name for name in quoted
             if name.startswith("third_party/") or name.endswith(".txt")
             or name == "BERTINI2_ADDITIONAL_GPL_TERMS"}
    assert len(named) >= 10, f"the notices name too few license files: {sorted(named)}"
    missing = sorted(name for name in named if f"licenses/{name}" not in license_files)
    assert not missing, f"named in the notices but not installed: {missing}"
