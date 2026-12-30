"""Tests for tools/docs_site/doxygen_header_with_switcher.py: the switcher put into Doxygen's own header."""

import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import doxygen_header_with_switcher as dhs  # noqa: E402

# The parts of Doxygen's default header (1.13) that the insertion relies on.
HEADER = """<html>
<head>
<link href="$relpath^$stylesheet" rel="stylesheet" type="text/css" />
$extrastylesheet
</head>
<body>
<div id="top"><!-- do not remove this div, it is closed by doxygen! -->
<!--BEGIN TITLEAREA-->
<div id="titlearea">
<table cellspacing="0" cellpadding="0">
</table>
</div>
<!--END TITLEAREA-->
<!-- end header part -->
"""


def test_the_switcher_goes_at_the_end_of_the_title_area():
    header = dhs.insert_switcher(HEADER, "5.0.0")
    switcher = header.index('<nav class="b2-switcher"')
    assert header.index("</table>") < switcher < header.index("</div>\n<!--END TITLEAREA-->")
    assert "Version 5.0.0" in header
    assert 'href="$relpath^../python/index.html"' in header
    assert 'href="$relpath^../cli/index.html"' in header


def test_the_script_goes_in_the_head():
    header = dhs.insert_switcher(HEADER, "5.0.0")
    assert header.index('src="$relpath^b2-switcher.js"') < header.index("</head>")


def test_the_version_is_escaped():
    assert "Version 5.0.0 &lt;b&gt;" in dhs.insert_switcher(HEADER, "5.0.0 <b>")


@pytest.mark.parametrize("marker", ["<!--END TITLEAREA-->", "</head>"])
def test_a_header_without_its_places_fails(marker):
    with pytest.raises(ValueError, match="not one"):
        dhs.insert_switcher(HEADER.replace(marker, ""), "5.0.0")


@pytest.mark.skipif(shutil.which("doxygen") is None, reason="needs doxygen")
def test_the_installed_doxygen_header_takes_the_switcher():
    header = dhs.insert_switcher(dhs.default_header("doxygen"), "5.0.0")
    assert '<nav class="b2-switcher"' in header
