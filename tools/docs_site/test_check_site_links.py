"""Tests for tools/docs_site/check_site_links.py: the links between the components of one version of the site."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_site_links as csl  # noqa: E402


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def switcher(prefix: str) -> str:
    return (f'<a href="{prefix}python/index.html">Python</a>'
            f'<a href="{prefix}cpp/index.html">C++</a>'
            f'<a href="{prefix}cli/index.html">CLI</a>'
            '<a href="https://bertini2.org/versions.html">Version 5.0.0</a>')


def make_site(root: Path) -> Path:
    """A site of three components whose pages link each other through the switcher."""
    site = root / "site"
    write(site / "index.html", '<meta http-equiv="refresh" content="0; url=python/index.html">'
                               '<a href="python/index.html">Python</a>')
    write(site / "style.css", "")
    write(site / "python" / "index.html", switcher("../") + '<a href="tutorials/a/index.html">a</a>')
    write(site / "python" / "tutorials" / "a" / "index.html",
          switcher("../../../") + '<a href="#top">top</a>')
    write(site / "cpp" / "index.html", switcher("../"))
    write(site / "cpp" / "search" / "all.html", switcher("../../"))
    write(site / "cli" / "index.html",
          '<link rel="stylesheet" href="../style.css"><script src="b2-switcher.js"></script>'
          + switcher("../").replace("../cli/index.html", "index.html"))
    write(site / "cli" / "b2-switcher.js", "")
    return site


def test_a_whole_site_passes(tmp_path):
    site = make_site(tmp_path)
    assert csl.broken_links(site) == []
    assert csl.main([str(site)]) == 0


def test_a_missing_component_fails(tmp_path):
    """The case of every release from 3.0.0 to 4.0.0: the switcher links to a cli/ never deployed."""
    site = make_site(tmp_path)
    (site / "cli" / "index.html").unlink()
    broken = csl.broken_links(site)
    assert ("python/index.html", "../cli/index.html") in broken
    assert ("cpp/search/all.html", "../../cli/index.html") in broken
    assert csl.main([str(site)]) == 1


def test_a_landing_page_link_to_nothing_fails(tmp_path):
    site = make_site(tmp_path)
    (site / "style.css").unlink()
    assert csl.broken_links(site) == [("cli/index.html", "../style.css")]


def test_a_link_out_of_the_site_fails(tmp_path):
    site = make_site(tmp_path)
    write(site / "cli" / "index.html", '<a href="../../elsewhere/index.html">x</a>')
    assert csl.broken_links(site) == [("cli/index.html", "../../elsewhere/index.html")]


def test_links_inside_a_component_are_left_to_its_generator(tmp_path):
    """Sphinx and Doxygen check their own pages' links; this checks only links between components."""
    site = make_site(tmp_path)
    write(site / "python" / "other.html", switcher("../") + '<a href="no_such_page.html">x</a>')
    assert csl.broken_links(site) == []


def test_a_folder_link_needs_an_index(tmp_path):
    site = make_site(tmp_path)
    write(site / "cli" / "index.html", '<a href="../python/">Python</a><a href="../cpp/search/">x</a>')
    assert csl.broken_links(site) == [("cli/index.html", "../cpp/search/")]
