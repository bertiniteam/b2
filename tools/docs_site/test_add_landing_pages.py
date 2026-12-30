"""Tests for tools/docs_site/add_landing_pages.py: one version's front door and CLI page, from doc_resources/landing."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import add_landing_pages as alp  # noqa: E402
import check_site_links as csl  # noqa: E402

VALUES = {
    "__COMMIT_SHA__": "0123456789abcdef0123456789abcdef01234567",
    "__COMMIT_SHORT__": "0123456",
    "__BUILD_DATE__": "2026-12-30 10:00 UTC",
    "__VERSION__": "5.0.0",
}


def built_site(root: Path) -> Path:
    """What the docs build makes before the landing pages: the Python docs and the C++ reference."""
    site = root / "site"
    for component in ("python", "cpp"):
        (site / component).mkdir(parents=True)
        (site / component / "index.html").write_text("<h1>docs</h1>")
    record_keeping = site / "python" / "tutorials" / "record_keeping" / "automatic_record_keeping"
    record_keeping.mkdir(parents=True)
    (record_keeping / "index.html").write_text("<h1>records</h1>")
    return site


def test_the_landing_pages_are_filled_in(tmp_path):
    site = built_site(tmp_path)
    pages = alp.add_landing_pages(site, VALUES)
    assert sorted(p.relative_to(site).as_posix() for p in pages) == ["cli/index.html", "index.html"]
    cli = (site / "cli" / "index.html").read_text()
    assert "Version 5.0.0" in cli and "0123456" in cli and "__" not in cli
    assert (site / "cli" / "b2-switcher.js").is_file()
    assert (site / "cli" / "b2-switcher.css").is_file()
    assert (site / "style.css").is_file()


def test_the_front_door_leads_to_the_python_docs(tmp_path):
    site = built_site(tmp_path)
    alp.add_landing_pages(site, VALUES)
    assert 'url=python/index.html"' in (site / "index.html").read_text()


def test_every_link_of_the_landing_pages_names_a_page(tmp_path):
    site = built_site(tmp_path)
    alp.add_landing_pages(site, VALUES)
    assert csl.broken_links(site) == []


def test_a_placeholder_left_unfilled_fails(tmp_path):
    site = built_site(tmp_path)
    values = {k: v for k, v in VALUES.items() if k != "__VERSION__"}
    with pytest.raises(ValueError, match="__VERSION__"):
        alp.add_landing_pages(site, values)
