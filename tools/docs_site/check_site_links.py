#!/usr/bin/env python
"""Check that a built version of bertini2.org has every page its components link each other to.

The site of one version is three components, ``python/`` (Sphinx), ``cpp/`` (Doxygen) and ``cli/``,
and landing pages around them (``tools/docs_site/add_landing_pages.py``).  Each generator checks the links
inside its own component; nothing else checks the links that cross from one component to another,
or the landing pages' links, and the CLI page was missing from every release from 3.0.0 to 4.0.0
while the front page linked to it.  This checks exactly those links: every relative ``href`` or
``src`` in a landing page, and every one in a component's page that leads out of that component,
must name a file of the site (a folder counts if it has an ``index.html``).

    python tools/docs_site/check_site_links.py site

Exits 1 and lists the broken links if there are any.
"""

import argparse
import sys
from html.parser import HTMLParser
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit

COMPONENTS = ("python", "cpp", "cli")


class _Links(HTMLParser):
    """Collects the ``href`` and ``src`` values of a page."""

    def __init__(self):
        super().__init__()
        self.targets = []

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name in ("href", "src") and value:
                self.targets.append(value)


def _is_relative(target: str) -> bool:
    parts = urlsplit(target)
    return not (parts.scheme or parts.netloc or target.startswith(("#", "/")))


def _component_of(path: PurePosixPath):
    return path.parts[0] if len(path.parts) > 1 and path.parts[0] in COMPONENTS else None


def _resolve(page: PurePosixPath, target: str):
    """The site path a relative link of ``page`` names, or None if it leaves the site."""
    parts = []
    for part in (page.parent / unquote(urlsplit(target).path)).parts:
        if part == "..":
            if not parts:
                return None
            parts.pop()
        elif part != ".":
            parts.append(part)
    return PurePosixPath(*parts) if parts else PurePosixPath(".")


def _exists(site: Path, path: PurePosixPath) -> bool:
    full = site / path
    return full.is_file() or (full / "index.html").is_file()


def broken_links(site: Path) -> list:
    """Return ``(page, link)`` for every checked link of ``site`` that names nothing."""
    broken = []
    for html_file in sorted(site.rglob("*.html")):
        page = PurePosixPath(html_file.relative_to(site).as_posix())
        component = _component_of(page)
        is_landing = component is None or component == "cli"
        parser = _Links()
        parser.feed(html_file.read_text(errors="replace"))
        for target in parser.targets:
            if not _is_relative(target):
                continue
            resolved = _resolve(page, target)
            if resolved is None:
                broken.append((str(page), target))
                continue
            if not is_landing and _component_of(resolved) == component:
                continue
            if not _exists(site, resolved):
                broken.append((str(page), target))
    return broken


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("site", type=Path, help="the built site of one version")
    args = ap.parse_args(argv)

    missing = [name for name in COMPONENTS if not (args.site / name / "index.html").is_file()]
    if missing:
        print(f"ERROR: {args.site} has no {', '.join(missing)} (no index.html)", file=sys.stderr)
        return 1
    broken = broken_links(args.site)
    for page, target in broken:
        print(f"{page}: {target}", file=sys.stderr)
    if broken:
        print(f"ERROR: {len(broken)} link(s) of {args.site} name nothing.", file=sys.stderr)
        return 1
    print(f"OK: every link between the components of {args.site} names a page.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
