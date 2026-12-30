#!/usr/bin/env python
"""Put the landing pages of one version of bertini2.org into a built site.

A built site holds the Python docs in ``python/`` and the C++ reference in ``cpp/``.  This adds what
``doc_resources/landing/`` holds around them:

- ``index.html``: the version's front door, a redirect to its Python docs;
- ``cli/index.html``: the page of the ``bertini2`` command, with the documentation switcher's script
  and stylesheet (``doc_resources/switcher/``) beside it;
- ``style.css``: the stylesheet of those pages and of the site's list of versions.

In every page it fills in the build's commit (``__COMMIT_SHA__``, ``__COMMIT_SHORT__``), date
(``__BUILD_DATE__``) and version (``__VERSION__``), and it fails if a placeholder is left.

    python tools/docs_site/add_landing_pages.py --site site --sha <sha> --short <short> \\
        --date "2026-12-30 10:00 UTC" --version 5.0.0
"""

import argparse
import re
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
LANDING = REPO / "doc_resources" / "landing"
SWITCHER = REPO / "doc_resources" / "switcher"

PLACEHOLDER = re.compile(r"__[A-Z_]+__")


def add_landing_pages(site: Path, values: dict) -> list:
    """Copy the landing pages into ``site`` and fill in their placeholders; return the pages written.

    ``values`` maps each placeholder (``__VERSION__``, ...) to its text.  Raises ValueError if a page
    keeps a placeholder that ``values`` does not fill.
    """
    shutil.copytree(LANDING, site, dirs_exist_ok=True)
    for name in ("b2-switcher.js", "b2-switcher.css"):
        shutil.copyfile(SWITCHER / name, site / "cli" / name)

    pages = sorted(site / path.relative_to(LANDING) for path in LANDING.rglob("*.html"))
    for page in pages:
        text = page.read_text()
        for placeholder, value in values.items():
            text = text.replace(placeholder, value)
        left = sorted(set(PLACEHOLDER.findall(text)))
        if left:
            raise ValueError(f"{page.relative_to(site)} keeps {', '.join(left)}")
        page.write_text(text)
    return pages


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", type=Path, required=True, help="the built site of one version")
    ap.add_argument("--sha", required=True, help="the commit the site was built from")
    ap.add_argument("--short", required=True, help="that commit's short hash")
    ap.add_argument("--date", required=True, help="when the site was built")
    ap.add_argument("--version", required=True, help="the version the site documents")
    args = ap.parse_args(argv)

    if not args.site.is_dir():
        print(f"ERROR: --site is not a directory: {args.site}", file=sys.stderr)
        return 2
    values = {
        "__COMMIT_SHA__": args.sha,
        "__COMMIT_SHORT__": args.short,
        "__BUILD_DATE__": args.date,
        "__VERSION__": args.version,
    }
    try:
        pages = add_landing_pages(args.site, values)
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(f"OK: {len(pages)} landing page(s) in {args.site}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
