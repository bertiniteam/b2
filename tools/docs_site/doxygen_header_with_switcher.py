#!/usr/bin/env python
"""Write a Doxygen HTML header that carries bertini2.org's documentation switcher.

The C++ reference shows the switcher (component and version; doc_resources/switcher/) where the Python
docs and the CLI page show it: at the top of the sidebar.  doxygen-awesome's sidebar-only layout draws
Doxygen's title area there, so the switcher goes inside the title area, which only a custom
``HTML_HEADER`` can reach.

A header belongs to the Doxygen version that wrote it, so this script does not keep one: it asks the
Doxygen that will build the docs for its default header (``doxygen -w html``) and inserts two things,
the switcher's markup at the end of the title area and its script in ``<head>``.  It fails if
Doxygen's header no longer has the places it inserts at.

Use it where HTML is built, and set the header there, the way build_docs.yml does::

    python tools/docs_site/doxygen_header_with_switcher.py --out build/docs/header.html --version 5.0.0
    (cat Doxyfile; echo "HTML_HEADER = build/docs/header.html") | doxygen -

The Doxyfile itself names no header, so the C++ doc lint (tools/doclint.sh), which builds no HTML,
needs no header.  The Doxyfile does name the switcher's stylesheet and script.
"""

import argparse
import html
import subprocess
import sys
import tempfile
from pathlib import Path

# The end of Doxygen's title area; the switcher goes before the </div> that closes the area.
TITLEAREA_END = "<!--END TITLEAREA-->"
HEAD_END = "</head>"

# The same markup as python/docs/source/_templates/sidebar/switcher.html and the CLI page.
# $relpath^ is Doxygen's path from a page to the top of the C++ reference.
SWITCHER_TEMPLATE = """<nav class="b2-switcher" aria-label="Bertini 2 documentation">
  <ul class="b2-switcher-components">
    <li><a href="$relpath^../python/index.html">Python</a></li>
    <li><a href="$relpath^index.html" aria-current="true">C++</a></li>
    <li><a href="$relpath^../cli/index.html">CLI</a></li>
  </ul>
  <p class="b2-switcher-versions"><a href="https://bertini2.org/versions.html">Version {version}</a></p>
</nav>
"""

SCRIPT = '<script type="text/javascript" src="$relpath^b2-switcher.js"></script>\n'


def default_header(doxygen: str) -> str:
    """Return the default HTML header of the given Doxygen."""
    with tempfile.TemporaryDirectory() as scratch:
        folder = Path(scratch)
        subprocess.run(
            [doxygen, "-w", "html", str(folder / "header.html"), str(folder / "footer.html"),
             str(folder / "style.css")],
            check=True,
        )
        return (folder / "header.html").read_text()


def insert_switcher(header: str, version: str) -> str:
    """Return the header with the switcher in its title area and the switcher's script in its head.

    Raises ValueError if the header lacks the places the two go.
    """
    for marker in (TITLEAREA_END, HEAD_END):
        if header.count(marker) != 1:
            raise ValueError(f"the Doxygen header has {header.count(marker)} of '{marker}', not one")
    end = header.index(TITLEAREA_END)
    close = header.rfind("</div>", 0, end)
    if close < 0:
        raise ValueError(f"no </div> closes the title area before '{TITLEAREA_END}'")
    switcher = SWITCHER_TEMPLATE.format(version=html.escape(version))
    header = header[:close] + switcher + header[close:]
    head_end = header.index(HEAD_END)
    return header[:head_end] + SCRIPT + header[head_end:]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True, help="where to write the header")
    ap.add_argument("--version", required=True,
                    help="the version the switcher names before its list of versions is loaded")
    ap.add_argument("--doxygen", default="doxygen", help="the Doxygen that will build the docs")
    args = ap.parse_args(argv)

    try:
        header = insert_switcher(default_header(args.doxygen), args.version)
    except ValueError as error:
        print(f"ERROR: {error}; Doxygen's default header has changed, and this script must "
              "follow it.", file=sys.stderr)
        return 2
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(header)
    print(f"OK: {args.out} has the documentation switcher.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
