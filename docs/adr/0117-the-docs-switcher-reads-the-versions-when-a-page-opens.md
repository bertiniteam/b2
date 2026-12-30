# ADR-0117: The documentation switcher reads the versions when a page opens, and Doxygen's header is asked of the Doxygen that builds

**Status:** Accepted
**Date:** 2026-12-30

## Context

bertini2.org keeps every release in its own folder, `/vX.Y.Z/`, with three components: the Python
docs (Sphinx, furo), the C++ reference (Doxygen, doxygen-awesome) and the page of the `bertini2`
command.  Released folders are never rebuilt (`tools/docs_site/assemble_versioned_docs.py`).  Up to 4.0.0
the only way between components was a page of three cards at `/vX.Y.Z/`, which no component linked
back to, and the card for the CLI led to a page the build never copied.

Every page now has a switcher at the top of its sidebar: links to the three components, and the
version, which opens into a list of every version (`doc_resources/switcher/`).  Two ways to build
it look simpler than the one chosen, and both are wrong.

## Decision

1. **The list of versions is read from `/versions.json` when the page is opened**, by
   `b2-switcher.js`, not written into the page when it is built.  A page built for one release
   cannot know of the releases after it, and released pages are never rebuilt.  The assembler
   writes `versions.json` at every release from the folders present, and names each version's
   components in it, so the switcher never offers a component a version does not have (no
   release up to 4.0.0 has `cli/`).  The component links, which a page does know when it is
   built, are written into the page and need no script.
2. **Choosing a version goes to the same page in that version if it exists there.**  When the
   list is first opened, the script asks for each version's same page (a HEAD request) and points
   the link at it if it is there; until then, and otherwise, the link goes to that version's
   front page of the same component, or its Python docs.  So every link is right for a new tab
   or a copied address too, not only for a click.
3. **The version list is a native disclosure (`<details>`), not a `<select>` that navigates on
   change**, which sends a keyboard user away at the first arrow key.
4. **In the C++ reference the switcher goes into Doxygen's own header**, the only way into the
   title area that doxygen-awesome's sidebar-only layout draws at the top of the sidebar.  A
   header belongs to the Doxygen version that wrote it, so none is committed:
   `tools/docs_site/doxygen_header_with_switcher.py` asks the Doxygen that builds for its default header
   (`doxygen -w html`) and inserts the switcher, and fails if the places it inserts at are gone.
   `HTML_HEADER` is set only where HTML is built (`build_docs.yml`); the `Doxyfile` names none, so
   the doc lint, which builds no HTML, is untouched.
5. **The site leads to the Python docs.**  `/`, `/stable/` and `/vX.Y.Z/` redirect to the current
   (or that) version's `python/`; the page of cards is gone.
6. **The links between components are checked before anything is published**
   (`tools/docs_site/check_site_links.py`, every docs build): Sphinx and Doxygen check the links
   inside their own pages, and nothing else looked across them.
7. **The tools of the docs site live in `tools/docs_site/`, and a change there runs only their
   tests.**  `build_and_test.yml` ignores the folder, as it ignores `doc_resources/` and
   `python/docs/`; `doc_lint.yml` triggers on it, and its job of tool tests (`pytest tools/`)
   runs them.  Nothing in the folder is part of the library or the wheel.

## Consequences

- Do not write the list of versions into the pages at build time: every page would stop at its
  own release.
- Do not commit a Doxygen header, or set `HTML_HEADER` in the `Doxyfile`: a committed header
  breaks quietly when Doxygen moves on, and the doc lint would need the generated file.
- Do not turn the version list into a `<select>` that navigates on change.
- Do not drop `components` from `versions.json`, or the switcher offers 4.0's CLI, which is a 404.
- Releases up to 4.0.0 keep their cards page and have no switcher; they are not rebuilt.
- A new tool of the docs site goes in `tools/docs_site/`; one elsewhere in `tools/` starts the
  whole build matrix.  Do not put anything the library, the wheel or the C++ tests use there.
- A new component is a folder in `/vX.Y.Z/`, an entry in `COMPONENTS` in the assembler and the
  link checker, a link in the three copies of the switcher's markup (the furo template, the
  Doxygen header script, the CLI page), and a pattern in `b2-switcher.js`.
