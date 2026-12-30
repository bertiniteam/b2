"""Each bibliography entry says where the documentation cites it.

sphinxcontrib-bibtex links an entry back to its citations only when they are on the
bibliography's own page.  This adds a line to every entry of a bibliography, "Cited in",
naming each other page that cites it, in reading order, linked to the first citation on
that page and followed by a count when the page cites it more than once.  The citations are
the ones sphinxcontrib-bibtex records, docstrings included.
"""
from collections import defaultdict

from docutils import nodes
from sphinx.transforms.post_transforms import SphinxPostTransform


def reading_order(env):
    """Every document, in the order the toctrees reach them from the root."""
    order, seen = [], set()

    def visit(docname):
        if docname in seen:
            return
        seen.add(docname)
        order.append(docname)
        for child in env.toctree_includes.get(docname, []):
            visit(child)

    visit(env.config.root_doc)
    return order + sorted(env.found_docs - seen)


class CitedIn(SphinxPostTransform):
    # After sphinxcontrib-bibtex's BibliographyTransform (5) has made the citation nodes.
    default_priority = 6
    formats = ('html',)

    def run(self, **kwargs):
        domain = self.env.get_domain('cite')
        key_of = {citation.citation_id: citation.key for citation in domain.citations}
        position = {docname: i for i, docname in enumerate(reading_order(self.env))}

        for citation_node in list(self.document.findall(nodes.citation)):
            key = key_of.get(citation_node['ids'][0] if citation_node['ids'] else None)
            if key is None:
                continue
            here = citation_node['docname']

            # Each citing page's citations of this entry, in the order they were read.
            by_page = defaultdict(list)
            for ref in domain.citation_refs:
                if ref.docname != here and key in {target.key for target in ref.targets}:
                    by_page[ref.docname].append(ref.citation_ref_id)
            if not by_page:
                continue

            line = nodes.paragraph(classes=['cited-in'])
            line += nodes.Text('Cited in: ')
            for i, docname in enumerate(sorted(by_page, key=lambda d: position.get(d, 0))):
                if i:
                    line += nodes.Text(' · ')
                uri = self.app.builder.get_relative_uri(here, docname)
                title = self.env.titles[docname].astext()
                line += nodes.reference('', title, refuri=f'{uri}#{by_page[docname][0]}',
                                        internal=True)
                if len(by_page[docname]) > 1:
                    line += nodes.Text(f' ({len(by_page[docname])})')
            citation_node += line


def rewrite_bibliographies(app, env):
    """A citation added on another page changes a bibliography page, so rewrite them all."""
    return sorted({key.docname for key in env.get_domain('cite').bibliographies})


def setup(app):
    app.setup_extension('sphinxcontrib.bibtex')
    app.add_post_transform(CitedIn)
    app.connect('env-updated', rewrite_bibliographies)
    return {'parallel_read_safe': True, 'parallel_write_safe': True}
