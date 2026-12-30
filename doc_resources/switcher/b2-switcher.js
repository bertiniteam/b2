// The documentation switcher of bertini2.org: which component (Python, C++, CLI) and which version.
//
// Every page of the three components carries the same markup at the top of its sidebar:
//
//     <nav class="b2-switcher" aria-label="Bertini 2 documentation">
//       <ul class="b2-switcher-components"> ...a link to each component's front page... </ul>
//       <p class="b2-switcher-versions"><a href="https://bertini2.org/versions.html">Version X</a></p>
//     </nav>
//
// The component links are written when the page is built and need no script.  The versions are
// read here, from the site's versions.json, when the page is opened: a page built for one release
// cannot know of the releases after it.  The link to versions.html is replaced by a disclosure
// (<details>) listing every version.  When the disclosure is first opened, each version's link is
// pointed at this same page in that version if that page exists there, and otherwise stays on
// that version's front page of this component (or of the Python docs, for a version without
// this component).
//
// Off the site (a local build, or a page not under /vX.Y.Z/<component>/), nothing changes.

(function () {
    "use strict";

    // /<prefix>v<version>/<component>/<rest>, where the version is a public release, as
    // tools/docs_site/assemble_versioned_docs.py names its directories.
    var PAGE_PATTERN = /^(.*\/)v(\d+\.\d+\.\d+(?:\.post\d+)?)\/(python|cpp|cli)\/(.*)$/;

    function locate(pathname) {
        var match = pathname.match(PAGE_PATTERN);
        if (!match) {
            return null;
        }
        return {prefix: match[1], version: match[2], component: match[3], rest: match[4]};
    }

    function frontPage(page, record) {
        var components = record.components || ["python"];
        var component = components.indexOf(page.component) >= 0 ? page.component : "python";
        return page.prefix + "v" + record.version + "/" + component + "/";
    }

    function samePage(page, record) {
        return page.prefix + "v" + record.version + "/" + page.component + "/" + page.rest;
    }

    function hasComponent(page, record) {
        return (record.components || []).indexOf(page.component) >= 0;
    }

    // Point each version's link at this same page there, where that page exists.
    function pointAtSamePages(page, entries) {
        entries.forEach(function (entry) {
            if (!hasComponent(page, entry.record)) {
                return;
            }
            var target = samePage(page, entry.record);
            fetch(target, {method: "HEAD"}).then(function (response) {
                if (response.ok) {
                    entry.link.href = target + window.location.hash;
                }
            }).catch(function () {});
        });
    }

    function versionList(page, data, slot) {
        var details = document.createElement("details");
        details.className = "b2-switcher-versions";
        var summary = document.createElement("summary");
        summary.textContent = "Version " + page.version;
        details.appendChild(summary);

        var list = document.createElement("ul");
        var entries = [];
        data.versions.forEach(function (record) {
            var item = document.createElement("li");
            var label = record.version + (record.stable ? " (stable)" : "");
            if (record.version === page.version) {
                var current = document.createElement("span");
                current.setAttribute("aria-current", "true");
                current.textContent = label;
                item.appendChild(current);
            } else {
                var link = document.createElement("a");
                link.href = frontPage(page, record);
                link.textContent = label;
                item.appendChild(link);
                entries.push({record: record, link: link});
            }
            list.appendChild(item);
        });
        var all = document.createElement("li");
        all.className = "b2-switcher-all-versions";
        var allLink = document.createElement("a");
        allLink.href = page.prefix + "versions.html";
        allLink.textContent = "All versions";
        all.appendChild(allLink);
        list.appendChild(all);
        details.appendChild(list);

        var checked = false;
        details.addEventListener("toggle", function () {
            if (details.open && !checked) {
                checked = true;
                pointAtSamePages(page, entries);
            }
        });
        slot.replaceWith(details);
    }

    function start() {
        var page = locate(window.location.pathname);
        if (!page) {
            return;
        }
        var slots = document.querySelectorAll(".b2-switcher .b2-switcher-versions");
        if (slots.length === 0) {
            return;
        }
        fetch(page.prefix + "versions.json").then(function (response) {
            if (!response.ok) {
                throw new Error("no versions.json");
            }
            return response.json();
        }).then(function (data) {
            slots.forEach(function (slot) {
                versionList(page, data, slot);
            });
        }).catch(function () {});
    }

    if (document.readyState === "loading") {
        document.addEventListener("DOMContentLoaded", start);
    } else {
        start();
    }
})();
