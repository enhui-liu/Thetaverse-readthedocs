"""Single source of truth for the ThetaVerse site section taxonomy."""

from __future__ import annotations

NAV_ITEMS: tuple[dict[str, str | tuple[str, ...]], ...] = (
    {
        "label": "Overview",
        "docname": "index",
        "description": "Understand the framework and choose a route.",
        "match_prefixes": ("index",),
    },
    {
        "label": "Getting started",
        "docname": "get_started/index",
        "description": "Install the checkout, run a first analysis or recover from setup errors.",
        "match_prefixes": ("get_started", "install", "troubleshooting"),
    },
    {
        "label": "Tutorials",
        "docname": "tutorials/index",
        "description": "Follow the MAG report-to-bundle path or browse another task.",
        "match_prefixes": ("tutorials",),
    },
    {
        "label": "How-to guides",
        "docname": "usage/index",
        "description": "Find input contracts, transformations, figures and integration recipes.",
        "match_prefixes": ("usage", "ecosystem"),
    },
    {
        "label": "API reference",
        "docname": "api/index",
        "description": "Look up namespaces, readers, adapters and capability state.",
        "match_prefixes": ("api",),
    },
    {
        "label": "Development",
        "docname": "developer/index",
        "description": "Inspect evidence limits, release records, community and changelog.",
        "match_prefixes": (
            "developer",
            "community",
            "changelog",
            "external_resources",
            "design",
        ),
    },
)

# The first screen leads on research tasks, the way a reader actually arrives,
# while the six items above stay the stable sidebar, topbar and cross-site map.
# Every docname here is a real built page, so the table never points at a stub.
# The archived-case description carries a {{CASE_SUMMARY}} token that
# website/build.py fills from the checksum-bound projection fixture, so the
# numbers on the landing are verified, not typed.
HOMEPAGE_TRACKS: tuple[dict[str, str], ...] = (
    {
        "label": "MAG report to bundle",
        "docname": "tutorials/mag/index",
        "description": (
            "Screen MAG quality, map taxonomy and retained-MAG abundance, relate "
            "annotation and reload the project as one bundle."
        ),
    },
    {
        "label": "Sample and community analysis",
        "docname": "usage/applications/community",
        "description": (
            "Run diversity, ordination and differential abundance on a single "
            "feature table with the unit and axis kept explicit."
        ),
    },
    {
        "label": "Multi-assay projects",
        "docname": "usage/objects",
        "description": (
            "Keep several assays over one sample space connected through typed "
            "entities, relations and provenance."
        ),
    },
    {
        "label": "Archived public MAG case",
        "docname": "tutorials/mag/05-public-mag-case",
        "description": "{{CASE_SUMMARY}}",
    },
    {
        "label": "How-to guides",
        "docname": "usage/index",
        "description": (
            "Find input contracts, transformations, figures, integration recipes "
            "and the evidence rules that bound a claim."
        ),
    },
    {
        "label": "API reference",
        "docname": "api/index",
        "description": (
            "Look up namespaces, readers, adapters and machine-readable capability "
            "state organised by task."
        ),
    },
)
