# ADR 0160: Named palettes and richer notebook themes

* Status: accepted
* Date: 2026-09-15

## Context

The plotting layer shipped one colour-blind Okabe–Ito categorical family of
eight hues. That is the right publication default (gallery contrast evidence
and redundant hatch encodings depend on it). Microbiome composition plots
routinely show more than eight taxa. Notebooks need named hue families, a
28-colour qualitative set, and a `palplot` / `style` preview without replacing
the analysis object.

ThetaVerse keeps its own visual identity. The useful pattern is the
*catalogue*: named palettes, opt-in richer themes, and explicit colour mapping
for common phylum labels.

## Decision

Add `thetaverse.pl._palette` with public helpers on `thetaverse.pl`:

* named palettes (`okabe`, `sc` / `palette_28`, `tol` / `nature`, hue
  families, `palette_56`) built from Okabe–Ito, Paul Tol, and Matplotlib
  `tab20` / `tab20b`;
* `get_palette`, `list_palettes`, `palplot`, and `phylum_colors`;
* `notebook` and `nature` themes that use the longer families;
* `style()` writes matplotlib rcParams.

`publication` / `colorblind` stay on Okabe–Ito. `resolve_colors` resolves
named palettes before seaborn names. Default composition figures are
unchanged unless the caller passes `palette=` or `theme="notebook"`.

## Consequences

* Many-taxon stacked bars can use 28 distinct hues without cycling the
  colour-blind eight.
* Gallery SVG hashes and WCAG text-contrast evidence remain tied to the
  publication theme.
* Matplotlib is still lazy; palette *data* imports without a plotting stack.

**Deliberately not done.** Spatially aware colour assignment (Spaco) is a
later, optional extra — not a spec for `pp` / `tl` / `pl`.
