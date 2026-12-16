# ThetaVerse website build

This directory builds a documentation-style project overview together with the
main Sphinx documentation and the repository-root task tutorials. The default
tutorial source is the `tutorials/` directory in this checkout; no sibling
checkout is required.

From the ThetaVerse checkout, use the Python 3.12 environment that can build the
documentation and tutorials.

```sh
python -m pip install -e '.[full,docs,test]'
python website/build.py
python -m http.server 8767 --bind 127.0.0.1 --directory website/dist
```

Open http://127.0.0.1:8767/. The landing page and the two Sphinx sites share the
section map in `docs/_navigation.py`. The task collection remains available under
`tutorials/`. If another tutorial checkout is used, pass
`--tutorials <path-to-tutorial-checkout>`; it must contain both `docs/` and `data/`.

The build runs Sphinx with strict warning checks. The main documentation is
built without notebook execution; the task tutorial build uses its own
configuration. Generated files are written to a temporary `.build/`
directory and atomically replace `dist/` only after both builds succeed.
Sphinx doctree caches are removed before publication; rendered notebook assets
under `jupyter_execute/` are retained because the HTML pages reference them.
