# ThetaVerse website build

This directory builds the complete ThetaVerse site with one Sphinx run: the
documentation home, the installation guide, the example dataset, the feature
coverage, the tutorials with the repository-root tutorial collection, the API
reference, the release notes, the developer guide and the community page. No
sibling checkout is required.

From the ThetaVerse checkout, use the Python 3.12 environment that can build
the documentation.

```sh
python -m pip install -e '.[full,docs,test]'
python website/build.py
python -m http.server 8767 --bind 127.0.0.1 --directory website/dist
```

Open http://127.0.0.1:8767/. The home page is `index.html` at the root of
`website/dist`. Pass `--output <folder>` to write the site somewhere else; the
folder must stay inside `website/`.

The build copies `docs/` and the pages of `tutorials/docs/` into a temporary
staging tree, placing the tutorial collection under `docs/tutorials/advanced`,
and redirects the collection's home links to the documentation tutorials index.
The tutorial category pages name the collection pages in `thetaverse:staged`
comment blocks, which the build turns into toctrees. The source folders are
not modified. Sphinx runs once with warnings as errors and with notebook
execution switched off, so every code cell on the site shows the output
committed with its notebook. The finished build replaces `dist/` only after it
succeeded. Rendered notebook assets under `jupyter_execute/` are retained
because the HTML pages reference them.

A page that holds code is published as the executed notebook beside its
Markdown companion. After editing such a page, run
`python docs/_scripts/notebook_pages.py sync --repo . --sandbox <short folder>`
to execute it again and `python docs/_scripts/notebook_pages.py check --repo .`
to confirm that every stored notebook matches its companion.
