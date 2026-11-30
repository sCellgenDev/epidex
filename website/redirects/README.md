# Redirects from the old documentation address

The documentation used to live at
`https://scellgendev.github.io/sCellgen/documentation/workflow.html` (and
`modules.html`), published from the sCellgen repository. It now lives at
<https://scellgendev.github.io/epidex/>, built from `website/` in this
repository.

GitHub Pages cannot send HTTP redirects, so `sCellgen/` holds small HTML
pages to put in place of the old ones. Each forwards to the new site, and
sends an old section link (`workflow.html#prepare-references`) to the page that
now covers that section.

To install them, copy the contents of `sCellgen/` over the root of the
sCellgen repository's Pages source and commit there:

```text
sCellgen/index.html                    -> https://scellgendev.github.io/epidex/
sCellgen/documentation/workflow.html   -> .../epidex/workflow.html (+ per-section targets)
sCellgen/documentation/modules.html    -> .../epidex/modules/index.html (+ per-module targets)
```

`make_redirects.py` regenerates them; edit its anchor maps when a target page
or section is renamed. These files are not part of the documentation build.
