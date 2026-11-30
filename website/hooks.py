"""MkDocs hooks: the Developers tab is local only.

The pages in docs/dev/ are git-ignored, so the published site (built by
GitHub Actions from a clean checkout) never has them. A local checkout that
has them shows them as a third tab, "Developers", whose navigation is read
from docs/dev/.nav.yml (a dot file, so MkDocs does not publish it).

With the pages absent, or with EPIDEX_DOCS_PUBLIC=1 set to preview exactly
what is published, every link from the other pages into dev/ is turned into
plain text, so the strict build does not fail on links that only exist
locally.
"""
import os
import re
from pathlib import Path

import yaml

DEV = "dev"
_included = False

# [text](dev/x.md#a) or [text](../dev/x.md), the forms the pages use
_TARGET = r"\[[^\]]+\]\((?:\.\./)*" + DEV + r"/[^)\s]*\)"
LINK = re.compile(r"\[([^\]]+)\]\((?:\.\./)*" + DEV + r"/[^)\s]*\)")
# What only points the reader into dev/ is dropped rather than unlinked:
# "([x](dev/..))" asides, and "See [x](dev/..)." / "see [x](dev/..) for why
# ..." clauses, also when "See" and the link are on different lines.
PAREN = re.compile(r"\s*\((?:[Ss]ee\s+)?" + _TARGET + r"[^()]*\)")
SEE = re.compile(r"(\s*(?:—|,)\s*|\s+|^)[Ss]ee\s+(?:also\s+)?(?:the\s+)?" + _TARGET
                 + r"[^.|\n)]*(\.(?=\s|$))?", re.MULTILINE)


def _drop_see(match):
    """A "see ..." clause goes; a full stop that ended the sentence stays
    when the clause hung off it (", see x." / "— see x.")."""
    lead, stop = match.group(1), match.group(2)
    if stop and lead.strip() in ("—", ","):
        return "."
    return "" if stop or lead.strip() else lead


def on_config(config, **kwargs):
    global _included
    nav_file = Path(config["docs_dir"]) / DEV / ".nav.yml"
    public = os.environ.get("EPIDEX_DOCS_PUBLIC", "") not in ("", "0", "false")
    _included = nav_file.exists() and not public
    if _included:
        with open(nav_file, encoding="utf-8") as handle:
            config["nav"].append({"Developers": yaml.safe_load(handle)})
    return config


def on_files(files, config, **kwargs):
    if not _included:
        for page in [f for f in files if f.src_uri.startswith(DEV + "/")]:
            files.remove(page)
    return files


def on_page_markdown(markdown, page, config, files, **kwargs):
    if _included:
        return markdown
    markdown = PAREN.sub("", markdown)
    markdown = SEE.sub(_drop_see, markdown)
    return LINK.sub(r"\1", markdown)
