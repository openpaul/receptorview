"""Stamp the page's own files with a build id, so browsers fetch new ones after a deploy.

GitHub Pages sends `cache-control: max-age=600` and offers no way to change it, so a visitor
can run a new page against an old script or WASM for a while. This rewrites the references
between our files (`style.css` -> `style.css?v=<id>` and so on) in place; run it on web/ in CI
just before the upload. Every file is stamped with the same id, so each module is loaded once.
Vendored libraries, models and germline parts are pinned or checked by hash and stay as they are.

    python scripts/stamp_assets.py web <id>
"""
import re
import sys
from pathlib import Path

# (file glob, pattern with the path in group 2, minimum number of matches over all files)
RULES = [
    ("index.html", r'(href=")(style\.css)(")', 1),
    ("index.html", r'(src=")(app\.js)(")', 1),
    # static imports of our own modules (not ./vendor/)
    ("*.js", r'(\bfrom\s+")(\./(?!vendor/)[\w./-]+\.js)(")', 3),
    ("*.js", r'(\bimport\s+")(\./(?!vendor/)[\w./-]+\.js)(")', 1),
    ("*.js", r'(new URL\(")(\./(?:worker|structure-worker)\.js)(")', 2),
    ("*.js", r'(fetch\(")(credits\.json)(")', 1),
    ("pkg/receptorview.js", r"(new URL\(')(receptorview_bg\.wasm)(')", 1),
]


def main(web: Path, stamp: str) -> None:
    counts = [0] * len(RULES)
    for path in sorted(web.rglob("*")):
        rel = path.relative_to(web)
        if rel.parts[0] in ("vendor", "models", "refs") or path.suffix not in (".html", ".js"):
            continue
        text = original = path.read_text()
        for k, (glob, pattern, _) in enumerate(RULES):
            if not (path.match(glob) if "/" not in glob else str(rel) == glob):
                continue
            text, n = re.subn(pattern, lambda m: f"{m[1]}{m[2]}?v={stamp}{m[3]}", text)
            counts[k] += n
        if text != original:
            path.write_text(text)
    for (glob, pattern, least), n in zip(RULES, counts):
        if n < least:
            sys.exit(f"stamp_assets: {glob} {pattern!r} matched {n} times, expected at least {least}")
    print(f"stamped {sum(counts)} references with {stamp}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
