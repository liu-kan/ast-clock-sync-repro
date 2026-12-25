"""Build the offline, subpath-safe Pages site without any external study inputs.

Use render_figures.py in a prepared study to recompute the display snapshots.
"""
from __future__ import annotations

import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from site_plots import PLOTS, check_plots

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
PAGES = ("index.html", "hold.html", "recovery.html")
PLOTLY_SHA = "3b6e15d45dbb7fca5bd2094291e961ddc5472cd887009e6009a56dab668d721f"
LICENSES = ("Plotly-js-MIT.txt", "DejaVu-Sans.txt")


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class PageLinks(HTMLParser):
    """Collect local dependencies, including links between the three pages."""

    def __init__(self):
        super().__init__()
        self.links = set()
        self.scripts = []
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        attr = dict(attrs)
        if "id" in attr:
            if attr["id"] in self.ids:
                raise ValueError("Duplicate element ID: " + attr["id"])
            self.ids.add(attr["id"])
        if tag in ("base", "style") or any(k.startswith("on") for k in attr):
            raise ValueError("Keep styles and handlers in separate local files.")
        if tag == "script":
            if not attr.get("src") or "defer" not in attr or "async" in attr:
                raise ValueError("Use deferred, local scripts in document order.")
            self.scripts.append(attr["src"])
        for name in ("src", "href"):
            url = attr.get(name, "")
            if not url or url.startswith("#") or (tag == "a" and url.startswith("https://")):
                continue
            path = url.split("#")[0]
            if not re.fullmatch(r"[A-Za-z0-9._/-]+", path) or path.startswith("/") or ".." in path.split("/"):
                raise ValueError(f"Expected a local site asset: {url}")
            self.links.add(path)


def inventory(folder: Path) -> dict[str, str]:
    result = {}
    for file in folder.rglob("*"):
        if file.is_symlink():
            raise ValueError(f"Unexpected link: {file}")
        if file.is_file():
            result[file.relative_to(folder).as_posix()] = digest(file)
    return result


def verify_site(folder: Path = DOCS) -> dict[str, str]:
    files = inventory(folder)
    required = {*PAGES, ".nojekyll", "README.md", *(f"plots/{key}.js" for key in PLOTS)}
    for page in PAGES:
        text = (folder / page).read_text(encoding="utf-8")
        if len(text.encode("utf-8")) > 32 * 1024 or "{{" in text or "© 2027 WUST" not in text:
            raise ValueError(f"Expected a small, complete HTML page: {page}")
        doc = PageLinks()
        doc.feed(text)
        doc.close()
        if doc.scripts[:2] != ["vendor/plotly.min.js", "scripts/plots.js"]:
            raise ValueError(f"Missing or out-of-order runtime: {page}")
        required.update(doc.links)
    if set(files) != required:
        raise ValueError(f"Unexpected or missing site files: {sorted(set(files) ^ required)}")
    if files["vendor/plotly.min.js"] != PLOTLY_SHA:
        raise ValueError("Plotly.js differs from the pinned distribution.")
    for name in LICENSES:
        if files[f"vendor/{name}"] != digest(ROOT / "licenses" / name):
            raise ValueError(f"Missing or changed vendor notice: {name}")
    check_plots(folder / "plots")
    return files


def refresh_index(files):
    """Update docs/ entries only. Preserve all other recorded digests."""
    index = ROOT / "analyses/SHA256SUMS"
    records = [line for line in index.read_text(encoding="utf-8").splitlines()
               if not line[66:].startswith("docs/")]
    records.extend(f"{value}  docs/{name}" for name, value in files.items())
    records.sort(key=lambda line: line[66:])
    index.write_text("\n".join(records) + "\n", encoding="utf-8", newline="\n")


def asset_prefix(files, vendor):
    group = {name: value for name, value in files.items()
             if "/" in name and name.startswith("vendor/") == vendor}
    content = json.dumps(group, sort_keys=True).encode()
    return "assets/" + hashlib.sha256(content).hexdigest()[:16] + "/"


def assemble(folder, files):
    """Keep page URLs stable and cache third-party assets separately."""
    project = asset_prefix(files, False)
    vendor = asset_prefix(files, True)

    def path(name):
        if "/" not in name or name not in files:
            return name
        return (vendor if name.startswith("vendor/") else project) + name

    for name in sorted(files):
        source = DOCS / name
        dest = folder / path(name)
        dest.parent.mkdir(parents=True, exist_ok=True)
        if name in PAGES:
            html = source.read_text(encoding="utf-8")
            html = re.sub(r"""((?:src|href)=["'])([^"']+)(["'])""",
                          lambda m: m[1] + path(m[2]) + m[3], html)
            dest.write_text(html, encoding="utf-8", newline="\n")
        else:
            shutil.copyfile(source, dest)

    for page in PAGES:
        doc = PageLinks()
        doc.feed((folder / page).read_text(encoding="utf-8"))
        for link in doc.links:
            if not (folder / link).is_file():
                raise ValueError(f"Broken link in {page}: {link}")
    check_plots(folder / project / "plots")


def publish(out: Path, files):
    """Build first. Replace only unmodified output of this command."""
    if out.is_symlink():
        raise ValueError("The output must not be a symlink.")
    out = out.resolve()
    if out == DOCS or DOCS in out.parents or out in DOCS.parents or ".git" in out.parts:
        raise ValueError("Use a separate output directory outside docs/ and .git/.")
    if out.exists() and not out.is_dir():
        raise ValueError("The output must be a directory.")
    out.parent.mkdir(parents=True, exist_ok=True)
    marker = "site-files.json"
    with TemporaryDirectory(dir=out.parent) as temp:
        stage = Path(temp) / "site"
        stage.mkdir()
        assemble(stage, files)
        manifest = json.dumps(inventory(stage), indent=2, sort_keys=True)
        (stage / marker).write_text(manifest + "\n", encoding="utf-8", newline="\n")
        previous = Path(temp) / "previous"
        if out.exists():
            if any(out.iterdir()):
                old = inventory(out)
                old.pop(marker, None)
                index = out / marker
                if (not set(PAGES).issubset(old) or not index.is_file()
                        or old != json.loads(index.read_text(encoding="utf-8"))):
                    raise ValueError("Output contains other or modified files. Choose a new --out directory.")
            out.rename(previous)
        try:
            stage.rename(out)
        except OSError:
            if previous.exists():
                previous.rename(out)
            raise
    print(f"Built {len(files)} site files and {marker} in {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "build/site", help="Output directory")
    parser.add_argument("--refresh-index", action="store_true", help="Update docs/ release checksums")
    parser.add_argument("--check", action="store_true", help="Check sources without building")
    options = parser.parse_args()
    try:
        files = verify_site()
        if options.refresh_index:
            refresh_index(files)
        if options.check:
            print(f"Verified {len(files)} website sources")
        else:
            publish(options.out, files)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Site build failed: {error}\n")


if __name__ == "__main__":
    main()
