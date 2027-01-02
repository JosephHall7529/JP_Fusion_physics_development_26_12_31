"""Static regression checks for the offline fusion textbook.

Run from any directory: python test/textbook_presentation.py
Optional --manifest accepts a JSON array of tracked paths for sparse checkouts.
"""
from argparse import ArgumentParser
from collections import Counter
from html.parser import HTMLParser
import json
from pathlib import Path, PurePosixPath
import posixpath
import re
from urllib.parse import unquote, urlsplit
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
LAB = Path("laboratory/01_particle_dynamics")
PAGES = [Path("index.HTML")] + [LAB / name for name in (
    "toroidal_orbit.html", "full_orbit.html", "banana_orbit.html",
    "ensemble_transport.html", "thermal_transport.html"
)] + [Path("laboratory/02_collective_dynamics/linear_waves.html"), Path("laboratory/02_collective_dynamics/mhd_waves.html")]
NS = "{http://www.w3.org/1998/Math/MathML}"

class Page(HTMLParser):
    def __init__(self, path):
        super().__init__(convert_charrefs=True)
        self.path = path
        self.ids = Counter()
        self.urls = []
        self.controls = set()
        self.text = (ROOT / path).read_text(encoding="utf-8")
        self.feed(self.text)

    def handle_starttag(self, tag, attrs):
        attr = dict(attrs)
        if "id" in attr:
            self.ids[attr["id"]] += 1
            if tag in {"input", "select", "button", "output"}:
                self.controls.add(attr["id"])
        for key in ("href", "src", "data-frame-src"):
            if key in attr:
                self.urls.append(attr[key])

def main():
    parser = ArgumentParser()
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    tracked = set(json.loads(args.manifest.read_text())) if args.manifest else set()
    pages = {p.as_posix(): Page(p) for p in PAGES}
    formula_count = 0
    link_count = 0
    for path, page in pages.items():
        assert all(c == 1 for c in page.ids.values()), (path, "duplicate IDs")
        assert "textbook.css" in page.text, (path, "shared style missing")
        formulas = re.findall(r"<math\b.*?</math>", page.text, flags=re.S)
        assert formulas, (path, "no equation")
        for formula in formulas:
            root = ET.fromstring(formula)
            assert root.tag == NS + "math", (path, "missing MathML namespace")
            assert root.attrib.get("aria-label"), (path, "missing accessible equation name")
            for t in root.iter():
                if t.tag in {NS + s for s in ("mfrac", "msub", "msup", "munder", "mover")}:
                    assert len(t) == 2, (path, "incorrect MathML child count", t.tag)
                if t.tag in {NS + s for s in ("mi", "mn", "mo", "mtext")}:
                    assert not len(t) and "<mi>" not in (t.text or "") and "<msub>" not in (t.text or ""), (path, "literal markup in token")
            formula_count += 1
        for url in page.urls:
            target = urlsplit(url)
            if target.scheme or target.netloc:
                continue
            dest = posixpath.normpath(posixpath.join(posixpath.dirname(path), unquote(target.path))) if target.path else path
            assert not dest.startswith("../"), (path, "path outside repository", url)
            assert (ROOT / dest).is_file() or dest in tracked, (path, "missing local link", url)
            if target.fragment and dest.lower().endswith(".html"):
                reference = pages.get(dest)
                assert reference and unquote(target.fragment) in reference.ids, (path, "missing anchor", url)
            link_count += 1
    index = pages["index.HTML"]
    assert set(f"chapter-{i}" for i in range(1, 17)) <= set(index.ids)
    chapters = re.findall(r'<section class="chapter" id="chapter-(\d+)">(.*?)</section>', index.text, flags=re.S)
    assert len(chapters) == 16 and all("<math " in body for _, body in chapters)
    inline_figures = re.findall(r'data-frame-src="([^"]+)" data-frame-title="([^"]+)"', index.text)
    assert len(inline_figures) >= 13, "existing activities should retain their in-flow figures"
    from html import unescape
    from urllib.parse import parse_qs
    for url, title in inline_figures:
        query = parse_qs(urlsplit(unescape(url)).query)
        assert title and query.get("embed") == ["1"] and query.get("focus"), url
    assert "reader.js" in index.text
    for page in list(pages.values())[1:]:
        assert "figure-embed.js" in page.text, page.path
    expected = {
        "toroidal_orbit.html": {"r", "n", "az", "p", "play", "restart"},
        "full_orbit.html": {"mode-reduced", "mode-full", "stream", "edrift", "grad", "curv", "progress", "play", "restart", "ablation", "flat-axis"},
        "banana_orbit.html": {"pitch", "speed", "radius", "az", "mirror", "grad", "curv", "run"},
        "ensemble_transport.html": {"case", "start", "end", "time", "play", "angle", "load", "reset"},
        "thermal_transport.html": {"case", "start", "end", "time", "play", "angle", "group", "load", "reset"}
    }
    for name, ids in expected.items():
        assert ids <= pages[(LAB / name).as_posix()].controls, (name, "missing controls")
    assert {"model", "harmonic", "amplitude", "speed", "plasma", "launch", "neighbor", "time", "play", "restart", "angle", "load", "reset"} <= pages["laboratory/02_collective_dynamics/linear_waves.html"].controls
    assert {"theta","cs","va","harmonic","launch","periods","fast","slow","alfven","play","restart","time","angle","colour","load","reset"} <= pages["laboratory/02_collective_dynamics/mhd_waves.html"].controls
    assert (ROOT / "handover.md").is_file() or "handover.md" in tracked
    print(f"Checked {len(pages)} pages, {len(chapters)} chapters, {formula_count} MathML expressions, {link_count} local links, and preserved controls.")

if __name__ == "__main__":
    main()
