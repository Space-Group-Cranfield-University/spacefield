"""Sphinx configuration: user guide (Markdown) and API reference from the MATLAB help text."""
import re
from pathlib import Path

DOCS = Path(__file__).resolve().parent
SRC = DOCS.parent / "src"

project = "spacefield"
copyright = "Cranfield University"
author = "Antonio D'Anniballe, Leonard Felicetti"
extensions = ["sphinx.ext.autodoc", "sphinxcontrib.matlab", "myst_parser"]
matlab_src_dir = str(SRC)
primary_domain = "mat"
matlab_short_links = True
exclude_patterns = ["_build", "README.md"]
myst_enable_extensions = ["dollarmath"]
html_theme = "furo"
html_title = "spacefield"

MODULES = {
    "astronomy": "Constants, Keplerian elements and target populations",
    "comms": "Ground contact and inter-satellite relays",
    "constellation": "Walker constellations and their sensors",
    "coverage": "Visibility conditions and coverage estimates",
    "estimation": "Measurements and unscented Kalman filter",
    "frames": "Reference frames and rotations",
    "import": "ESA MASTER distributions and satellite catalogues",
    "optics": "Optical sensors, signal-to-noise ratio and limiting magnitude",
    "optimization": "Random searches for constellations and radar networks",
    "performance": "Track, completeness and estimation metrics",
    "propagation": "Orbit propagation and force models",
    "radar": "Radar sensors and ground networks",
    "simulation": "Network simulation",
    "tasking": "Sensor pointing strategies",
    "validation": "Input checks and struct fields",
}
FUNCTIONS = {f.stem: f.parent.name for f in SRC.rglob("*.m") if f.parent.name in MODULES}


def write_api_pages():
    """One page per folder of src; fails if a folder is missing from MODULES."""
    folders = {p.name for p in SRC.iterdir() if p.is_dir() and p.name != "_depr"}
    if folders != set(MODULES):
        raise RuntimeError(f"update MODULES in docs/conf.py: {sorted(folders ^ set(MODULES))}")
    api = DOCS / "api"
    api.mkdir(exist_ok=True)
    for name, title in MODULES.items():
        heading = f"{name}: {title}"
        lines = [heading, "=" * len(heading), ""]
        for function in sorted((f for f, m in FUNCTIONS.items() if m == name), key=str.lower):
            lines += [function, "-" * len(function), "", f".. mat:autofunction:: {name}.{function}", ""]
        page = api / f"{name}.rst"
        text = "\n".join(lines)
        if not page.exists() or page.read_text(encoding="utf-8") != text:
            page.write_text(text, encoding="utf-8")


def format_help(app, what, name, obj, options, lines):
    """MATLAB help text -> reST: summary, then one literal block per section, links for "See also"."""
    text = "\n".join(lines).strip("\n")
    if not text:
        return
    head, _, body = text.partition("\n\n")
    summary = re.sub(r"^\s*\w+\s+", "", " ".join(head.split()), count=1)
    out = [re.sub(r"([*`|_\\])", r"\\\1", summary), ""]
    body, _, see = body.partition("See also")
    block = []

    def flush():
        while block and not block[-1].strip():
            block.pop()
        while block and not block[0].strip():
            block.pop(0)
        if block:
            indent = min(len(l) - len(l.lstrip()) for l in block if l.strip())
            out.extend(["::", "", *("    " + l[indent:] for l in block), ""])
        block.clear()

    for line in body.split("\n"):
        section = re.fullmatch(r"\s{0,3}([A-Z][A-Za-z ]+(?: \([^)]*\))?):", line)
        if section:
            flush()
            out.extend([f"**{section.group(1)}**", ""])
        else:
            block.append(line)
    flush()
    if see:
        names = re.findall(r"[A-Za-z]\w+", see)
        out += ["**See also** " + ", ".join(f":mat:func:`{n}`" if n in FUNCTIONS else f"``{n}``" for n in names), ""]
    lines[:] = out


def setup(app):
    write_api_pages()
    app.connect("autodoc-process-docstring", format_help)
