## docs/conf.py — Sphinx configuration for frames

import re
from pathlib import Path

_frames_header = Path(__file__).resolve().parents[1] / "include" / "frames.hpp"
_frames_match = re.search(
    r'FRAMES_VERSION\s+"([^"]+)"',
    _frames_header.read_text(encoding="utf-8"),
)
if _frames_match is None:
    raise RuntimeError("FRAMES_VERSION not found in include/frames.hpp")
frames_version = _frames_match.group(1)

project   = "frames"
copyright = "2026, Ludovic Andrieux"
author    = "Ludovic Andrieux"
version   = ".".join(frames_version.split(".")[:2])
release   = frames_version

extensions = [
    "breathe",
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
    "sphinx_rtd_theme",
]

myst_enable_extensions = ["colon_fence", "deflist", "substitution"]
myst_substitutions = {"frames_version": frames_version}
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}

breathe_projects        = {"frames": "../doxygen/xml"}
breathe_default_project = "frames"

html_theme = "sphinx_rtd_theme"
html_theme_options = {
    "navigation_depth": 4,
    "collapse_navigation": False,
    "titles_only": False,
}
html_static_path = ["../assets"]
html_logo = "../assets/logo.png"
html_favicon = "../assets/icon.png"

exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]