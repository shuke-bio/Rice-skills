"""plot_theme.py -- Rice-skills shared Nature-style plotting theme (Python backend).

Title:    Rice-skills Nature-style matplotlib helpers
Description:
    Provides a low-saturation, colorblind-friendly palette and matplotlib
    rcParams that follow Nature-series illustration conventions (Arial 8 pt
    base, bold 9 pt titles, 0.5 pt lines, PDF/TIFF/PNG >=300 dpi output).
    The palette is loaded from config/nature_palette.json so that the Python
    (matplotlib) and R (ggplot2/ComplexHeatmap) backends stay visually
    identical. All code is implemented from scratch; no third-party theme
    source is copied.

Usage:
    from plot_theme import setup_nature_style, save_nature_figure
    setup_nature_style()
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    ...
    save_nature_figure(fig, "results/fig1_pca", width_mm=89, height_mm=70)

Notes:
    - Requires matplotlib >= 3.7 and pillow (for TIFF output).
    - Arial is used when available; DejaVu Sans is the fallback.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")  # headless-safe default; scripts may override before import

import matplotlib.pyplot as plt  # noqa: E402

PALETTE_FILENAME = "nature_palette.json"
PRESET_FILENAME = "plot_presets.json"
CATALOG_FILENAME = "palette_catalog.json"
USER_PALETTE_FILENAME = "user_palette.json"
DEFAULT_FORMATS = ("pdf", "tiff", "png")
_PALETTE_CACHE: dict | None = None
_PRESET_CACHE: dict | None = None


def find_palette(path: str | os.PathLike | None = None) -> Path:
    """Locate the shared palette JSON file.

    Search order: explicit path -> RICE_PALETTE env var -> config/ subfolder of
    the current working directory and its parents (up to 4 levels).

    Args:
        path: Optional explicit path to nature_palette.json.

    Returns:
        Absolute path to the palette file.

    Raises:
        FileNotFoundError: If the palette file cannot be located.
    """
    if path is not None:
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(
                f"Palette file not found: {path}\n"
                "Hint: pass a valid path or leave None to auto-locate config/nature_palette.json."
            )
        return p.resolve()

    env = os.environ.get("RICE_PALETTE", "")
    if env and Path(env).is_file():
        return Path(env).resolve()

    current = Path.cwd()
    for _ in range(5):
        candidate = current / "config" / PALETTE_FILENAME
        if candidate.is_file():
            return candidate.resolve()
        if current.parent == current:
            break
        current = current.parent

    raise FileNotFoundError(
        "Could not locate config/nature_palette.json.\n"
        "Hint: run scripts from the Rice-skills repository root, or set the "
        "RICE_PALETTE environment variable to the absolute JSON path."
    )


def find_presets(path: str | os.PathLike | None = None) -> Path:
    """Locate ``config/plot_presets.json`` (style and plot-type presets)."""
    if path is not None:
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(f"Preset file not found: {path}")
        return p.resolve()
    env = os.environ.get("RICE_PLOT_PRESETS", "")
    if env and Path(env).is_file():
        return Path(env).resolve()
    current = Path.cwd()
    for _ in range(5):
        candidate = current / "config" / PRESET_FILENAME
        if candidate.is_file():
            return candidate.resolve()
        if current.parent == current:
            break
        current = current.parent
    raise FileNotFoundError(
        "Could not locate config/plot_presets.json. Run from the Rice-skills "
        "root or set RICE_PLOT_PRESETS to the JSON path."
    )


def load_presets(path: str | os.PathLike | None = None) -> dict:
    """Load the journal/plot-type preset dictionary."""
    global _PRESET_CACHE
    if path is None and _PRESET_CACHE is not None:
        return _PRESET_CACHE
    with open(find_presets(path), "r", encoding="utf-8") as handle:
        presets = json.load(handle)
    if path is None:
        _PRESET_CACHE = presets
    return presets


def find_catalog(path: str | os.PathLike | None = None) -> Path:
    """Locate config/palette_catalog.json (compact third-party palette index)."""
    if path is not None:
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(f"Palette catalog not found: {path}")
        return p.resolve()
    env = os.environ.get("RICE_PALETTE_CATALOG", "")
    if env and Path(env).is_file():
        return Path(env).resolve()
    current = Path.cwd()
    for _ in range(5):
        candidate = current / "config" / CATALOG_FILENAME
        if candidate.is_file():
            return candidate.resolve()
        if current.parent == current:
            break
        current = current.parent
    raise FileNotFoundError("Could not locate config/palette_catalog.json.")


def load_catalog(path: str | os.PathLike | None = None) -> dict:
    """Load the compact third-party palette/colormap index."""
    with open(find_catalog(path), "r", encoding="utf-8") as handle:
        return json.load(handle)


def _user_palette_path() -> Path | None:
    env = os.environ.get("RICE_USER_PALETTE", "")
    if env and Path(env).is_file():
        return Path(env).resolve()
    current = Path.cwd()
    for _ in range(5):
        candidate = current / "config" / USER_PALETTE_FILENAME
        if candidate.is_file():
            return candidate.resolve()
        if current.parent == current:
            break
        current = current.parent
    return None


def _read_user_palette() -> dict:
    path = _user_palette_path()
    if path is None:
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def _apply_user_override(palette: dict) -> dict:
    """Apply config/user_palette.json (written by palette_picker.py) if present."""
    path = _user_palette_path()
    user = _read_user_palette()
    if path is None or not user:
        return palette
    if user.get("colors"):
        palette["series12"] = list(user["colors"])
    if user.get("semantic"):
        palette.setdefault("semantic", {}).update(user["semantic"])
    palette["_user_palette"] = str(path)
    palette["_user_style"] = user.get("style")
    palette["_user_plot_type"] = user.get("plot_type")
    return palette


def load_palette(path: str | os.PathLike | None = None) -> dict:
    """Load (and cache) the shared palette dictionary.

    A user override at ``config/user_palette.json`` (or ``RICE_USER_PALETTE``)
    replaces the categorical colours and semantic colours without editing the
    repository defaults.
    """
    global _PALETTE_CACHE
    if path is None and _PALETTE_CACHE is not None:
        return _PALETTE_CACHE
    with open(find_palette(path), "r", encoding="utf-8") as handle:
        palette = json.load(handle)
    if path is None:
        palette = _apply_user_override(palette)
        _PALETTE_CACHE = palette
    return palette


def get_style(style: str | None = None) -> dict:
    """Return a named journal style (nature/science/cell/plant/minimal/presentation)."""
    presets = load_presets()
    key = style or presets.get("default_style", "NG")
    key = presets.get("style_aliases", {}).get(key, key)
    styles = presets.get("styles", {})
    if key not in styles:
        raise KeyError(f"Unknown style '{key}'. Available: {', '.join(styles)}")
    return dict(styles[key])


def get_plot_colors(
    plot_type: str | None = None,
    preset: str | None = None,
    n: int | None = None,
) -> list[str]:
    """Return categorical colours for a plot type or named preset."""
    presets = load_presets()
    preset = preset or os.environ.get("RICE_PLOT_PRESET") or None
    user = _read_user_palette()
    if preset is None and user.get("colors"):
        colors = list(user["colors"])
        return colors if n is None else colors[: max(1, n)]
    if preset:
        try:
            cat = load_catalog()
            if preset in cat.get("palettes", {}):
                colors = list(cat["palettes"][preset]["colors"])
                return colors if n is None else colors[: max(1, n)]
            if preset in cat.get("colormaps", {}):
                colors = list(cat["colormaps"][preset]["colors"])
                return colors if n is None else colors[: max(1, n)]
        except Exception:
            pass
    ptype = (plot_type or "default").lower()
    spec = presets.get("plot_types", {}).get(ptype, {})
    key = preset or spec.get("palette") or presets.get("default_palette", "npg")
    if key == "volcano" or key == "manhattan" or key == "enrichment":
        colors = list(spec.get("colors", []))
    elif key in ("heatmap", "spatial"):
        colors = list(spec.get("sequential") or spec.get("colors") or [])
    else:
        colors = list(presets.get("palettes", {}).get(key, []))
    if not colors:
        colors = list(load_palette().get("series12", []))
    return colors if n is None else colors[: max(1, n)]


def mm_to_inch(mm: float) -> float:
    """Convert millimetres to inches."""
    return mm / 25.4


def setup_nature_style(
    style: str | None = None,
    plot_type: str | None = None,
    preset: str | None = None,
    grid: bool | None = None,
) -> dict:
    """Apply a journal-style matplotlib theme.

    Args:
        style: nature/science/cell/plant/minimal/presentation.
        plot_type: volcano/manhattan/heatmap/pca/box/bar/line/scatter/spatial...
        preset: named categorical palette (npg/okabe_ito/science/cell/...).
        grid: override the style's grid setting.

    Returns:
        The palette dictionary (for convenience).
    """
    palette = load_palette()
    user = _read_user_palette()
    if style is None:
        style = os.environ.get("RICE_PLOT_STYLE") or user.get("style")
    if plot_type is None:
        plot_type = os.environ.get("RICE_PLOT_TYPE") or user.get("plot_type")
    if style is None and user.get("style"):
        style = user["style"]
    if plot_type is None and user.get("plot_type"):
        plot_type = user["plot_type"]
    sty = get_style(style)
    if preset is None and user.get("colors"):
        colors = list(user["colors"])
    else:
        colors = get_plot_colors(plot_type=plot_type, preset=preset)
    typo = palette["typography"]
    base = sty.get("base_size_pt", typo["base_size_pt"])
    sans = [sty.get("font_family", typo["font_family"]),
            sty.get("fallback_family", "Helvetica"), "DejaVu Sans"]
    use_grid = sty.get("grid", False) if grid is None else bool(grid)
    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": sans,
        "font.size": base,
        "axes.titlesize": sty.get("title_size_pt", base + 1),
        "axes.titleweight": "bold",
        "axes.labelsize": base,
        "axes.linewidth": sty.get("axis_line_width_pt", typo["axis_line_width_pt"]),
        "axes.edgecolor": "#333333",
        "axes.labelcolor": "#222222",
        "axes.facecolor": "#FFFFFF",
        "axes.grid": use_grid,
        "xtick.labelsize": sty.get("tick_size_pt", typo["tick_size_pt"]),
        "ytick.labelsize": sty.get("tick_size_pt", typo["tick_size_pt"]),
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": sty.get("line_width_pt", typo["line_width_pt"]),
        "ytick.major.width": sty.get("line_width_pt", typo["line_width_pt"]),
        "xtick.major.size": 2.0,
        "ytick.major.size": 2.0,
        "legend.fontsize": sty.get("legend_size_pt", typo["legend_size_pt"]),
        "legend.frameon": False,
        "legend.title_fontsize": sty.get("legend_size_pt", typo["legend_size_pt"]),
        "lines.linewidth": 1.0,
        "lines.markersize": 3.5,
        "grid.linewidth": 0.3,
        "grid.color": "#E6E6E6",
        "figure.facecolor": "#FFFFFF",
        "figure.dpi": 300,
        "savefig.dpi": palette["figure"]["dpi_raster"],
        "savefig.bbox": "tight",
        "savefig.facecolor": "#FFFFFF",
        "savefig.transparent": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.prop_cycle": plt.cycler(color=colors),
        "pdf.fonttype": 42,  # embed TrueType (editable text in PDF)
        "ps.fonttype": 42,
        "svg.fonttype": "none",  # keep text as text in SVG
    }
    plt.rcParams.update(rc)
    palette["_style"] = style or load_presets().get("default_style", "NG")
    palette["_plot_type"] = plot_type or "default"
    palette["_colors"] = colors
    return palette


def nature_palette(
    n: int | None = None,
    plot_type: str | None = None,
    preset: str | None = None,
) -> list[str]:
    """Return categorical colours, optionally selected by plot type/preset."""
    series = get_plot_colors(plot_type=plot_type, preset=preset)
    return series if n is None else series[: max(1, n)]


def group_colors(n: int | None = None) -> list[str]:
    """Return the group palette (5 colours) extended with series12 if needed."""
    palette = load_palette()
    groups = palette["groups5"]
    if n is None or n <= len(groups):
        return groups if n is None else groups[:n]
    extra = [c for c in palette["series12"] if c not in groups]
    return (groups + extra)[:n]


def semantic(name: str) -> str:
    """Return a semantic colour: up/down/not_significant/highlight/reference_line."""
    colors = load_palette()["semantic"]
    if name not in colors:
        raise KeyError(
            f"Unknown semantic colour '{name}'. Available: {', '.join(colors)}"
        )
    return colors[name]


def diverging() -> list[str]:
    """Diverging blue-white-red ramp for correlation heatmaps."""
    return load_palette()["diverging7"]


def sequential() -> list[str]:
    """Sequential single-hue blue ramp for intensity heatmaps."""
    return load_palette()["sequential6"]


def save_nature_figure(
    fig,
    file_stem: str | os.PathLike,
    width_mm: float | None = None,
    height_mm: float | None = None,
    formats: Sequence[str] | None = None,
    style: str | None = None,
    **kwargs,
) -> list[str]:
    """Save a matplotlib figure in Nature-compatible formats.

    Args:
        fig: Matplotlib figure.
        file_stem: Output path without extension.
        width_mm: Figure width in mm (default 89 mm = single column).
        height_mm: Figure height in mm (default 89 mm).
        formats: Output formats (default: pdf, svg, tiff).
        **kwargs: Extra arguments forwarded to ``Figure.savefig``.

    Returns:
        List of saved file paths.
    """
    palette = load_palette()
    figspec = palette["figure"]
    sty = get_style(style)
    w_mm = (sty.get("single_column_mm") or figspec["single_column_mm"]) if width_mm is None else width_mm
    if height_mm is None:
        h_mm = min(w_mm * 0.75, sty.get("max_height_mm", w_mm * 0.75))
    else:
        h_mm = height_mm
    fmts = tuple(f.lower() for f in (formats or DEFAULT_FORMATS))
    stem = Path(file_stem)
    if stem.parent and not stem.parent.exists():
        stem.parent.mkdir(parents=True, exist_ok=True)
    fig.set_size_inches(mm_to_inch(w_mm), mm_to_inch(h_mm))
    saved: list[str] = []
    for fmt in fmts:
        out = stem.with_suffix(f".{fmt}")
        fig.savefig(out, format=fmt, dpi=figspec["dpi_raster"], **kwargs)
        saved.append(str(out))
    return saved
