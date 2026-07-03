"""Shared deterministic plotting style for publication-quality figures.

Usage:
    import sys
    from pathlib import Path
    sys.path.append(str(Path('.agents/skills/paper-figure-style/scripts').resolve()))
    from paper_style import apply_paper_style, get_palette, save_paper_figure

    apply_paper_style()
"""

from __future__ import annotations

from pathlib import Path
from string import ascii_uppercase
from typing import Iterable, Mapping, Sequence

MM_PER_INCH = 25.4

# Okabe-Ito colorblind-safe palette.
PALETTE: dict[str, str] = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "teal": "#009E73",
    "sky": "#56B4E9",
    "amber": "#E69F00",
    "purple": "#CC79A7",
    "yellow": "#F0E442",
    "black": "#000000",
    "gray": "#666666",
    "light_gray": "#DDDDDD",
}

SEMANTIC_COLORS: dict[str, str] = {
    "low_risk": PALETTE["teal"],
    "high_risk": PALETTE["vermillion"],
    "medium_risk": PALETTE["amber"],
    "unknown": PALETTE["gray"],
    "model": PALETTE["blue"],
    "reference": PALETTE["black"],
}

FIGURE_SIZES: dict[str, tuple[float, float]] = {
    "compact": (2.75, 2.20),
    "single": (3.50, 2.70),
    "double": (7.20, 4.50),
    "square": (3.25, 3.25),
}


def mm_to_inches(width_mm: float, height_mm: float) -> tuple[float, float]:
    """Convert a figure size from millimetres to inches."""
    return width_mm / MM_PER_INCH, height_mm / MM_PER_INCH


def get_palette(names: Sequence[str] | None = None) -> list[str] | dict[str, str]:
    """Return the default palette or selected named colors.

    If `names` is None, returns a name->hex mapping. Otherwise returns colors in
    the requested order.
    """
    if names is None:
        return dict(PALETTE)
    return [PALETTE[name] for name in names]


def get_semantic_colors() -> dict[str, str]:
    """Return generic semantic colors for deterministic figures."""
    return dict(SEMANTIC_COLORS)


def figure_size(name: str = "single") -> tuple[float, float]:
    """Return a standard figure size in inches."""
    if name not in FIGURE_SIZES:
        raise ValueError(f"Unknown figure size '{name}'. Choose from {sorted(FIGURE_SIZES)}")
    return FIGURE_SIZES[name]


def apply_paper_style(context: str = "paper") -> None:
    """Apply shared matplotlib/seaborn style settings.

    Imports matplotlib/seaborn lazily so this module can be syntax-checked even
    in environments without plotting dependencies.
    """
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    mpl.rcParams.update(
        {
            "figure.dpi": 120,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": PALETTE["black"],
            "axes.linewidth": 0.8,
            "axes.labelsize": 8.5,
            "axes.titlesize": 9,
            "axes.titleweight": "normal",
            "axes.prop_cycle": mpl.cycler(
                color=[
                    PALETTE["blue"],
                    PALETTE["vermillion"],
                    PALETTE["teal"],
                    PALETTE["sky"],
                    PALETTE["amber"],
                    PALETTE["purple"],
                    PALETTE["gray"],
                ]
            ),
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "legend.fontsize": 7.5,
            "legend.frameon": False,
            "legend.handlelength": 1.4,
            "legend.borderaxespad": 0.3,
            "lines.linewidth": 1.2,
            "lines.markersize": 4,
            "patch.linewidth": 0.8,
            "axes.grid": False,
            "grid.color": PALETTE["light_gray"],
            "grid.linewidth": 0.5,
            "grid.alpha": 0.8,
        }
    )

    try:
        import seaborn as sns

        sns.set_theme(context="paper", style="ticks", rc=mpl.rcParams)
        sns.set_palette([PALETTE[k] for k in ["blue", "vermillion", "teal", "sky", "amber", "purple", "gray"]])
    except Exception:
        # Seaborn is optional; matplotlib settings above are sufficient.
        pass

    # Ensure currently active axes get despined only when explicitly requested by caller.
    plt.rcParams.update(mpl.rcParams)


def despine(ax=None, top: bool = True, right: bool = True) -> None:
    """Remove top/right spines from a matplotlib axes."""
    import matplotlib.pyplot as plt

    if ax is None:
        ax = plt.gca()
    if top:
        ax.spines["top"].set_visible(False)
    if right:
        ax.spines["right"].set_visible(False)


def add_panel_labels(
    axes: Iterable,
    labels: Sequence[str] | None = None,
    x: float = -0.12,
    y: float = 1.08,
    fontsize: float = 10,
) -> None:
    """Add bold uppercase panel labels to axes."""
    axes = list(axes)
    if labels is None:
        labels = list(ascii_uppercase[: len(axes)])
    for ax, label in zip(axes, labels):
        ax.text(
            x,
            y,
            label,
            transform=ax.transAxes,
            fontsize=fontsize,
            fontweight="bold",
            va="top",
            ha="left",
        )


def save_paper_figure(
    fig,
    stem: str | Path,
    output_dir: str | Path = "outputs/figures",
    formats: Sequence[str] = ("pdf", "png"),
    dpi: int = 300,
    metadata: Mapping[str, str] | None = None,
) -> list[Path]:
    """Save a figure with standard paper export settings.

    Args:
        fig: matplotlib Figure.
        stem: filename stem, with or without extension.
        output_dir: destination directory.
        formats: output formats, e.g. ("pdf", "png").
        dpi: raster DPI.
        metadata: optional metadata passed to matplotlib where supported.

    Returns:
        List of written paths.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    stem_path = Path(stem)
    base = stem_path.stem if stem_path.suffix else str(stem_path)
    written: list[Path] = []
    for fmt in formats:
        fmt = fmt.lower().lstrip(".")
        path = output_dir / f"{base}.{fmt}"
        save_kwargs = {
            "bbox_inches": "tight",
            "pad_inches": 0.02,
            "facecolor": "white",
            "dpi": dpi,
        }
        if metadata and fmt in {"pdf", "png", "svg"}:
            save_kwargs["metadata"] = dict(metadata)
        fig.savefig(path, **save_kwargs)
        written.append(path)
    return written
