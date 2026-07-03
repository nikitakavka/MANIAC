# Paper Figure Style Guide

Use this guide for all deterministic quantitative figures intended for `outputs/figures/` and promoted outputs.

## Visual Identity

- Clean scientific style: white background, high contrast, minimal decoration.
- Colorblind-safe palette with redundant encodings where possible.
- Consistent font sizes, line widths, marker sizes, and panel labels across figures.
- Captions should carry long explanations; panels should carry concise axis labels and legends only.

## Palette

Use Okabe-Ito colors as the default qualitative palette:

| Name | Hex | Suggested use |
|---|---|---|
| blue | `#0072B2` | primary group/model/result |
| vermillion | `#D55E00` | comparator, high-risk, warning |
| teal | `#009E73` | low-risk/safe group, secondary positive |
| sky | `#56B4E9` | secondary group |
| amber | `#E69F00` | highlight/accent |
| purple | `#CC79A7` | tertiary group |
| yellow | `#F0E442` | highlight only; avoid for thin lines |
| black | `#000000` | text/observed points/reference |
| gray | `#666666` | neutral guides/secondary labels |

Recommended semantic mapping:

- Desired or safer class: teal (`#009E73`).
- Undesired, higher-risk, or warning class: vermillion (`#D55E00`).
- Continuous score: use `viridis` or `cividis`; avoid rainbow/jet.
- Model/reference line: black or gray.

## Typography

- Font family: Arial/Helvetica if available; fallback to DejaVu Sans.
- Axis labels: 8-9 pt at final size.
- Tick labels: 7-8 pt.
- Legend text: 7-8 pt.
- Panel labels: 10 pt bold uppercase.
- Use sentence case: `Aromatic centroid distance (Å)`, not all caps.
- Always include units where applicable: `IC50 (nM)`, `pIC50`, `Distance (Å)`.

## Figure Sizes

Use these as defaults:

| Layout | Inches | Use |
|---|---:|---|
| compact | 2.75 × 2.2 | small inset or one simple plot |
| single | 3.50 × 2.7 | one-column figure |
| double | 7.20 × 4.5 | two-column or multi-panel figure |
| square | 3.25 × 3.25 | heatmaps/scatter parity plots |

Keep text readable at final paper size.

## Axes and Lines

- Remove top and right spines for standard statistical plots.
- Use light grid lines only when they aid numeric reading.
- Default line width: 1.2 pt.
- Default marker size: 20-35 pt for scatter, depending on density.
- Use transparency (`alpha=0.4-0.7`) for overplotted points.
- Show actual data points with box/violin/bar summaries when feasible.

## Statistical Graphics

- Prefer distributions with points over bar charts for continuous data.
- State sample size in labels, legend, caption, or annotation.
- Do not add significance markers unless a named statistical test was run in the approved analysis.
- For matched pairs, use thin gray connecting lines and colored endpoints.
- For model performance, include uncertainty or cross-validation split details where available.

## Multi-Panel Figures

- Use bold panel labels: `A`, `B`, `C`, ...
- Align axes and whitespace across panels.
- Keep color semantics consistent across panels.
- Avoid repeated legends; use one shared legend when possible.
- Export as a single assembled figure for the paper, not separate unaligned panels.

## Export Rules

- Save final plots as both PDF and PNG unless there is a reason not to.
- Prefer PDF for paper inclusion; PNG is for quick review.
- Use 300 dpi minimum; 600 dpi for dense plots/heatmaps.
- Use white background, tight bounding boxes, and embedded fonts when possible.
- Write outputs to `outputs/figures/`.

## Common Pitfalls to Avoid

- Rainbow/jet colormaps.
- Unlabeled units or ambiguous transformations.
- Tiny tick labels after resizing.
- Red/green-only contrasts.
- Overstated annotations not supported by analysis.
- Screenshots or non-reproducible figure edits.
