---
name: paper-figure-style
description: Create or restyle deterministic paper figures with the repository's shared matplotlib/seaborn style, colorblind-safe palette, panel labels, sizing, and export settings. Use whenever asked to plot, chart, visualize, make a figure/table graphic, or prepare paper-ready outputs. Do not use for AI-generated images or schematic generation.
---

# Paper Figure Style

## Contract

Use this skill whenever an approved modeling/figures task requires a plot or paper-ready visual. The goal is that all quantitative figures in `outputs/figures/` share the same visual language.

This skill is for deterministic plots from data/code only. Do not generate AI images, decorative art, or non-reproducible schematics.

## Phase Boundary

- Use only after the user explicitly approves modeling/figures or asks to plot/visualize an already-approved result.
- Do not run literature search, create hypotheses, edit the KB, or write report/manuscript prose.
- Save final figures under `outputs/figures/` unless the user requests a different path.
- Make figure generation reproducible: record input data, script/command, key parameters, and output paths in chat or a nearby audit note.

## Required Style

Read `references/style-guide.md` before making or restyling figures.

Use `scripts/paper_style.py` for shared settings when plotting in Python:

```python
import sys
from pathlib import Path
sys.path.append(str(Path('.agents/skills/paper-figure-style/scripts').resolve()))
from paper_style import apply_paper_style, get_palette, save_paper_figure, add_panel_labels

apply_paper_style()
palette = get_palette()
```

## Workflow

1. **Confirm phase and inputs.** Verify that figure generation is approved and that input data/results already exist or are allowed to be created in the current phase.
2. **Choose figure type.** Match plot type to the scientific claim: scatter/regression, box/violin with points, histogram/density, heatmap, ROC/PR, paired line/matched pairs, or multi-panel summary.
3. **Apply style first.** Import and call `apply_paper_style()` before plotting. Use `get_palette()` or named colors from the style guide.
4. **Make labels scientific.** Include units, assay/source labels, sample sizes where useful, and concise legends. Avoid title text when a caption will explain the panel.
5. **Use accessible encodings.** Use colorblind-safe colors plus shape/line style when groups must remain distinguishable in grayscale.
6. **Export consistently.** Use `save_paper_figure(fig, stem, output_dir='outputs/figures')`, saving vector PDF plus high-resolution PNG by default.
7. **Report provenance.** In the final handoff, state the data/source, plotting command/script, style skill used, and generated file paths.

## Defaults

- Font: Arial/Helvetica if available; fallback to DejaVu Sans.
- Palette: Okabe-Ito colorblind-safe palette.
- Background: white; no chart junk; no top/right spines for standard axes.
- Figure sizes: single-column 89 mm, double-column 183 mm, compact 70 mm.
- Exports: PDF and PNG, 300 dpi minimum; 600 dpi for dense raster exports.
- Panel labels: bold uppercase `A`, `B`, `C`, ... at the upper-left.

## Stop Conditions

Stop and ask before plotting if:

- the request would cross from hypothesis/evidence phase into modeling/figures;
- source data are missing and creating them would require a new phase;
- the requested visual would require AI-generated imagery;
- the figure would encode unsupported scientific claims.

## Output Handoff

End figure work with:

```text
Figure phase completed.
Style used: `paper-figure-style`.
Outputs:
- `outputs/figures/<name>.pdf`
- `outputs/figures/<name>.png`
Reproducibility:
- Input data:
- Script/command:
- Key plotting parameters:
Limitations:
```
