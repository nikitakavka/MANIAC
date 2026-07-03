---
cite_key: kim2025computational
title: "A Computational Study for Screening High-Selectivity Inhibitors in Area-Selective Atomic Layer Deposition on Amorphous Surfaces"
authors: ["Gijin Kim", "Purun-hanul Kim", "Suk Gyu Hahm", "Myongjong Kwon", "Byungha Park", "Changho Hong", "Seungwu Han"]
year: 2025
venue: arXiv
arxiv_id: "2510.17356v1"
url: "https://arxiv.org/pdf/2510.17356v1"
status: read
tags: [as-ald, amorphous-surface, dft, inhibitor-screening]
---

# Kim et al. 2025 — computational screening of AS-ALD inhibitors on amorphous surfaces

**BibTeX.** `@kim2025computational` — cite from `kb/references.bib`.

## Why keep this source

Kim et al. provide a compact prior-art anchor for ASDKit: amorphous SiO2/SiN surface generation, reactive-site enumeration, and inhibitor energetics for area-selective ALD.

## Method facts extracted

- DFT workflow: VASP with PBE+D3(BJ), reaction energies, and CI-NEB barriers.
- a-SiO2 model: alpha-quartz-derived Si54O108 supercell, density target 2.2 g/cm3, high-temperature melt/quench, cleavage, passivation, anneal, quench, relaxation.
- a-SiNx/SiON-like model: beta-Si3N4-derived Si72O8N80 composition with O included to mimic PECVD SiON, density target 2.6 g/cm3, analogous melt/quench and surface-conditioning workflow.
- Site classes: SiO2 terminal/vicinal silanols and siloxane bridges; SiN/SiON terminal amines/imines and N-containing bridge motifs.
- Example inhibitors/controls include DMATMS and ETS.

## Key reusable findings

- Amorphous surfaces can expose terminal reactive sites with substantially different barriers than crystalline proxies.
- Computed SiO2 silanol density is higher than the commonly cited accessible experimental silanol density, so accessibility and total density should be separated.
- SiN/SiON NH/NH2 densities are less experimentally anchored and should be reported with explicit uncertainty.
- Terminal-site energetics and bridge-site behavior should be interpreted separately.

## Limitations

- Only a small inhibitor set was studied.
- Nitride/oxynitride site-density assumptions are uncertain.
- Published article/SI should not be treated as providing raw reusable surface structures unless those files are independently retrieved.
- ASDKit fixed fixtures are regression/proxy inputs, not exact reproduction of all original calculations.
