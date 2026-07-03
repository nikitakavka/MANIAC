---
type: dataset
repository: Crystallography Open Database
accession: COD 1011172
title: "Alpha-quartz SiO2 unit cell"
url: "https://www.crystallography.net/cod/1011172.cif"
status: reusable
tags: [unit-cell, sio2, quartz, cod]
---

# COD 1011172 — alpha-quartz SiO2 unit cell

## Why keep this source

This public database CIF is a reusable SiO2 seed for ASDKit surface-generation smoke tests and amorphous-SiO2 workflows.

## Provenance

- Database: Crystallography Open Database.
- COD ID: `1011172`.
- CIF URL: `https://www.crystallography.net/cod/1011172.cif`.
- Search endpoint used: `https://www.crystallography.net/cod/result?text=quartz&el1=Si&el2=O&nel=2&format=json`.
- Access date in fixture metadata: 2026-07-02.

## Files

- Raw database CIF: `data/raw/structures/cod_1011172_alpha_quartz.cif`.
- Processed seed fixture metadata: `data/processed/kim_alpha_quartz_seed/metadata.json`.
- Processed 3×3×2 density-scaled seed: `data/processed/kim_alpha_quartz_seed/kim_sio2_alpha_quartz_cod1011172_3x3x2_density2p2.extxyz`.

## Unit-cell facts from fixture metadata

- Composition: Si3O6.
- Cell parameters: a = 4.913 Å, c = 5.405 Å, alpha = beta = 90°, gamma = 120°.
- Unit-cell density: about 2.65 g/cm3.

## Reuse caveat

The CIF is a crystalline starting seed. Any amorphous or surface structure generated from it must be separately validated and recorded; the database unit cell alone is not an amorphous-surface model.
