#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

from asdkit.surfaces.crystal_seed import build_density_scaled_supercell, build_supercell_from_cod


def main() -> None:
    parser = argparse.ArgumentParser(description="Build a repeated, optionally density-scaled crystal supercell from COD or local CIF.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--cod-id", help="COD id to download, e.g. 1011172")
    group.add_argument("--cif", type=Path, help="Local CIF file")
    parser.add_argument("--repeat", default="1,1,1", help="Supercell repeat, e.g. 3,3,2")
    parser.add_argument("--target-density", type=float, help="Optional target density in g/cm^3")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--label", help="Output filename stem")
    args = parser.parse_args()

    if args.cod_id:
        metadata = build_supercell_from_cod(
            args.cod_id,
            repeat=args.repeat,
            target_density_g_cm3=args.target_density,
            output_dir=args.output_dir,
            label=args.label,
        )
    else:
        metadata = build_density_scaled_supercell(
            args.cif,
            repeat=args.repeat,
            target_density_g_cm3=args.target_density,
            output_dir=args.output_dir,
            label=args.label,
        )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
