#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

from asdkit.surfaces.crystal_seed import search_cod_unit_cells


def main() -> None:
    parser = argparse.ArgumentParser(description="Search COD for crystal unit cells.")
    parser.add_argument("--text", help="Text query, e.g. quartz")
    parser.add_argument("--el", action="append", default=[], help="Required element; repeat, e.g. --el Si --el O")
    parser.add_argument("--nel", type=int, help="Exact number of elements")
    parser.add_argument("--formula", help="COD formula query, e.g. 'Si O2'")
    parser.add_argument("--sg", help="Space-group filter")
    parser.add_argument("--a-min", type=float)
    parser.add_argument("--a-max", type=float)
    parser.add_argument("--b-min", type=float)
    parser.add_argument("--b-max", type=float)
    parser.add_argument("--c-min", type=float)
    parser.add_argument("--c-max", type=float)
    parser.add_argument("--gamma-min", type=float)
    parser.add_argument("--gamma-max", type=float)
    parser.add_argument("--max-results", type=int, default=25)
    parser.add_argument("--output", type=Path, help="Optional JSON output path")
    args = parser.parse_args()

    results, audit = search_cod_unit_cells(
        text=args.text,
        elements=args.el,
        nel=args.nel,
        formula=args.formula,
        sg=args.sg,
        a_min=args.a_min,
        a_max=args.a_max,
        b_min=args.b_min,
        b_max=args.b_max,
        c_min=args.c_min,
        c_max=args.c_max,
        gamma_min=args.gamma_min,
        gamma_max=args.gamma_max,
        max_results=args.max_results,
    )
    payload = {"audit": audit, "results": [r.as_dict() for r in results]}
    text = json.dumps(payload, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
