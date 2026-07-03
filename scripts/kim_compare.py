"""Reproduce the fixed screening-regression benchmark on MLIP-relaxed inputs.

This compatibility entry point intentionally uses the checked-in benchmark data files:

- ``data/processed/kim_mace_amorphous/sio2_mace_relaxed.extxyz``
- ``data/processed/kim_mace_amorphous/sinx_mace_relaxed.extxyz``

The current ASDKit default ``screen-inhibitors`` filters to inhibitor-role
records.  This regression benchmark intentionally includes precursor controls such
as BDEAS, DIPAS, and TDMAS.  Therefore this script explicitly sets
``candidate_roles=()`` and disables forced anchor insertion so the candidate set
matches the fixed reference run.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from ase.io import read

from asdkit.candidates.rules import EXAMPLE_CANDIDATES, candidates_from_csv
from asdkit.core.ledger import sha256_json
from asdkit.core.schemas import SurfaceReport
from asdkit.energetics.inhibitor_screen import ScreenConfig, screen_inhibitors_record
from asdkit.surfaces.atomistic import REACTIVE_KINDS, extract_representative_clusters_record
from asdkit.surfaces.bonds import nearest_neighbor_spacing_stats_A, site_class_counts, surface_site_indices

DEFAULT_GS = Path("data/processed/kim_mace_amorphous/sio2_mace_relaxed.extxyz")
DEFAULT_NGS = Path("data/processed/kim_mace_amorphous/sinx_mace_relaxed.extxyz")
DEFAULT_CLUSTER_DIR = Path("state/kim_compare/clusters")


def make_report(path: str | Path, material: str) -> SurfaceReport:
    path = Path(path)
    atoms = read(path)
    cell = atoms.cell.array
    area = float(np.linalg.norm(np.cross(cell[0], cell[1]))) / 100.0
    counts = site_class_counts(atoms)
    # The legacy screening workflow divided counts by both exposed slab faces.
    densities = {k: v / (2 * area) for k, v in counts.items()}
    indices = [i for k in REACTIVE_KINDS for i in surface_site_indices(atoms).get(k, [])]
    spacing = nearest_neighbor_spacing_stats_A(atoms, indices) if len(indices) > 1 else {"min": None, "mean": None, "median": None}
    return SurfaceReport(
        surface_hash=sha256_json({"p": str(path)})[:16],
        structure_hash=sha256_json({"s": str(path)})[:16],
        material=material,  # type: ignore[arg-type]
        structure_path=str(path),
        slab_area_nm2=area,
        total_site_density_nm2=sum(densities.get(k, 0.0) for k in REACTIVE_KINDS),
        site_class_counts=counts,
        site_class_densities_nm2=densities,
        nearest_neighbor_spacing_stats_A=spacing,
    )


def run_compare(args: argparse.Namespace):
    candidates = candidates_from_csv(args.csv) if args.csv else EXAMPLE_CANDIDATES
    gs_report = make_report(args.gs, "a-SiO2")
    ngs_report = make_report(args.ngs, "a-SiNx")
    cluster_root = Path(args.cluster_dir)
    gs_clusters = extract_representative_clusters_record(gs_report, output_dir=cluster_root / "gs").outputs["representative_clusters"]
    ngs_clusters = extract_representative_clusters_record(ngs_report, output_dir=cluster_root / "ngs").outputs["representative_clusters"]
    print("GS clusters:", list(gs_clusters))
    print("NGS clusters:", list(ngs_clusters))

    surface_input = {
        "GS": {"material": "a-SiO2", "surface_hash": gs_report.surface_hash, "clusters": gs_clusters, "site_densities_nm2": gs_report.site_class_densities_nm2},
        "NGS": {"material": "a-SiNx", "surface_hash": ngs_report.surface_hash, "clusters": ngs_clusters, "site_densities_nm2": ngs_report.site_class_densities_nm2},
    }
    cfg = ScreenConfig(
        top_n=args.top_n,
        n_images=args.n_images,
        barrier_mode=args.barrier_mode,
        refine_top_k=args.refine_top_k,
        candidate_roles=(),
        anchor_candidate_ids=(),
    )
    return screen_inhibitors_record(candidates, surface_input, cfg=cfg)


def print_record(rec, barrier_mode: str) -> None:
    print(f"\n=== VERDICTS (ranked) [barrier_mode={barrier_mode}, refined={rec.outputs.get('reaction_path_sites_refined', 0)}] ===")
    for verdict in rec.outputs["selectivity_verdicts"]:
        print(
            f"{verdict['candidate_id']:7s} selective={verdict['selective']!s:5s} "
            f"reacts_NGS={verdict['reacts_on_NGS']!s:5s} inert_GS={verdict['inert_on_GS']!s:5s} "
            f"margin={verdict['selectivity_margin_eV']:+.2f}"
        )
        for site_record in verdict["gs"]["site_records"] + verdict["ngs"]["site_records"]:
            energetics = site_record["energetics"]
            d_er = "None" if energetics["delta_Er_eV"] is None else f"{energetics['delta_Er_eV']:+.2f}"
            ea = "None" if energetics["Ea_proxy_eV"] is None else f"{energetics['Ea_proxy_eV']:.2f}"
            gate = "REACT" if (site_record["thermo_gate_pass"] and site_record["kinetic_gate_pass"]) else "  -  "
            print(
                f"        {site_record['surface_role']:3s} {site_record['site_kind']:15s} "
                f"dEr={d_er:6s} Ea={ea:5s} {gate}  [{energetics['barrier_method']}]"
            )

    print("\n=== Kim anchors ===")
    for check in rec.outputs["anchor_checks"]:
        print(f"  {check['name']}: {'PASS' if check['passed'] else 'FAIL'} — {check['message']}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gs", default=str(DEFAULT_GS), help="GS SiO2 benchmark surface")
    parser.add_argument("--ngs", default=str(DEFAULT_NGS), help="NGS SiNx benchmark surface")
    parser.add_argument("--cluster-dir", default=str(DEFAULT_CLUSTER_DIR), help="cluster extraction directory")
    parser.add_argument("--barrier-mode", default="auto", choices=["auto", "reaction_path"])
    parser.add_argument("--refine-top-k", type=int, default=4)
    parser.add_argument("--csv", default=None, help="candidate CSV; omit for EXAMPLE_CANDIDATES")
    parser.add_argument("--top-n", type=int, default=8)
    parser.add_argument("--n-images", type=int, default=6)
    args = parser.parse_args()
    rec = run_compare(args)
    print_record(rec, args.barrier_mode)


if __name__ == "__main__":
    main()
