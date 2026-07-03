from ase import Atoms

from asdkit.surfaces.bonds import oh_nh_termination_count, surface_site_indices


def _sites(atoms):
    return surface_site_indices(atoms)


def test_imide_bridge_classified_as_bridge_nh():
    # Si-NH-Si: one H on N bridging two Si -> Kim imide bridge, not terminal NH.
    imide = Atoms(["Si", "N", "Si", "H"], positions=[(-1.75, 0, 0), (0, 0, 0.3), (1.75, 0, 0), (0, 0, 1.3)])
    sites = _sites(imide)
    assert 1 in sites.get("bridge_NH", [])
    assert 1 not in sites.get("NH", [])


def test_terminal_secondary_amine_stays_nh():
    # Si-NH(H-cap on N side): N bonded to a single Si + one H -> terminal NH.
    nh = Atoms(["Si", "N", "H", "H", "H", "H"], positions=[(0, 0, 0), (1.75, 0, 0.2), (2.3, 0, 0.9), (-0.9, 0.9, 0), (-0.9, -0.9, 0), (0, 0, -1.5)])
    sites = _sites(nh)
    assert 1 in sites.get("NH", [])
    assert 1 not in sites.get("bridge_NH", [])


def test_primary_amine_is_nh2_not_bridge():
    nh2 = Atoms(["Si", "N", "H", "H"], positions=[(0, 0, 0), (1.75, 0, 0.2), (2.3, 0.7, 0.5), (2.3, -0.7, 0.5)])
    sites = _sites(nh2)
    assert 1 in sites.get("NH2", [])
    assert 1 not in sites.get("bridge_NH", [])


def test_siloxane_bridge_classified():
    silox = Atoms(["Si", "O", "Si"], positions=[(-1.6, 0, 0), (0, 0, 0.3), (1.6, 0, 0)])
    sites = _sites(silox)
    assert 1 in sites.get("siloxane_bridge", [])


def test_bridge_nh_still_counted_as_termination():
    # bridge_NH carries a labile N-H, so it must be bookkept alongside NH in the
    # termination count (keeps survival/density totals stable after the split).
    assert oh_nh_termination_count({"bridge_NH": 3}) == 3
    assert oh_nh_termination_count({"NH": 2, "bridge_NH": 1}) == 3
