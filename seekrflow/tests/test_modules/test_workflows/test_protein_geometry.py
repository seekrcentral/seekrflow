"""
Tests for seekrflow/modules/workflows/protein_geometry.py
"""

import math

import mdtraj
import numpy as np

import seekrflow.modules.workflows.protein_geometry as protein_geometry


def _atom(name, element):
    return (name, element)


def _trajectory(chains, xyz):
    topology = mdtraj.Topology()
    for chain_id, residues in chains:
        chain = topology.add_chain(chain_id=chain_id)
        for resname, res_seq, atoms in residues:
            residue = topology.add_residue(resname, chain, resSeq=res_seq)
            for atom_name, element in atoms:
                topology.add_atom(atom_name, element, residue)
    return mdtraj.Trajectory(np.asarray(xyz, dtype=np.float32), topology)


def _heavy_atoms():
    return [
        _atom("N", mdtraj.element.nitrogen),
        _atom("CA", mdtraj.element.carbon),
        _atom("C", mdtraj.element.carbon),
        _atom("CB", mdtraj.element.carbon),
    ]


def _l_ca_positions(origin):
    """N, CA, C, CB for an ideal L amino acid. CA sits at ``origin``."""
    bond = 0.15
    radial = math.sqrt(8.0 / 9.0) * bond
    z = -bond / 3.0
    carbon = origin + np.array([radial, 0.0, z])
    beta = origin + np.array([
        radial * math.cos(-2.0 * math.pi / 3.0),
        radial * math.sin(-2.0 * math.pi / 3.0),
        z])
    nitrogen = origin + np.array([
        radial * math.cos(2.0 * math.pi / 3.0),
        radial * math.sin(2.0 * math.pi / 3.0),
        z])
    return [nitrogen, origin, carbon, beta]


def _names(traj, indices):
    return [traj.topology.atom(index).name for index in indices]


def test_chirality_target_is_the_ideal_tetrahedral_improper():
    assert protein_geometry.CHIRALITY_THETA0 == math.atan(math.sqrt(2) / 2)
    np.testing.assert_allclose(
        math.degrees(protein_geometry.CHIRALITY_THETA0),
        35.264389682754654)
    assert protein_geometry.TRANS_PEPTIDE_THETA0 == math.pi


def test_l_and_inverted_ca_centers_are_both_selected(capsys):
    l_positions = _l_ca_positions(np.zeros(3))
    d_positions = [
        np.array([point[0], -point[1], point[2]]) + np.array([2.0, 0.0, 0.0])
        for point in l_positions]
    traj = _trajectory(
        [
            ("A", [("ALA", 1, _heavy_atoms())]),
            ("B", [("ALA", 2, _heavy_atoms())]),
        ],
        [l_positions + d_positions],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["ca_chirality"]) == 2
    assert result["cb_chirality"] == []
    assert result["trans_peptide"] == []
    assert _names(traj, result["ca_chirality"][0]) == ["CA", "N", "C", "CB"]
    assert _names(traj, result["ca_chirality"][1]) == ["CA", "N", "C", "CB"]
    theta_l = protein_geometry._dihedral_radians(
        traj.xyz[0], result["ca_chirality"][0])
    theta_d = protein_geometry._dihedral_radians(
        traj.xyz[0], result["ca_chirality"][1])
    np.testing.assert_allclose(
        theta_l, protein_geometry.CHIRALITY_THETA0, atol=1e-3)
    assert theta_d < 0.0
    assert "WARNING: inverted Cα chirality" in capsys.readouterr().out


def test_glycine_and_a_missing_beta_carbon_are_skipped():
    atoms_without_cb = _heavy_atoms()[:3]
    traj = _trajectory(
        [
            ("A", [("GLY", 1, atoms_without_cb)]),
            ("B", [("ALA", 2, atoms_without_cb)]),
        ],
        np.zeros((1, 6, 3)),
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert result["ca_chirality"] == []
    assert result["cb_chirality"] == []
    assert result["trans_peptide"] == []


def test_thr_and_ile_cb_atom_order():
    bond = 0.15
    radial = math.sqrt(8.0 / 9.0) * bond
    z = -bond / 3.0

    def _placed(phi_deg):
        phi = math.radians(phi_deg)
        return np.array([
            radial * math.cos(phi), radial * math.sin(phi), z])

    # Correct Thr/Ile Cβ: dihedral (CB, CA, substituent, CG2) is +35.264°.
    # N and C are present so the residue is complete; they are not the CB test.
    shared = {
        "N": np.array([0.30, 0.20, 0.10]),
        "CA": _placed(120.0),
        "C": np.array([0.30, -0.20, 0.10]),
        "CB": np.zeros(3),
        "CG2": _placed(240.0),
    }
    cases = [
        ("THR", ["OG1"], _placed(0.0), ["CB", "CA", "OG1", "CG2"]),
        ("ILE", ["CG1"], _placed(0.0), ["CB", "CA", "CG1", "CG2"]),
    ]
    for resname, extra_names, extra_position, expected in cases:
        names = ["N", "CA", "C", "CB", *extra_names, "CG2"]
        elements = [
            mdtraj.element.nitrogen,
            mdtraj.element.carbon,
            mdtraj.element.carbon,
            mdtraj.element.carbon,
            mdtraj.element.oxygen if extra_names == ["OG1"]
            else mdtraj.element.carbon,
            mdtraj.element.carbon,
        ]
        positions = [
            shared["N"], shared["CA"], shared["C"], shared["CB"],
            extra_position, shared["CG2"]]
        traj = _trajectory(
            [("A", [(resname, 1, list(zip(names, elements)))])],
            [positions],
        )
        result = protein_geometry.identify_protein_stereo_torsions(traj)
        assert len(result["ca_chirality"]) == 1
        assert len(result["cb_chirality"]) == 1
        assert _names(traj, result["cb_chirality"][0]) == expected
        theta = protein_geometry._dihedral_radians(
            traj.xyz[0], result["cb_chirality"][0])
        np.testing.assert_allclose(
            theta, protein_geometry.CHIRALITY_THETA0, atol=1e-3)


def _l_beta(ca, nitrogen, carbon):
    """CB on the L side of a fixed N–CA–C plane."""
    n_vec = nitrogen - ca
    c_vec = carbon - ca
    normal = np.cross(n_vec, c_vec)
    normal = normal / np.linalg.norm(normal)
    midpoint = n_vec / np.linalg.norm(n_vec) + c_vec / np.linalg.norm(c_vec)
    in_plane = -midpoint
    in_plane = in_plane / np.linalg.norm(in_plane) * 0.12
    return ca + in_plane + normal * 0.08


def _peptide_positions(separation, cis):
    ca_i = np.array([-0.12, 0.10, 0.0])
    c_i = np.zeros(3)
    n_j = np.array([separation, 0.0, 0.0])
    y = 0.10 if cis else -0.10
    ca_j = np.array([separation + 0.12, y, 0.0])
    n_i = ca_i + np.array([0.0, 0.0, 0.10])
    c_j = ca_j + np.array([0.10, 0.0, 0.05])
    cb_i = _l_beta(ca_i, n_i, c_i)
    cb_j = _l_beta(ca_j, n_j, c_j)
    return [n_i, ca_i, c_i, cb_i, n_j, ca_j, c_j, cb_j]


def _shift(positions, offset):
    return [point + offset for point in positions]


def test_peptide_bonds_skip_proline_and_chain_breaks():
    # A and G are normal Ala-Ala bonds. Pro, Hyp, a long gap, a lone
    # residue, and a DAL-Ala bond are omitted. G sits on A's coordinates
    # but is a separate chain, so the two bonds stay inside their chains.
    pieces = [
        ("A", ("ALA", "ALA"), 0.133, False, np.array([0.0, 0.0, 0.0])),
        ("B", ("ALA", "PRO"), 0.133, False, np.array([0.0, 0.0, 1.0])),
        ("C", ("ALA", "HYP"), 0.133, False, np.array([0.0, 0.0, 2.0])),
        ("D", ("ALA", "ALA"), 0.50, False, np.array([0.0, 0.0, 3.0])),
        ("E", ("ALA",), None, False, np.array([0.0, 0.0, 4.0])),
        ("F", ("DAL", "ALA"), 0.133, False, np.array([0.0, 0.0, 5.0])),
    ]
    chains = []
    xyz = []
    for chain_id, resnames, separation, cis, offset in pieces:
        if separation is None:
            positions = _shift(_l_ca_positions(np.zeros(3)), offset)
            residues = [(resnames[0], 1, _heavy_atoms())]
        else:
            positions = _shift(_peptide_positions(separation, cis), offset)
            residues = [
                (resnames[0], 1, _heavy_atoms()),
                (resnames[1], 2, _heavy_atoms()),
            ]
        chains.append((chain_id, residues))
        xyz.extend(positions)
    chains.append((
        "G", [("ALA", 1, _heavy_atoms()), ("ALA", 2, _heavy_atoms())]))
    xyz.extend(_peptide_positions(0.133, False))
    traj = _trajectory(chains, [xyz])
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["trans_peptide"]) == 2
    for torsion in result["trans_peptide"]:
        assert _names(traj, torsion) == ["CA", "C", "N", "CA"]
        donor = traj.topology.atom(torsion[1]).residue
        acceptor = traj.topology.atom(torsion[2]).residue
        assert donor.name == "ALA"
        assert acceptor.name == "ALA"
        assert donor.chain.index == acceptor.chain.index


def test_cis_peptide_is_restrained_and_reported(capsys):
    traj = _trajectory(
        [("A", [
            ("ALA", 1, _heavy_atoms()),
            ("ALA", 2, _heavy_atoms()),
        ])],
        [_peptide_positions(0.133, cis=True)],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["trans_peptide"]) == 1
    theta = protein_geometry._dihedral_radians(
        traj.xyz[0], result["trans_peptide"][0])
    assert abs(theta) < math.pi / 2
    assert "WARNING: non-proline cis peptide bond" in capsys.readouterr().out


def _invert_chirality(positions):
    return [np.array([point[0], -point[1], point[2]]) for point in positions]


def test_inverted_ca_on_a_later_frame_is_reported(capsys):
    l_positions = _l_ca_positions(np.zeros(3))
    traj = _trajectory(
        [("A", [("ALA", 1, _heavy_atoms())])],
        [l_positions, _invert_chirality(l_positions)],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["ca_chirality"]) == 1
    assert result["cb_chirality"] == []
    assert result["trans_peptide"] == []
    output = capsys.readouterr().out
    assert (
        "WARNING: inverted Cα chirality at ALA chain 0 resSeq 1 "
        "on frames 1 (" in output)
    assert "on frames 0" not in output
    assert "on frames all" not in output
    assert "Geometry checks failed on 1 of 2 frames: 1." in output


def test_inverted_ca_on_every_frame_names_all_frames(capsys):
    inverted = _invert_chirality(_l_ca_positions(np.zeros(3)))
    traj = _trajectory(
        [("A", [("ALA", 1, _heavy_atoms())])],
        [inverted, inverted],
    )
    protein_geometry.identify_protein_stereo_torsions(traj)
    output = capsys.readouterr().out
    assert "on frames all 2 frames " in output
    assert "Geometry checks failed on 2 of 2 frames: all 2 frames." in output


def test_cis_peptide_on_a_later_frame_is_reported(capsys):
    traj = _trajectory(
        [("A", [
            ("ALA", 1, _heavy_atoms()),
            ("ALA", 2, _heavy_atoms()),
        ])],
        [
            _peptide_positions(0.133, cis=False),
            _peptide_positions(0.133, cis=True),
        ],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["trans_peptide"]) == 1
    output = capsys.readouterr().out
    assert (
        "WARNING: non-proline cis peptide bond "
        "ALA chain 0 resSeq 1 - ALA chain 0 resSeq 2 "
        "on frames 1 (worst omega" in output)
    assert "Geometry checks failed on 1 of 2 frames: 1." in output


def test_later_frame_chain_break_is_not_called_cis(capsys):
    traj = _trajectory(
        [("A", [
            ("ALA", 1, _heavy_atoms()),
            ("ALA", 2, _heavy_atoms()),
        ])],
        [
            _peptide_positions(0.133, cis=False),
            _peptide_positions(0.50, cis=True),
        ],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["trans_peptide"]) == 1
    output = capsys.readouterr().out
    assert "WARNING: non-proline cis peptide bond" not in output
    assert "Geometry checks passed on all 2 frames." in output


def _with_hydrogen(positions, hydrogen):
    """Append an HA at ``hydrogen`` to an N, CA, C, CB residue."""
    return [*positions, hydrogen]


def _heavy_atoms_with_ha():
    return [*_heavy_atoms(), _atom("HA", mdtraj.element.hydrogen)]


def test_hydrogen_chirality_target_is_the_mirror_of_the_heavy_atom_target():
    assert protein_geometry.HYDROGEN_CHIRALITY_THETA0 \
        == -protein_geometry.CHIRALITY_THETA0


def test_ha_improper_of_an_ideal_l_residue_is_the_hydrogen_target(capsys):
    l_positions = _l_ca_positions(np.zeros(3))
    # The fourth tetrahedral direction at CA is +z. Same bond length as the
    # other substituents, so the improper is exactly the ideal value.
    traj = _trajectory(
        [("A", [("ALA", 1, _heavy_atoms_with_ha())])],
        [_with_hydrogen(l_positions, np.array([0.0, 0.0, 0.15]))],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["ha_chirality"]) == 1
    assert _names(traj, result["ha_chirality"][0]) == ["CA", "N", "C", "HA"]
    theta = protein_geometry._dihedral_radians(
        traj.xyz[0], result["ha_chirality"][0])
    np.testing.assert_allclose(
        theta, protein_geometry.HYDROGEN_CHIRALITY_THETA0, atol=1e-3)
    output = capsys.readouterr().out
    assert "Geometry checks passed on all 1 frames." in output
    assert "Created 1 Cα-H chirality restraints (CA-N-C-HA)." in output


def test_ha_on_the_cb_side_is_reported_while_cb_is_still_l(capsys):
    # The failure that restraining CB alone misses: HA pushed through to the
    # CB side while CB itself is still on the L side.
    l_positions = _l_ca_positions(np.zeros(3))
    beta_direction = l_positions[3] / np.linalg.norm(l_positions[3])
    traj = _trajectory(
        [("A", [("ALA", 1, _heavy_atoms_with_ha())])],
        [_with_hydrogen(l_positions, beta_direction * 0.109)],
    )
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["ha_chirality"]) == 1
    output = capsys.readouterr().out
    assert "WARNING: inverted Cα-H chirality at ALA chain 0 resSeq 1" in output
    assert "WARNING: inverted Cα chirality" not in output


def test_glycine_gets_no_ha_improper():
    gly = [
        _atom("N", mdtraj.element.nitrogen),
        _atom("CA", mdtraj.element.carbon),
        _atom("C", mdtraj.element.carbon),
        _atom("HA2", mdtraj.element.hydrogen),
        _atom("HA3", mdtraj.element.hydrogen),
    ]
    traj = _trajectory([("A", [("GLY", 1, gly)])], np.zeros((1, 5, 3)))
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert result["ha_chirality"] == []


def test_thr_and_ile_cb_hydrogen_atom_order_and_target():
    bond = 0.15
    radial = math.sqrt(8.0 / 9.0) * bond
    z = -bond / 3.0

    def _placed(phi_deg):
        phi = math.radians(phi_deg)
        return np.array([
            radial * math.cos(phi), radial * math.sin(phi), z])

    # Same Cβ as test_thr_and_ile_cb_atom_order; HB on the free +z vertex.
    for resname, substituent, element in (
            ("THR", "OG1", mdtraj.element.oxygen),
            ("ILE", "CG1", mdtraj.element.carbon)):
        names = ["N", "CA", "C", "CB", substituent, "CG2", "HB"]
        elements = [
            mdtraj.element.nitrogen, mdtraj.element.carbon,
            mdtraj.element.carbon, mdtraj.element.carbon, element,
            mdtraj.element.carbon, mdtraj.element.hydrogen]
        positions = [
            np.array([0.30, 0.20, 0.10]), _placed(120.0),
            np.array([0.30, -0.20, 0.10]), np.zeros(3), _placed(0.0),
            _placed(240.0), np.array([0.0, 0.0, bond])]
        traj = _trajectory(
            [("A", [(resname, 1, list(zip(names, elements)))])],
            [positions],
        )
        result = protein_geometry.identify_protein_stereo_torsions(traj)
        assert len(result["cbh_chirality"]) == 1
        assert _names(traj, result["cbh_chirality"][0]) \
            == ["CB", "CA", substituent, "HB"]
        theta = protein_geometry._dihedral_radians(
            traj.xyz[0], result["cbh_chirality"][0])
        np.testing.assert_allclose(
            theta, protein_geometry.HYDROGEN_CHIRALITY_THETA0, atol=1e-3)


def _bond_atoms(traj, pairs):
    """Add topology bonds between (residue index, atom name) pairs."""
    residues = list(traj.topology.residues)
    for (res_a, name_a), (res_b, name_b) in pairs:
        traj.topology.add_bond(
            residues[res_a].atom(name_a), residues[res_b].atom(name_b))
    return traj


def test_stretched_peptide_bond_is_restrained_when_the_topology_bonds_it(
        capsys):
    # Frame 0 has C-N stretched past the cutoff (a rebuilt model can do this)
    # and the topology bonds it, so it is a peptide bond: restrained, and a
    # cis frame is reported even though C-N is still long.
    traj = _trajectory(
        [("A", [
            ("ALA", 1, _heavy_atoms()),
            ("ALA", 2, _heavy_atoms()),
        ])],
        [
            _peptide_positions(0.186, cis=False),
            _peptide_positions(0.186, cis=True),
        ],
    )
    _bond_atoms(traj, [((0, "C"), (1, "N"))])
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["trans_peptide"]) == 1
    assert _names(traj, result["trans_peptide"][0]) == ["CA", "C", "N", "CA"]
    output = capsys.readouterr().out
    assert (
        "WARNING: non-proline cis peptide bond "
        "ALA chain 0 resSeq 1 - ALA chain 0 resSeq 2 on frames 1 (" in output)


def test_unbonded_neighbours_are_skipped_when_the_topology_has_bonds():
    # Residues 1-2 are bonded; residues 2-3 are close but the topology has no
    # C-N bond between them (a chain break in one chain): not restrained.
    first = _peptide_positions(0.133, cis=False)
    # Residue 3's N sits 0.133 nm from residue 2's C.
    third = _shift(
        first[4:], first[6] - first[4] + np.array([0.133, 0.0, 0.0]))
    traj = _trajectory(
        [("A", [
            ("ALA", 1, _heavy_atoms()),
            ("ALA", 2, _heavy_atoms()),
            ("ALA", 3, _heavy_atoms()),
        ])],
        [first + third],
    )
    _bond_atoms(traj, [((0, "C"), (1, "N"))])
    distance = np.linalg.norm(traj.xyz[0, 6] - traj.xyz[0, 8])
    assert distance < protein_geometry.PEPTIDE_BOND_CUTOFF_NM
    result = protein_geometry.identify_protein_stereo_torsions(traj)
    assert len(result["trans_peptide"]) == 1
    donor = traj.topology.atom(result["trans_peptide"][0][1]).residue
    assert donor.resSeq == 1
