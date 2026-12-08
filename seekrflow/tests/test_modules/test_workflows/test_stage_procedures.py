"""
Tests for seekrflow/modules/workflows/stage_procedures.py
"""

import json
from pathlib import Path

import numpy as np
import mdtraj
import pytest
from seekr.modules.base import mdtraj_center_of_mass

import seekrflow.modules.workflows.prepare as prepare_module
import seekrflow.modules.workflows.protein_geometry as protein_geometry
import seekrflow.modules.workflows.stage_procedures as stage_procedures
from seekrflow.tests.test_modules.test_workflows.test_membrane_utils import (
    write_popc_fragment,
)


class _FakeCtx:
    def __init__(self, root, md_pdb):
        self.root_directory = str(root)
        self.md_structure_filename = str(md_pdb)
        self.target_temperature = 300.0
        self.selections = {"molecular_dynamics": {}}


def _patch_protein_mapping(monkeypatch, n_atoms):
    indices = list(range(n_atoms))

    def _fake_map(ref_mdtraj, md_mdtraj, align_selection_str=""):
        return indices, indices

    monkeypatch.setattr(
        stage_procedures.utilities_module,
        "obtain_md_ref_structure_map",
        _fake_map,
    )
    monkeypatch.setattr(
        stage_procedures.utilities_module,
        "select_both_from_mdtraj_and_indices",
        lambda md_t, md_i, ref_t, ref_i, sel: ([], []),
    )


def _lipid_row(**overrides):
    row = {
        "name": "equil_custom",
        "run_minimization": False,
        "backbone_force_constant": 0.0,
        "sidechain_force_constant": 0.0,
        "nonprotein_force_constant": 0.0,
        "phosphorus_atoms_force_constant": 12.5,
        "cis_double_bonds_force_constant": 3.5,
        "glycerol_impropers_force_constant": 4.5,
        "number_of_steps": 10,
        "heat_ramp_start": 100.0,
        "heat_ramp_stride": 100.0,
        "heat_ramp_step_interval": 10,
        "timestep": 0.001,
        "ensemble": "NPT_membrane",
    }
    row.update(overrides)
    return row


def _expand(tmp_path, monkeypatch, row):
    pdb = tmp_path / "lipid.pdb"
    traj = write_popc_fragment(pdb)
    monkeypatch.setattr(stage_procedures.mdtraj, "load", lambda filename: traj)
    _patch_protein_mapping(monkeypatch, traj.n_atoms)
    proc = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        align_selection_str="not element H",
        schedule=[row],
    )
    resolved = proc.expand(_FakeCtx(tmp_path, pdb))
    return resolved[0][1]


def test_membrane_expand_uses_schedule_row_for_lipid_restraints(
        tmp_path, monkeypatch):
    item = _expand(tmp_path, monkeypatch, _lipid_row())
    assert item.ensemble == "NPT_membrane"
    assert {restraint.type for restraint in item.restraints} == {"z", "torsion"}
    z_restraints = [
        restraint for restraint in item.restraints if restraint.type == "z"]
    assert len(z_restraints) == 1
    assert z_restraints[0].force_constant == 12.5
    torsions = {
        restraint.force_constant: restraint.torsion_values
        for restraint in item.restraints if restraint.type == "torsion"}
    assert torsions[3.5] == [0.0]
    assert torsions[4.5]
    temperatures = item.sampling.heat_ramp_temperatures
    assert temperatures[0] == 100.0
    assert temperatures[-1] == 300.0
    assert item.completion.number_of_steps == 10 * len(temperatures)


def test_membrane_expand_skips_zero_lipid_force_constants(tmp_path, monkeypatch):
    item = _expand(tmp_path, monkeypatch, _lipid_row(
        phosphorus_atoms_force_constant=0.0,
        cis_double_bonds_force_constant=0.0,
        glycerol_impropers_force_constant=0.0,
        heat_ramp_start=None,
    ))
    assert all(
        restraint.type not in ("z", "torsion") for restraint in item.restraints)


def host_guest_procedure():
    equil = stage_procedures.Explicit_stage_procedure(
        name="equilibration",
        items=[stage_procedures.MD_stage_item(name="equilibration")])
    seeding = stage_procedures.Seeding_stage_procedure(
        name="metadynamics", cv_names=["distance"])
    mmvt = stage_procedures.MMVT_stage_procedure(name="MMVT")
    bd = stage_procedures.BD_stage_procedure(name="bd")
    return stage_procedures.Composite_stage_procedure(
        name="full_procedure",
        procedures=[equil, seeding, mmvt, bd])


def test_host_guest_stage_addresses():
    address_map = stage_procedures.build_stage_address_map(host_guest_procedure())
    assert address_map["equilibration"] == (
        ["equilibration", "equilibration"], "equilibration")
    assert address_map["metadynamics_seed"] == (
        ["metadynamics", "sampling"], "sampling")
    assert address_map["metadynamics_assign_structures"] == (
        ["metadynamics", "logistic"], "logistic")
    assert address_map["MMVT"] == (["MMVT"], None)
    assert address_map["bd"] == (["bd"], None)


def test_nested_composite_stage_address():
    grandchild = stage_procedures.MMVT_stage_procedure(name="mmvt_inner")
    child = stage_procedures.Composite_stage_procedure(
        name="child", procedures=[grandchild])
    root = stage_procedures.Composite_stage_procedure(
        name="root", procedures=[child])
    address_map = stage_procedures.build_stage_address_map(root)
    assert address_map["mmvt_inner"] == (["child", "mmvt_inner"], None)


def test_duplicate_stage_names_raise():
    proc = stage_procedures.Composite_stage_procedure(
        name="root",
        procedures=[
            stage_procedures.BD_stage_procedure(name="bd"),
            stage_procedures.MMVT_stage_procedure(name="bd"),
        ])
    with pytest.raises(ValueError, match="Duplicate stage name"):
        stage_procedures.build_stage_address_map(proc)


def test_mmvt_and_seeding_and_ramd_policy_defaults():
    mmvt = stage_procedures.build_stage_policy_map(
        stage_procedures.MMVT_stage_procedure(name="MMVT"))
    assert mmvt["MMVT"].dispatch.dimensions == ["anchor"]
    assert mmvt["MMVT"].dispatch.group_size == 1

    seeding = stage_procedures.build_stage_policy_map(
        stage_procedures.Seeding_stage_procedure(
            name="metadynamics", cv_names=["distance"]))
    assert seeding["metadynamics_seed"].co_schedule_with is None
    assert seeding["metadynamics_assign_structures"].co_schedule_with == (
        "predecessor")

    ramd = stage_procedures.build_stage_policy_map(
        stage_procedures.RAMD_stage_procedure(name="ramd_proc"))
    assert ramd["ramd_proc_ramd"].dispatch.dimensions == ["swarm"]
    assert ramd["ramd_proc_ramd"].dispatch.group_size == 1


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


def _globular_row(**overrides):
    row = {
        "name": "equil_custom",
        "run_minimization": False,
        "backbone_force_constant": 0.0,
        "sidechain_force_constant": 0.0,
        "nonprotein_force_constant": 0.0,
        "number_of_steps": 10,
        "timestep": 0.001,
        "ensemble": "NPT",
    }
    row.update(overrides)
    return row


def _expand_globular(tmp_path, monkeypatch, md_traj, schedule, com_traj=None):
    md_name = str(tmp_path / "solvated.pdb")
    com_name = str(tmp_path / "com_reference.pdb")

    def _load(filename):
        filename = str(filename)
        if filename == com_name:
            assert com_traj is not None
            return com_traj
        if filename == md_name:
            return md_traj
        raise AssertionError(filename)

    monkeypatch.setattr(stage_procedures.mdtraj, "load", _load)
    _patch_protein_mapping(monkeypatch, md_traj.n_atoms)
    proc = stage_procedures.Equilibration_globular_stage_procedure(
        name="equilibration",
        com_reference_structure_filename=com_name if com_traj is not None else None,
        schedule=schedule,
    )
    ctx = _FakeCtx(tmp_path, md_name)
    resolved = proc.expand(ctx)
    return [item for _, item in resolved], ctx


def _com_restraints(item):
    return [
        restraint for restraint in item.restraints
        if restraint.type == "center_of_mass"]


def test_globular_expand_restrains_every_atom_of_a_com_reference_residue(
        tmp_path, monkeypatch):
    carbon = mdtraj.element.carbon
    md_traj = _trajectory(
        [("A", [
            ("ALA", 1, [
                _atom("N", mdtraj.element.nitrogen),
                _atom("H", mdtraj.element.hydrogen),
                _atom("CA", carbon),
            ]),
            ("ALA", 2, [_atom("CA", carbon)]),
        ])],
        [[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0], [5.0, 0.0, 0.0]]],
    )
    com_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CX", carbon)])])],
        [[[1.5, -0.25, 0.3]]],
    )
    items, ctx = _expand_globular(
        tmp_path, monkeypatch, md_traj,
        [_globular_row(com_force_constant=12.5)], com_traj)
    restraints = _com_restraints(items[0])
    assert len(restraints) == 1
    assert restraints[0].force_constant == 12.5
    assert restraints[0].selection_names == ["equilibration_com_res_A_1_ALA"]
    selections = ctx.selections["molecular_dynamics"]
    assert selections["equilibration_com_res_A_1_ALA"] == [0, 1, 2]
    assert "equilibration_com_res_A_2_ALA" not in selections
    coords = np.loadtxt(restraints[0].coordinates_filename, ndmin=2)
    np.testing.assert_allclose(coords, [[1.5, -0.25, 0.3]])


def test_globular_expand_writes_mass_weighted_com_of_reference_atoms(
        tmp_path, monkeypatch):
    md_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CA", mdtraj.element.carbon)])])],
        [[[0.0, 0.0, 0.0]]],
    )
    com_traj = _trajectory(
        [("A", [("ALA", 1, [
            _atom("N", mdtraj.element.nitrogen),
            _atom("C", mdtraj.element.carbon),
        ])])],
        [[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]]],
    )
    items, _ctx = _expand_globular(
        tmp_path, monkeypatch, md_traj,
        [_globular_row(com_force_constant=1.0)], com_traj)
    coords = np.loadtxt(_com_restraints(items[0])[0].coordinates_filename)
    expected = mdtraj_center_of_mass(com_traj)[0]
    np.testing.assert_allclose(np.atleast_2d(coords), np.atleast_2d(expected))


def test_globular_expand_stacks_one_com_block_per_reference_frame(
        tmp_path, monkeypatch):
    carbon = mdtraj.element.carbon
    md_traj = _trajectory(
        [("A", [
            ("GLY", 5, [
                _atom("N", mdtraj.element.nitrogen),
                _atom("CA", carbon),
            ]),
            ("ALA", 1, [_atom("CA", carbon)]),
        ])],
        [[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0], [3.0, 0.0, 0.0]]],
    )
    com_xyz = [
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
    ]
    com_traj = _trajectory(
        [("A", [
            ("ALA", 1, [_atom("CX", carbon)]),
            ("GLY", 5, [_atom("CX", carbon)]),
        ])],
        com_xyz,
    )
    items, ctx = _expand_globular(
        tmp_path, monkeypatch, md_traj,
        [_globular_row(com_force_constant=4.0)], com_traj)
    restraint = _com_restraints(items[0])[0]
    assert restraint.selection_names == [
        "equilibration_com_res_A_1_ALA",
        "equilibration_com_res_A_5_GLY",
    ]
    selections = ctx.selections["molecular_dynamics"]
    assert selections["equilibration_com_res_A_1_ALA"] == [2]
    assert selections["equilibration_com_res_A_5_GLY"] == [0, 1]
    coords = np.loadtxt(restraint.coordinates_filename)
    np.testing.assert_allclose(coords, [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
    ])


def test_globular_expand_omits_com_restraint_when_force_constant_is_zero(
        tmp_path, monkeypatch):
    md_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CA", mdtraj.element.carbon)])])],
        [[[0.0, 0.0, 0.0]]],
    )
    md_name = str(tmp_path / "solvated.pdb")

    def _load(filename):
        assert str(filename) == md_name
        return md_traj

    monkeypatch.setattr(stage_procedures.mdtraj, "load", _load)
    _patch_protein_mapping(monkeypatch, md_traj.n_atoms)
    proc = stage_procedures.Equilibration_globular_stage_procedure(
        name="equilibration",
        com_reference_structure_filename=str(tmp_path / "missing_com.pdb"),
        schedule=[_globular_row(com_force_constant=0.0)],
    )
    ctx = _FakeCtx(tmp_path, md_name)
    item = proc.expand(ctx)[0][1]
    assert _com_restraints(item) == []
    assert all(
        "com_res" not in name
        for name in ctx.selections["molecular_dynamics"])


def test_globular_expand_requires_a_com_file_when_force_constant_is_positive(
        tmp_path):
    proc = stage_procedures.Equilibration_globular_stage_procedure(
        name="equilibration",
        schedule=[_globular_row(com_force_constant=5.0)],
    )
    with pytest.raises(ValueError, match="com_reference_structure_filename"):
        proc.expand(_FakeCtx(tmp_path, tmp_path / "solvated.pdb"))


def test_globular_expand_rejects_a_com_residue_missing_from_the_solvated_structure(
        tmp_path, monkeypatch):
    carbon = mdtraj.element.carbon
    md_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CA", carbon)])])],
        [[[0.0, 0.0, 0.0]]],
    )
    com_traj = _trajectory(
        [("A", [("ALA", 99, [_atom("CX", carbon)])])],
        [[[0.0, 0.0, 0.0]]],
    )
    with pytest.raises(ValueError, match="no solvated residue"):
        _expand_globular(
            tmp_path, monkeypatch, md_traj,
            [_globular_row(com_force_constant=5.0)], com_traj)


def test_membrane_expand_adds_com_restraint_from_the_reference_file(
        tmp_path, monkeypatch):
    carbon = mdtraj.element.carbon
    md_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CA", carbon), _atom("H", mdtraj.element.hydrogen)])])],
        [[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]]],
    )
    com_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CX", carbon)])])],
        [[[0.4, 0.5, 0.6]]],
    )
    md_name = str(tmp_path / "solvated.pdb")
    com_name = str(tmp_path / "com_reference.pdb")

    def _load(filename):
        filename = str(filename)
        if filename == com_name:
            return com_traj
        if filename == md_name:
            return md_traj
        raise AssertionError(filename)

    monkeypatch.setattr(stage_procedures.mdtraj, "load", _load)
    _patch_protein_mapping(monkeypatch, md_traj.n_atoms)
    proc = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        align_selection_str="not element H",
        com_reference_structure_filename=com_name,
        schedule=[_lipid_row(
            phosphorus_atoms_force_constant=0.0,
            cis_double_bonds_force_constant=0.0,
            glycerol_impropers_force_constant=0.0,
            com_force_constant=8.0,
            heat_ramp_start=None,
        )],
    )
    ctx = _FakeCtx(tmp_path, md_name)
    item = proc.expand(ctx)[0][1]
    restraints = _com_restraints(item)
    assert len(restraints) == 1
    assert restraints[0].force_constant == 8.0
    assert restraints[0].selection_names == ["membrane_equil_com_res_A_1_ALA"]
    assert ctx.selections["molecular_dynamics"][
        "membrane_equil_com_res_A_1_ALA"] == [0, 1]


def _thr_ala_trajectory():
    """THR-ALA with a short peptide bond. ALA is the mirror image of THR's Cα."""
    carbon = mdtraj.element.carbon
    nitrogen = mdtraj.element.nitrogen
    oxygen = mdtraj.element.oxygen
    thr = [
        _atom("N", nitrogen),
        _atom("CA", carbon),
        _atom("C", carbon),
        _atom("CB", carbon),
        _atom("OG1", oxygen),
        _atom("CG2", carbon),
    ]
    ala = [
        _atom("N", nitrogen),
        _atom("CA", carbon),
        _atom("C", carbon),
        _atom("CB", carbon),
    ]
    xyz = np.zeros((10, 3))
    xyz[0] = [-0.20, 0.20, 0.10]
    xyz[1] = [-0.12, 0.12, 0.00]
    xyz[2] = [0.00, 0.00, 0.00]
    xyz[3] = [-0.12, 0.25, 0.00]
    xyz[4] = [-0.05, 0.35, 0.10]
    xyz[5] = [-0.20, 0.35, -0.10]
    xyz[6] = [0.13, 0.00, 0.00]
    xyz[7] = [0.25, -0.12, 0.00]
    xyz[8] = [0.35, -0.12, 0.10]
    xyz[9] = [0.25, -0.12, 0.15]
    xyz[6:] *= np.array([1.0, -1.0, 1.0])
    return _trajectory(
        [("A", [("THR", 1, thr), ("ALA", 2, ala)])],
        xyz[None, ...],
    )


def test_globular_expand_adds_canonical_protein_stereo_restraints(
        tmp_path, monkeypatch):
    traj = _thr_ala_trajectory()
    items, _ctx = _expand_globular(
        tmp_path, monkeypatch, traj,
        [_globular_row(
            ca_chirality_force_constant=1.5,
            cb_chirality_force_constant=2.5,
            trans_peptide_force_constant=3.5,
        )])
    torsions = {
        restraint.force_constant: restraint
        for restraint in items[0].restraints if restraint.type == "torsion"}
    assert set(torsions) == {1.5, 2.5, 3.5}
    ca = torsions[1.5]
    assert len(ca.torsion_indices) == 2
    assert ca.torsion_values == [protein_geometry.CHIRALITY_THETA0] * 2
    ca_names = [
        [traj.topology.atom(index).name for index in torsion]
        for torsion in ca.torsion_indices]
    assert ca_names == [["CA", "N", "C", "CB"], ["CA", "N", "C", "CB"]]
    cb = torsions[2.5]
    assert [traj.topology.atom(index).name for index in cb.torsion_indices[0]] \
        == ["CB", "CA", "OG1", "CG2"]
    assert cb.torsion_values == [protein_geometry.CHIRALITY_THETA0]
    peptide = torsions[3.5]
    assert [
        traj.topology.atom(index).name for index in peptide.torsion_indices[0]
    ] == ["CA", "C", "N", "CA"]
    assert peptide.torsion_values == [protein_geometry.TRANS_PEPTIDE_THETA0]


def test_globular_expand_omits_protein_stereo_when_force_constants_are_zero(
        tmp_path, monkeypatch):
    items, _ctx = _expand_globular(
        tmp_path, monkeypatch, _thr_ala_trajectory(),
        [_globular_row(
            ca_chirality_force_constant=0.0,
            cb_chirality_force_constant=0.0,
            trans_peptide_force_constant=0.0,
        )])
    assert all(restraint.type != "torsion" for restraint in items[0].restraints)


def test_membrane_expand_adds_protein_stereo_beside_lipid_restraints(
        tmp_path, monkeypatch):
    traj = _thr_ala_trajectory()
    md_name = str(tmp_path / "solvated.pdb")

    def _load(filename):
        assert str(filename) == md_name
        return traj

    monkeypatch.setattr(stage_procedures.mdtraj, "load", _load)
    _patch_protein_mapping(monkeypatch, traj.n_atoms)
    monkeypatch.setattr(
        stage_procedures.membrane_utils,
        "identify_lipid_atoms",
        lambda solvated: {
            "phosphorus": [0],
            "cis_double_bonds": [(0, 1, 2, 3)],
            "glycerol_impropers": [(1, 2, 3, 4)],
        },
    )
    proc = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        align_selection_str="not element H",
        schedule=[_lipid_row(
            ca_chirality_force_constant=5.0,
            cb_chirality_force_constant=6.0,
            trans_peptide_force_constant=7.0,
            heat_ramp_start=None,
        )],
    )
    item = proc.expand(_FakeCtx(tmp_path, md_name))[0][1]
    assert any(restraint.type == "z" for restraint in item.restraints)
    torsions = {
        restraint.force_constant: restraint
        for restraint in item.restraints if restraint.type == "torsion"}
    assert torsions[3.5].torsion_values == [0.0]
    assert torsions[4.5].torsion_values
    assert torsions[5.0].torsion_values == [
        protein_geometry.CHIRALITY_THETA0] * 2
    assert torsions[6.0].torsion_values == [protein_geometry.CHIRALITY_THETA0]
    assert torsions[7.0].torsion_values == [protein_geometry.TRANS_PEPTIDE_THETA0]


def test_membrane_expand_omits_protein_stereo_when_force_constants_are_zero(
        tmp_path, monkeypatch):
    traj = _thr_ala_trajectory()
    md_name = str(tmp_path / "solvated.pdb")
    monkeypatch.setattr(
        stage_procedures.mdtraj, "load", lambda filename: traj)
    _patch_protein_mapping(monkeypatch, traj.n_atoms)
    monkeypatch.setattr(
        stage_procedures.membrane_utils,
        "identify_lipid_atoms",
        lambda solvated: {
            "phosphorus": [0],
            "cis_double_bonds": [(0, 1, 2, 3)],
            "glycerol_impropers": [(1, 2, 3, 4)],
        },
    )
    proc = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        align_selection_str="not element H",
        schedule=[_lipid_row(
            ca_chirality_force_constant=0.0,
            cb_chirality_force_constant=0.0,
            trans_peptide_force_constant=0.0,
            heat_ramp_start=None,
        )],
    )
    item = proc.expand(_FakeCtx(tmp_path, md_name))[0][1]
    torsions = [
        restraint for restraint in item.restraints if restraint.type == "torsion"]
    assert {restraint.force_constant for restraint in torsions} == {3.5, 4.5}


def test_hydrogen_impropers_use_the_ca_and_cb_force_constants():
    stereo = {
        "ca_chirality": [(0, 1, 2, 3)],
        "ha_chirality": [(0, 1, 2, 4)],
        "cb_chirality": [(3, 0, 5, 6)],
        "cbh_chirality": [(3, 0, 5, 7)],
        "trans_peptide": [(0, 2, 8, 9)],
    }
    restraints = []
    stage_procedures._append_protein_stereo_restraints(
        restraints,
        {"ca_chirality_force_constant": 1.5,
         "cb_chirality_force_constant": 2.5,
         "trans_peptide_force_constant": 3.5},
        stereo)
    by_indices = {
        tuple(restraint.torsion_indices[0]):
            (restraint.force_constant, restraint.torsion_values[0])
        for restraint in restraints}
    theta = protein_geometry.CHIRALITY_THETA0
    h_theta = protein_geometry.HYDROGEN_CHIRALITY_THETA0
    assert by_indices == {
        (0, 1, 2, 3): (1.5, theta),
        (0, 1, 2, 4): (1.5, h_theta),
        (3, 0, 5, 6): (2.5, theta),
        (3, 0, 5, 7): (2.5, h_theta),
        (0, 2, 8, 9): (3.5, protein_geometry.TRANS_PEPTIDE_THETA0),
    }
    restraints = []
    stage_procedures._append_protein_stereo_restraints(
        restraints,
        {"ca_chirality_force_constant": 0.0,
         "cb_chirality_force_constant": 2.5},
        stereo)
    assert {tuple(r.torsion_indices[0]) for r in restraints} \
        == {(3, 0, 5, 6), (3, 0, 5, 7)}


def test_default_equilibration_schedules_keep_protein_stereo_on():
    stereo_keys = (
        "ca_chirality_force_constant",
        "cb_chirality_force_constant",
        "trans_peptide_force_constant",
    )
    globular_expected = [2092.0, 2092.0, 836.8, 836.8, 418.4, 418.4, 209.2]
    for row, expected in zip(
            stage_procedures.DEFAULT_GLOBULAR_EQUIL_SCHEDULE,
            globular_expected):
        assert [row[key] for key in stereo_keys] == [expected, expected, expected]
    membrane_expected = [
        2092.0, 836.8, 836.8, 836.8, 418.4, 418.4, 209.2, 209.2]
    for row, expected in zip(
            stage_procedures.DEFAULT_MEMBRANE_EQUIL_SCHEDULE,
            membrane_expected):
        assert [row[key] for key in stereo_keys] == [expected, expected, expected]
    last = stage_procedures.DEFAULT_MEMBRANE_EQUIL_SCHEDULE[-1]
    assert last["cis_double_bonds_force_constant"] == 0.0
    assert last["glycerol_impropers_force_constant"] == 0.0


def test_equilibration_co_schedules_later_rows_with_predecessor():
    equil = stage_procedures.Equilibration_globular_stage_procedure(
        name="equilibration",
        schedule=[{"name": "heat"}, {"name": "relax"}],
    )
    policy = stage_procedures.build_stage_policy_map(equil)
    assert policy["heat"].co_schedule_with is None
    assert policy["relax"].co_schedule_with == "predecessor"


def _state_reporter(item):
    reporters = prepare_module._default_md_reporters(item)
    states = [reporter for reporter in reporters if reporter.type == "state"]
    assert len(states) == 1
    return states[0]


def test_globular_expand_defaults_position_and_component_state_reporters(
        tmp_path, monkeypatch):
    md_traj = _trajectory(
        [("A", [("ALA", 1, [_atom("CA", mdtraj.element.carbon)])])],
        [[[0.0, 0.0, 0.0]]],
    )
    items, _ctx = _expand_globular(
        tmp_path, monkeypatch, md_traj, [_globular_row()])
    item = items[0]
    assert item.position_reporter_interval == 10000
    assert item.state_reporter_interval == 1000
    assert item.state_reporter_profile == "equilibration"
    assert item.membrane_selection_name is None


def test_seeding_expand_uses_the_standard_state_reporter(tmp_path):
    proc = stage_procedures.Seeding_stage_procedure(
        name="metadynamics",
        cv_names=["distance"],
        include_logistic_stage=False,
    )
    item = proc.expand(_FakeCtx(tmp_path, tmp_path / "solvated.pdb"))[0][1]
    assert item.position_reporter_interval is None
    assert item.state_reporter_interval == 1000
    assert item.state_reporter_profile == "standard"


def test_membrane_expand_reports_thickness_from_a_member(
        tmp_path, monkeypatch):
    traj = _thr_ala_trajectory()
    md_name = str(tmp_path / "solvated.pdb")
    monkeypatch.setattr(stage_procedures.mdtraj, "load", lambda filename: traj)
    _patch_protein_mapping(monkeypatch, traj.n_atoms)
    ctx = _FakeCtx(tmp_path, md_name)
    ctx.selections["molecular_dynamics"]["membrane"] = [0, 1, 2]
    proc = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        align_selection_str="not element H",
        membrane_member_name="membrane",
        schedule=[_lipid_row(
            phosphorus_atoms_force_constant=0.0,
            cis_double_bonds_force_constant=0.0,
            glycerol_impropers_force_constant=0.0,
            heat_ramp_start=None,
        )],
    )
    item = proc.expand(ctx)[0][1]
    assert item.state_reporter_profile == "membrane"
    assert item.membrane_selection_name == "membrane"
    assert item.position_reporter_interval == 10000


def test_membrane_expand_omits_thickness_without_a_member(
        tmp_path, monkeypatch):
    traj = _thr_ala_trajectory()
    md_name = str(tmp_path / "solvated.pdb")
    monkeypatch.setattr(stage_procedures.mdtraj, "load", lambda filename: traj)
    _patch_protein_mapping(monkeypatch, traj.n_atoms)
    proc = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        align_selection_str="not element H",
        schedule=[_lipid_row(
            phosphorus_atoms_force_constant=0.0,
            cis_double_bonds_force_constant=0.0,
            glycerol_impropers_force_constant=0.0,
            heat_ramp_start=None,
        )],
    )
    item = proc.expand(_FakeCtx(tmp_path, md_name))[0][1]
    assert item.state_reporter_profile == "membrane"
    assert item.membrane_selection_name is None


def test_membrane_expand_rejects_a_missing_or_empty_member(tmp_path, monkeypatch):
    traj = _thr_ala_trajectory()
    md_name = str(tmp_path / "solvated.pdb")
    monkeypatch.setattr(stage_procedures.mdtraj, "load", lambda filename: traj)
    _patch_protein_mapping(monkeypatch, traj.n_atoms)
    missing = stage_procedures.Equilibration_membrane_stage_procedure(
        name="membrane_equil",
        membrane_member_name="membrane",
        schedule=[_lipid_row(heat_ramp_start=None)],
    )
    with pytest.raises(ValueError, match="membrane_member_name"):
        missing.expand(_FakeCtx(tmp_path, md_name))
    empty = _FakeCtx(tmp_path, md_name)
    empty.selections["molecular_dynamics"]["membrane"] = []
    with pytest.raises(ValueError, match="membrane_member_name"):
        missing.expand(empty)


def test_default_md_reporters_write_a_standard_state_file():
    state = _state_reporter(stage_procedures.MD_stage_item(name="mmvt"))
    assert state.to_stdout is False
    assert state.interval == 1000
    assert state.name == "mmvt_state_reporter"
    assert state.step is True
    assert state.potential_energy is True
    assert state.kinetic_energy is True
    assert state.temperature is True
    assert state.volume is True
    assert state.total_energy is False
    assert state.bond_energy is False
    assert state.angle_energy is False
    assert state.dihedral_energy is False
    assert state.nonbonded_energy is False
    assert state.xy_area is False
    assert state.membrane_selection is None


def test_default_md_reporters_equilibration_adds_component_energies():
    state = _state_reporter(stage_procedures.MD_stage_item(
        name="equil_stage_1",
        state_reporter_profile="equilibration",
        state_reporter_interval=2500,
    ))
    assert state.interval == 2500
    assert state.to_stdout is False
    assert state.total_energy is True
    assert state.bond_energy is True
    assert state.angle_energy is True
    assert state.dihedral_energy is True
    assert state.nonbonded_energy is True
    assert state.kinetic_energy is True
    assert state.xy_area is False


def test_default_md_reporters_membrane_adds_xy_area_and_member_selection():
    state = _state_reporter(stage_procedures.MD_stage_item(
        name="equil_stage_1",
        state_reporter_profile="membrane",
        membrane_selection_name="membrane",
    ))
    assert state.xy_area is True
    assert state.dihedral_energy is True
    assert state.membrane_selection == "membrane"
    assert state.to_stdout is False


def test_trypsin_examples_set_state_and_position_intervals():
    examples = (
        Path(__file__).resolve().parents[3]
        / "examples" / "trypsin_benzamidine")
    for name in (
            "seekrflow.json", "seekrflow_remote.json", "seekrflow_espaloma.json"):
        procedure = json.loads((examples / name).read_text())["workflow"]["procedure"]
        assert procedure["state_reporter_interval"] == 1000
        by_name = {child["name"]: child for child in procedure["procedures"]}
        assert by_name["equilibration"]["position_reporter_interval"] == 10000
        assert by_name["equilibration"]["state_reporter_interval"] == 1000
        for child_name in ("metadynamics", "MMVT", "bd"):
            assert by_name[child_name]["state_reporter_interval"] == 1000
            assert by_name[child_name]["position_reporter_interval"] is None
