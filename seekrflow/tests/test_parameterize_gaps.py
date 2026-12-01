"""
The protein PDB handed to PDBFixer keeps whole residues and SEQRES.
"""

import os

import mdtraj
import pytest
import numpy as np
import openmm.app as app

import seekrflow.modules.parameterize_structures as parameterize_structures
import seekrflow.modules.structures as structures
import seekrflow.modules.workflows.components as components_module
import seekrflow.parameterize as parameterize

_ALA_1 = (
    ("N", 0.752, 0.968, 2.364),
    ("CA", 0.069, 0.620, 1.102),
    ("CB", -1.221, 1.429, 0.902),
    ("C", 1.023, 0.721, -0.089),
    ("O", 1.364, -0.318, -0.638),
)
_ALA_3 = (
    ("N", 3.332, 4.077, 0.013),
    ("CA", 3.500, 4.307, 1.451),
    ("CB", 3.460, 5.816, 1.730),
    ("C", 2.387, 3.540, 2.181),
    ("O", 2.682, 2.681, 3.033),
)


def _pdb_line(serial, name, resname, resseq, xyz, chain="A"):
    atom_name = name[:4] if len(name) >= 4 else f" {name:<3s}"
    element = "SE" if name.startswith("SE") else name[0]
    return (
        f"ATOM  {serial:5d} {atom_name} {resname:>3s} {chain}"
        f"{resseq:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        f"  1.00  0.00           {element:>2s}\n"
    )


def _write_atoms(path, residues, seqres, chain="A"):
    lines = [
        f"SEQRES   1 {chain} {len(seqres):4d}  "
        + " ".join(f"{name:>3s}" for name in seqres) + "\n"]
    serial = 1
    for resname, resseq, atoms in residues:
        for name, x, y, z in atoms:
            lines.append(_pdb_line(
                serial, name, resname, resseq, (x, y, z), chain))
            serial += 1
    lines.append("TER\nEND\n")
    path.write_text("".join(lines))


def _gapped_pdb(path):
    carbon = next(atom for atom in _ALA_3 if atom[0] == "C")
    nitrogen = next(atom for atom in _ALA_1 if atom[0] == "N")
    shift = (carbon[1] + 1.33 - nitrogen[1], carbon[2] - nitrogen[2], carbon[3] - nitrogen[3])
    alanine_4 = tuple(
        (name, x + shift[0], y + shift[1], z + shift[2]) for name, x, y, z in _ALA_1)
    _write_atoms(
        path,
        [("ALA", 1, _ALA_1), ("ALA", 3, _ALA_3), ("ALA", 4, alanine_4)],
        ["ALA", "ALA", "ALA", "ALA"],
    )


def _flow(pdb_path, selection):
    flow = structures.Seekrflow()
    flow.workflow.components = components_module.Components(members=[
        components_module.Protein_component(
            name="receptor",
            selector=components_module.Selector_mdtraj(selection_string=selection),
        ),
    ])
    flow.parameterizer = parameterize_structures.Parameterizer()
    flow.parameterizer.complex_pdb_filename = str(pdb_path)
    flow.parameterizer.pdb2pqr_settings = None
    flow.parameterizer.pdb_to_sdf_settings = None
    return flow


def test_protein_pdb_keeps_seqres_and_whole_residues(tmp_path):
    pdb = tmp_path / "gap.pdb"
    _gapped_pdb(pdb)
    param = tmp_path / "parameterize"
    param.mkdir()
    parameterize.split_components(
        _flow(pdb, "protein and name CA"), str(param), str(pdb))
    written = mdtraj.load(str(param / "receptor.pdb"))
    source = mdtraj.load(str(pdb))
    assert written.n_atoms == source.n_atoms
    text = (param / "receptor.pdb").read_text()
    assert "SEQRES" in text
    fixed = tmp_path / "fixed.pdb"
    parameterize_structures.PDBFixer_settings().run(
        str(param / "receptor.pdb"), str(fixed))
    ids = [
        int(residue.id)
        for chain in app.PDBFile(str(fixed)).topology.chains()
        for residue in chain.residues()]
    assert ids == [1, 2, 3, 4]


def test_ace_on_the_protein_chain_is_kept(tmp_path):
    pdb = tmp_path / "capped.pdb"
    lines = ["SEQRES   1 A    2  ACE ALA\n"]
    serial = 1
    for name, x, y, z in (("C", 1.9, 0.5, 2.4), ("O", 2.4, -0.6, 2.2)):
        lines.append(_pdb_line(serial, name, "ACE", 0, (x, y, z)).replace(
            "ATOM  ", "HETATM", 1))
        serial += 1
    for name, x, y, z in _ALA_1:
        lines.append(_pdb_line(serial, name, "ALA", 1, (x, y, z)))
        serial += 1
    lines.append("END\n")
    pdb.write_text("".join(lines))
    param = tmp_path / "parameterize"
    param.mkdir()
    parameterize.split_components(
        _flow(pdb, "protein and name CA"), str(param), str(pdb))
    written = (param / "receptor.pdb").read_text()
    assert "ACE" in written
    assert " C " in written and " O " in written
    fixed = tmp_path / "fixed.pdb"
    parameterize_structures.PDBFixer_settings().run(
        str(param / "receptor.pdb"), str(fixed))
    parameterize._rename_ace_hydrogens(str(fixed))
    ace_atoms = [
        line[12:16].strip()
        for line in fixed.read_text().splitlines()
        if line.startswith(("ATOM", "HETATM")) and line[17:20] == "ACE"]
    assert {"C", "O", "CH3", "HH31", "HH32", "HH33"} <= set(ace_atoms)


def test_nonstandard_residue_inside_the_span_is_kept(tmp_path):
    mse = (
        ("N", 1.8, 2.5, 0.5), ("CA", 2.0, 2.6, 1.9), ("C", 2.2, 1.2, 2.4),
        ("O", 1.4, 0.3, 2.2), ("CB", 3.2, 3.4, 2.2), ("CG", 4.4, 2.8, 2.6),
        ("SE", 5.5, 3.6, 3.8), ("CE", 6.6, 2.6, 4.6),
    )
    pdb = tmp_path / "mse.pdb"
    _write_atoms(
        pdb,
        [("ALA", 1, _ALA_1), ("MSE", 2, mse), ("ALA", 3, _ALA_3)],
        ["ALA", "MET", "ALA"],
    )
    param = tmp_path / "parameterize"
    param.mkdir()
    parameterize.split_components(
        _flow(pdb, "protein and name CA"), str(param), str(pdb))
    written = mdtraj.load(str(param / "receptor.pdb"))
    assert len(written.topology.select("resname MSE and name SE")) == 1


def test_unselected_chain_is_omitted(tmp_path):
    pdb = tmp_path / "two_chains.pdb"
    lines = ["SEQRES   1 A    1  ALA\n", "SEQRES   1 B    1  ALA\n"]
    serial = 1
    for chain, xyz_shift in (("A", 0.0), ("B", 20.0)):
        for name, x, y, z in _ALA_1:
            lines.append(_pdb_line(
                serial, name, "ALA", 1, (x + xyz_shift, y, z), chain))
            serial += 1
        lines.append("TER\n")
    lines.append("END\n")
    pdb.write_text("".join(lines))
    param = tmp_path / "parameterize"
    param.mkdir()
    parameterize.split_components(
        _flow(pdb, "chainid 0 and name CA"), str(param), str(pdb))
    written = mdtraj.load(str(param / "receptor.pdb"))
    assert list({atom.residue.chain.chain_id for atom in written.topology.atoms}) == ["A"]
    assert written.n_atoms == len(_ALA_1)


def test_two_selections_keep_the_molecule_once(tmp_path):
    pdb = tmp_path / "gap.pdb"
    _gapped_pdb(pdb)
    param = tmp_path / "parameterize"
    param.mkdir()
    flow = _flow(pdb, "resSeq 1 and name CA")
    flow.workflow.components.members.append(
        components_module.Protein_component(
            name="other_end",
            selector=components_module.Selector_mdtraj(
                selection_string="resSeq 4 and name CA"),
        ))
    resolved, _ligand_residues = parameterize.split_components(
        flow, str(param), str(pdb))
    written = mdtraj.load(str(param / "receptor.pdb"))
    source = mdtraj.load(str(pdb))
    assert written.n_atoms == source.n_atoms
    assert resolved["other_end"] == []
    assert not (param / "other_end.pdb").exists()


def test_1ke9_missing_loops_are_modeled(tmp_path):
    source = "/scratch/bindingDB/CDK2/inputs/1KE9.pdb"
    if not os.path.exists(source):
        pytest.skip("1KE9.pdb is not available")
    param = tmp_path / "parameterize"
    param.mkdir()
    parameterize.split_components(
        _flow(source, "protein and name CA"), str(param), str(source))
    fixed = tmp_path / "fixed.pdb"
    parameterize_structures.PDBFixer_settings().run(
        str(param / "receptor.pdb"), str(fixed))
    ids = [
        int(residue.id)
        for chain in app.PDBFile(str(fixed)).topology.chains()
        for residue in chain.residues()]
    assert ids == list(range(1, 299))
