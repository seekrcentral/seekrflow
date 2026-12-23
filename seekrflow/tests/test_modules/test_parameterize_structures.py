"""
Tests for seekrflow/modules/parameterize_structures.py
"""

import textwrap

import pytest

import seekrflow.modules.parameterize_structures as parameterize_structures


_TWO_CHAIN_PDB = textwrap.dedent("""
    ATOM      1  N   ALA A   1      0.000   0.000   0.000  1.00  0.00           N
    ATOM      2  CA  ALA A   1      1.500   0.000   0.000  1.00  0.00           C
    ATOM      3  O   LIG B   1      5.000   0.000   0.000  1.00  0.00           O
    END
    """).strip() + "\n"

_METHANE_PDB = textwrap.dedent("""
    ATOM      1  C   MET A   1      0.000   0.000   0.000  1.00  0.00           C
    ATOM      2  H1  MET A   1      1.090   0.000   0.000  1.00  0.00           H
    ATOM      3  H2  MET A   1     -0.363   1.028   0.000  1.00  0.00           H
    ATOM      4  H3  MET A   1     -0.363  -0.514   0.890  1.00  0.00           H
    ATOM      5  H4  MET A   1     -0.363  -0.514  -0.890  1.00  0.00           H
    CONECT    1    2    3    4    5
    CONECT    2    1
    CONECT    3    1
    CONECT    4    1
    CONECT    5    1
    END
    """).strip() + "\n"


def test_titratable_residue_selection_keeps_his_asp_glu(tmp_path):
    pdb = tmp_path / "titrate.pdb"
    pdb.write_text(textwrap.dedent("""
        ATOM      1  N   LYS A  33       0.000   0.000   0.000  1.00  0.00           N
        ATOM      2  CA  LYS A  33       1.500   0.000   0.000  1.00  0.00           C
        ATOM      3  N   HIS A  84       0.000   3.000   0.000  1.00  0.00           N
        ATOM      4  CA  HIS A  84       1.500   3.000   0.000  1.00  0.00           C
        ATOM      5  N   ASP A 125       0.000   6.000   0.000  1.00  0.00           N
        ATOM      6  CA  ASP A 125       1.500   6.000   0.000  1.00  0.00           C
        ATOM      7  N   GLU B   7       0.000   9.000   0.000  1.00  0.00           N
        ATOM      8  CA  GLU B   7       1.500   9.000   0.000  1.00  0.00           C
        ATOM      9  N   CYS A  50       0.000  12.000   0.000  1.00  0.00           N
        END
        """).strip() + "\n")
    assert parameterize_structures.titratable_residue_selection(str(pdb)) == (
        "A:84,A:125,B:7")


def test_titratable_residue_selection_matches_nothing_without_targets(tmp_path):
    pdb = tmp_path / "lys_only.pdb"
    pdb.write_text(textwrap.dedent("""
        ATOM      1  N   LYS A  33       0.000   0.000   0.000  1.00  0.00           N
        END
        """).strip() + "\n")
    assert parameterize_structures.titratable_residue_selection(str(pdb)) == (
        "A:99999")


def test_describe_pdb_chains_counts_each_chain(tmp_path):
    pdb = tmp_path / "two_chain.pdb"
    pdb.write_text(_TWO_CHAIN_PDB)
    chains = parameterize_structures.describe_pdb_chains(str(pdb))
    by_index = {chain["index"]: chain for chain in chains}
    assert by_index[0]["n_atoms"] == 2
    assert by_index[0]["residue_names"] == ["ALA"]
    assert by_index[1]["n_atoms"] == 1
    assert by_index[1]["residue_names"] == ["LIG"]


def test_pdb_to_sdf_rdkit_writes_methane(tmp_path):
    pytest.importorskip("rdkit")
    from rdkit import Chem

    pdb = tmp_path / "methane.pdb"
    sdf = tmp_path / "methane.sdf"
    pdb.write_text(_METHANE_PDB)
    parameterize_structures.PDB_to_SDF_settings(engine="rdkit").run(
        str(pdb), str(sdf))
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    assert mol is not None
    assert mol.GetNumAtoms() == 5


_BENZENE_PDB = textwrap.dedent("""
    HETATM    1  C1  BEN A   1       1.395   0.000   0.000  1.00  0.00           C
    HETATM    2  C2  BEN A   1       0.697   1.209   0.000  1.00  0.00           C
    HETATM    3  C3  BEN A   1      -0.697   1.209   0.000  1.00  0.00           C
    HETATM    4  C4  BEN A   1      -1.395   0.000   0.000  1.00  0.00           C
    HETATM    5  C5  BEN A   1      -0.697  -1.209   0.000  1.00  0.00           C
    HETATM    6  C6  BEN A   1       0.697  -1.209   0.000  1.00  0.00           C
    CONECT    1    2    6
    CONECT    2    1    3
    CONECT    3    2    4
    CONECT    4    3    5
    CONECT    5    4    6
    CONECT    6    5    1
    END
    """).strip() + "\n"

_FORMALDEHYDE_PDB = textwrap.dedent("""
    HETATM    1  C1  FOR A   1       0.000   0.000   0.000  1.00  0.00           C
    HETATM    2  O1  FOR A   1       1.200   0.000   0.000  1.00  0.00           O
    HETATM    3  H1  FOR A   1      -0.400   0.900   0.000  1.00  0.00           H
    HETATM    4  H2  FOR A   1      -0.400  -0.900   0.000  1.00  0.00           H
    CONECT    1    2    3    4
    CONECT    2    1
    CONECT    3    1
    CONECT    4    1
    END
    """).strip() + "\n"


def _convert_with_smiles(tmp_path, pdb_text, smiles_string, stem):
    pdb = tmp_path / f"{stem}.pdb"
    sdf = tmp_path / f"{stem}.sdf"
    pdb.write_text(pdb_text)
    parameterize_structures.PDB_to_SDF_settings(engine="rdkit").run(
        str(pdb), str(sdf), smiles_string=smiles_string)
    return sdf


def test_pdb_to_sdf_smiles_assigns_benzene_bond_orders(tmp_path):
    pytest.importorskip("rdkit")
    from rdkit import Chem

    sdf = _convert_with_smiles(tmp_path, _BENZENE_PDB, "c1ccccc1", "benzene")
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    assert mol is not None
    assert mol.GetNumAtoms() == 6
    assert all(
        bond.GetBondType() == Chem.BondType.AROMATIC for bond in mol.GetBonds())
    names = [mol.GetAtomWithIdx(i).GetProp("_Name") for i in range(6)]
    assert names == ["C1", "C2", "C3", "C4", "C5", "C6"]


def test_pdb_to_sdf_smiles_with_explicit_hydrogens_matches_heavy_atoms(tmp_path):
    pytest.importorskip("rdkit")
    from rdkit import Chem

    sdf = _convert_with_smiles(
        tmp_path, _BENZENE_PDB, "[cH]1[cH][cH][cH][cH][cH]1", "benzene_h")
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    assert mol.GetNumAtoms() == 6
    assert all(
        bond.GetBondType() == Chem.BondType.AROMATIC for bond in mol.GetBonds())


def test_pdb_to_sdf_smiles_keeps_pdb_hydrogens(tmp_path):
    pytest.importorskip("rdkit")
    from rdkit import Chem

    sdf = _convert_with_smiles(tmp_path, _FORMALDEHYDE_PDB, "C=O", "formaldehyde")
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    assert mol.GetNumAtoms() == 4
    bond_types = [bond.GetBondType() for bond in mol.GetBonds()]
    assert bond_types.count(Chem.BondType.DOUBLE) == 1
    assert sum(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()) == 2


def test_pdb_to_sdf_rejects_unparseable_smiles(tmp_path):
    pytest.importorskip("rdkit")
    pdb = tmp_path / "benzene.pdb"
    sdf = tmp_path / "benzene.sdf"
    pdb.write_text(_BENZENE_PDB)
    with pytest.raises(ValueError, match="could not parse smiles_string"):
        parameterize_structures.PDB_to_SDF_settings(engine="rdkit").run(
            str(pdb), str(sdf), smiles_string="not_a_smiles")


def test_pdb_to_sdf_rejects_smiles_that_does_not_match(tmp_path):
    pytest.importorskip("rdkit")
    pdb = tmp_path / "benzene.pdb"
    sdf = tmp_path / "benzene.sdf"
    pdb.write_text(_BENZENE_PDB)
    with pytest.raises(RuntimeError, match="could not assign bond orders"):
        parameterize_structures.PDB_to_SDF_settings(engine="rdkit").run(
            str(pdb), str(sdf), smiles_string="CCO")


def test_smiles_string_requires_rdkit_engine(tmp_path):
    pdb = tmp_path / "benzene.pdb"
    sdf = tmp_path / "benzene.sdf"
    pdb.write_text(_BENZENE_PDB)
    with pytest.raises(ValueError, match="engine='rdkit'"):
        parameterize_structures.PDB_to_SDF_settings(engine="openeye").run(
            str(pdb), str(sdf), smiles_string="c1ccccc1")
