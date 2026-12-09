"""
modules/base.py

Base routines for seekrflow.
"""


import os
import sys
import shlex
import typing
import importlib
import importlib.metadata

from attrs import define, field, validators
import mdtraj
import parmed

PME_TOL = 2.5e-4
APBS_GRID_SPACING = 0.5
BENCHMARK_MIN_SIMULATION_LENGTH = 100000 # steps
# Walltime requested for remote benchmark-mode jobs (SLURM/PBS).  Benchmark
# runs are intentionally short (BENCHMARK_MIN_SIMULATION_LENGTH steps), so a
# generous-but-modest fixed cap is plenty and avoids hogging queue priority.
BENCHMARK_REMOTE_TIME_LIMIT = "00:10:00"

# Seekrflow's own imports. OpenMM is a seekr dependency and is not listed.
# The second name is the distribution when it differs from the import name.
_DEPENDENCY_DISTRIBUTIONS: tuple[tuple[str, str], ...] = (
    ("numpy", "numpy"),
    ("attrs", "attrs"),
    ("cattrs", "cattrs"),
    ("mdtraj", "mdtraj"),
    ("parmed", "parmed"),
    ("rdkit", "rdkit"),
    ("rich", "rich"),
    ("six", "six"),
    ("fabric", "fabric"),
    ("networkx", "networkx"),
    ("Bio", "biopython"),
    ("radical.asyncflow", "radical.asyncflow"),
    ("rhapsody", "rhapsody-py"),
    ("opentelemetry", "opentelemetry-api"),
)

def log_invocation_metadata(
        work_directory: str,
        phase: str,
        ) -> None:
    """
    Append Seekrflow version, Python version, and dependency versions to
    ``work_directory/logs/seekrflow_versions.log``.
    """
    from seekrflow import __version__
    log_dir = os.path.join(os.path.abspath(work_directory), "logs")
    os.makedirs(log_dir, exist_ok=True)
    versions: list[str] = []
    for module_name, distribution_name in _DEPENDENCY_DISTRIBUTIONS:
        version = None
        try:
            module = importlib.import_module(module_name)
            version = getattr(module, "__version__", None)
            if not version:
                version = importlib.metadata.version(distribution_name)
        except Exception:
            version = None
        if version:
            versions.append(f"{module_name} {version}")
        else:
            versions.append(f"{module_name} not installed")
    path = os.path.join(log_dir, "seekrflow_versions.log")
    with open(path, "a") as f:
        f.write(
            f"seekrflow {__version__}; Python {sys.version.split()[0]}; "
            f"phase {phase}; command {shlex.join(sys.argv)}\n"
            "Dependencies: " + "; ".join(versions) + "\n")
    return

@define
class Physical_attributes:
    """
    Physical attributes for the system.
    """
    temperature: float = field(
        default=300.0,
        validator=validators.instance_of(float),
        )
    pressure: float | None = field(
        default=None,
        validator=validators.optional(validators.instance_of(float)),
        )
    ionic_strength: float = field(
        default=0.15,
        validator=validators.instance_of(float),
        )
    random_seed: int = field(
        default=0,
        validator=validators.instance_of(int),
        )

def initialize_ref_indices(
        ref_indices: str
    ) -> typing.List[int]:
    """
    Convert a string with comma-separated integers into a true list of integers.
    """
    assert ref_indices != ""
    ref_integers = ref_indices.split(",")
    for ref_integer in ref_integers:
        # Variable not used - just catches integer conversion errors
        ref_integer_int = int(ref_integer)
        assert ref_integer_int >= 0, \
            "Reference indices must be non-negative integers. Found: {}".format(ref_integer)
    
    return list(map(int, ref_integers))

def get_ligand_indices(
        protein_ligand_pdb: str, 
        ligand_resname: str, 
        include_H: bool = False
        ) -> typing.List[int]:
    """
    Given a PDB file and a ligand residue name, return the indices of the ligand
    atoms in the PDB file.
    """
    traj = mdtraj.load(protein_ligand_pdb)
    if include_H:
        selection_string = "resname {}"
    else:
        selection_string = "resname {} and not type H"
    ligand_indices = list(traj.topology.select(selection_string.format(ligand_resname)))
    assert len(ligand_indices), "Selection not found: resname {}".format(ligand_resname)
    ligand_indices_ints = [int(index) for index in ligand_indices]
    return ligand_indices_ints

def assign_mbondi2_radii_to_parmed_structure(
        parmed_structure: parmed.Structure
        ) -> None:
    """
    Assign MBondi2 radii to a ParmEd structure.
    """
    # Assign mbondi2 radii to atoms
    for atom in parmed_structure.atoms:
        if atom.element == 1:
            for bonded_atom in atom.bond_partners:
                if bonded_atom.element == 7:
                    atom.solvent_radius = 1.3
                else:
                    atom.solvent_radius = 1.2
        elif atom.element == 6:
            atom.solvent_radius = 1.7
        elif atom.element == 7:
            atom.solvent_radius = 1.55
        elif atom.element == 8:
            atom.solvent_radius = 1.5
        elif atom.element == 9:
            atom.solvent_radius = 1.5
        elif atom.element == 14:
            atom.solvent_radius = 2.1
        elif atom.element == 15:
            atom.solvent_radius = 1.85
        elif atom.element == 16:
            atom.solvent_radius = 1.8
        elif atom.element == 17:
            atom.solvent_radius = 1.7
        else:
            atom.solvent_radius = 1.7
    return

def choose_only_receptor_atoms(
        complex_structure: parmed.Structure, 
        receptor_structure: parmed.Structure
        ) -> parmed.Structure:
    """
    If the complex_structure file contains the atomic charges and radii,
    conversely the receptor_structure file contains all atoms of the receptor,
    then select from complex_structure the atoms that will be present in the
    receptor_structure file and place them into a new parmed Structure
    """
    chain_ids = set()
    for atom in receptor_structure.atoms:
        if atom.residue.chain is not None:
            chain = atom.residue.chain
            chain_ids.add(chain)
    receptor = complex_structure[",".join(chain_ids), :, :]
    return receptor

def make_protein_openmm_and_mdtraj_top(protein_pdb_filename: str) -> typing.Tuple[
        "openmm.app.Topology",
        mdtraj.Topology,
        typing.List["openmm.unit.Quantity"]
        ]:
    """
    Given a PDB filename, return the OpenMM Topology, MDTraj Topology, and
    list of positions.
    """
    import openmm.app as openmm_app
    with open(protein_pdb_filename, 'r') as f:
        protein = openmm_app.PDBFile(f) 
    protein_topology = protein.topology
    protein_positions = protein.getPositions(asNumpy=True) #protein.positions 
    protein_md_topology = mdtraj.Topology.from_openmm(protein_topology)
    return (
        protein_topology,
        protein_md_topology,
        protein_positions
    )

def _sdf_atom_name(atom) -> str:
    info = atom.GetPDBResidueInfo()
    if info is not None and info.GetName().strip():
        return info.GetName().strip()
    if atom.HasProp("_Name") and atom.GetProp("_Name").strip():
        return atom.GetProp("_Name").strip()
    return ""

def _copy_pdb_coordinates_onto_mol(mol, ligand_pdb) -> None:
    """
    Copy PDB coordinates onto an RDKit molecule by atom name, and secondarily by index.
    """
    from rdkit.Geometry import Point3D
    conf = mol.GetConformer()
    pdb_names = [atom.name.strip() for atom in ligand_pdb.atoms]
    sdf_names = [
        _sdf_atom_name(mol.GetAtomWithIdx(i))
        for i in range(mol.GetNumAtoms())]
    coords = ligand_pdb.coordinates
    if all(sdf_names):
        if len(sdf_names) != len(set(sdf_names)) or len(pdb_names) != len(set(pdb_names)):
            raise ValueError(
                "PDB or SDF has duplicate atom names, so coordinates "
                "cannot be matched by name.")
        missing_in_pdb = sorted(set(sdf_names) - set(pdb_names))
        missing_in_sdf = sorted(set(pdb_names) - set(sdf_names))
        if missing_in_pdb or missing_in_sdf:
            raise ValueError(
                "PDB and SDF atom names differ. "
                f"In SDF but not PDB: {missing_in_pdb}. "
                f"In PDB but not SDF: {missing_in_sdf}.")
        pdb_index = {name: i for i, name in enumerate(pdb_names)}
        for i, name in enumerate(sdf_names):
            xyz = coords[pdb_index[name]]
            conf.SetAtomPosition(i, Point3D(float(xyz[0]), float(xyz[1]), float(xyz[2])))
        return
    if coords.shape[0] != mol.GetNumAtoms():
        raise ValueError(
            f"SDF atoms have no names, and the PDB has {coords.shape[0]} "
            f"atoms while the SDF has {mol.GetNumAtoms()}.")
    print(
        "WARNING: SDF atoms have no names; copying PDB coordinates by "
        "atom index. Confirm the PDB and SDF atom orders match.")
    for i in range(mol.GetNumAtoms()):
        xyz = coords[i]
        conf.SetAtomPosition(i, Point3D(float(xyz[0]), float(xyz[1]), float(xyz[2])))

def make_ligand_openmm_and_mdtraj_top(
        ligand_sdf_filename: str,
        ligand_pdb_filename: str,
        param_directory: str,
        draw_ligand: bool = True,
        ligand_resname: str = "",
        ligand_resseq: int | None = None,
        chain: str | None = None,
        ) -> typing.Tuple[
        "openmm.app.Topology",
        mdtraj.Topology,
        typing.List["openmm.unit.Quantity"],
        "openff.toolkit.topology.Molecule"
        ]:
    """
    Given a ligand SDF filename, return the OpenMM Topology, MDTraj Topology, and
    list of positions.
    """
    from rdkit import Chem
    from rdkit.Chem import rdForceFieldHelpers, AllChem
    from rdkit.Chem import Draw
    import openmm.unit as unit
    import openmm.app as openmm_app
    from openff.toolkit.topology import Molecule
    from openff.units.openmm import to_openmm
    assert os.path.splitext(ligand_sdf_filename)[-1].lower() == ".sdf", \
        "Ligand SDF file must have a .sdf extension."
    # SDMolSupplier defaults to removeHs=True, which strips explicit
    # hydrogens and breaks the atom-count match against the ligand PDB.
    ligand_basename_without_extension = os.path.splitext(os.path.basename(ligand_sdf_filename))[0]
    suppl = Chem.SDMolSupplier(ligand_sdf_filename, removeHs=False)
    mols = [x for x in suppl if x is not None]
    mol = mols[0]
    if draw_ligand:
        # Generate 2D coordinates for better visualization
        mol_2d = Chem.Mol(mol)
        AllChem.Compute2DCoords(mol_2d)
        img = Draw.MolToImage(mol_2d, size=(300, 300))
        img.save(os.path.join(param_directory,  f"{ligand_basename_without_extension}.png"))
    ligand_pdb = parmed.load_file(str(ligand_pdb_filename), skip_bonds=True)
    _copy_pdb_coordinates_onto_mol(mol, ligand_pdb)
    mol = Chem.AddHs(mol, addCoords=True)
    Chem.AssignStereochemistryFrom3D(mol)
    offmol = Molecule.from_rdkit(mol, hydrogens_are_explicit=True)
    #offmol = Molecule.from_rdkit(mol)
    ligand_positions = to_openmm(offmol.conformers[0])
    ligand_topology = offmol.to_topology().to_openmm()
    if chain:
        chain_str = chain
        for ligand_chain in ligand_topology.chains():
            ligand_chain.id = chain_str
    for residue in ligand_topology.residues():
        residue.name = ligand_resname if ligand_resname else "LIG"
        if ligand_resseq is not None:
            residue.id = str(int(ligand_resseq))
    output_pdb_filename_ligand = os.path.join(
        param_directory, "ligand_with_connections.pdb")
    openmm_app.PDBFile.writeFile(
        ligand_topology, 
        ligand_positions.value_in_unit(unit.nanometers), 
        file=open(output_pdb_filename_ligand, 'w'))
    ligand_md_topology = mdtraj.Topology.from_openmm(ligand_topology)
    for atom in ligand_md_topology.atoms:
        if ligand_resname == "":
            atom.residue.name = "LIG"
        else:
            atom.residue.name = ligand_resname

    return (
        ligand_topology,
        ligand_md_topology,
        ligand_positions,
        offmol
    )
