"""
Protein stereochemistry torsions for equilibration restraints.

Atom order follows the VMD Chirality plugin (Schreiner et al., BMC
Bioinformatics 2011): a negative improper is the wrong hand. The canonical
target is the ideal tetrahedral improper, ``+atan(sqrt(2)/2)`` radians
(+35.264°), not the angle measured in the starting structure.
"""

from __future__ import annotations

import math

import numpy as np
import mdtraj

# Ideal L improper for atom orders (CA, N, C, CB), (CB, CA, OG1, CG2),
# and (CB, CA, CG1, CG2).
CHIRALITY_THETA0 = math.atan(math.sqrt(2) / 2)
# Trans peptide ω for atom order (CA_i, C_i, N_{i+1}, CA_{i+1}).
TRANS_PEPTIDE_THETA0 = math.pi
# C–N distance above this is a chain break, not a peptide bond. mdtraj
# coordinates are nanometers; a peptide bond is about 0.133 nm.
PEPTIDE_BOND_CUTOFF_NM = 0.18

# Standard L residues plus common protonation and selenomethionine names.
# Glycine is included and then skipped when CB is absent. Intentional
# D-residue names (DAL and the like) are omitted.
STANDARD_L_RESIDUES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
    "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
    "THR", "TRP", "TYR", "VAL",
    "HIE", "HID", "HIP", "HSD", "HSE", "HSP",
    "CYX", "CYM", "ASH", "GLH", "LYN", "MSE",
})

# X-Pro and X-Hyp peptide bonds may be cis. Do not force them trans.
PROLINE_NAMES = frozenset({"PRO", "HYP"})

_CA_ATOM_NAMES = ("CA", "N", "C", "CB")
_CB_ATOM_NAMES = {
    "THR": ("CB", "CA", "OG1", "CG2"),
    "ILE": ("CB", "CA", "CG1", "CG2"),
}

Torsion = tuple[int, int, int, int]


def _first_atom(
        residue: mdtraj.core.topology.Residue,
        name: str,
        ) -> mdtraj.core.topology.Atom | None:
    for atom in residue.atoms:
        if atom.name == name:
            return atom
    return None


def _torsion_indices(
        residue: mdtraj.core.topology.Residue,
        names: tuple[str, str, str, str],
        ) -> Torsion | None:
    indices: list[int] = []
    for name in names:
        atom = _first_atom(residue, name)
        if atom is None:
            return None
        indices.append(atom.index)
    return (indices[0], indices[1], indices[2], indices[3])


def _dihedral_radians(
        positions: np.ndarray,
        indices: Torsion,
        ) -> float:
    """Torsion angle in radians. Same definition as OpenMM CustomTorsionForce."""
    p0, p1, p2, p3 = (positions[i] for i in indices)
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1_norm) * b1_norm
    w = b2 - np.dot(b2, b1_norm) * b1_norm
    x = np.dot(v, w)
    y = np.dot(np.cross(b1_norm, v), w)
    return float(math.atan2(y, x))


def _residue_label(residue: mdtraj.core.topology.Residue) -> str:
    return (
        f"{residue.name} chain {residue.chain.index} "
        f"resSeq {residue.resSeq}")


def identify_protein_stereo_torsions(
        solvated_mdtraj: mdtraj.Trajectory,
        ) -> dict[str, list[Torsion]]:
    """
    Index protein stereochemistry torsions on the solvated topology.

    Returns keys:
      * ``ca_chirality`` — (CA, N, C, CB) for each standard residue that
        has those atoms
      * ``cb_chirality`` — Thr (CB, CA, OG1, CG2) and Ile (CB, CA, CG1, CG2)
      * ``trans_peptide`` — (CA_i, C_i, N_{i+1}, CA_{i+1}) for non-proline
        peptide bonds

    Targets are the canonical constants, not angles measured here. A negative
    improper or a cis non-proline ω is reported and still returned.
    """
    result: dict[str, list[Torsion]] = {
        "ca_chirality": [],
        "cb_chirality": [],
        "trans_peptide": [],
    }
    print("Detecting protein stereochemistry torsions...")
    if solvated_mdtraj.n_atoms == 0 or solvated_mdtraj.n_frames == 0:
        print("Created 0 Cα chirality restraints (CA-N-C-CB).")
        print("Created 0 Cβ chirality restraints (Thr/Ile).")
        print("Created 0 non-proline trans peptide restraints.")
        return result

    positions = solvated_mdtraj.xyz[0]
    for chain in solvated_mdtraj.topology.chains:
        residues = list(chain.residues)
        for residue in residues:
            if residue.name not in STANDARD_L_RESIDUES:
                continue
            ca_indices = _torsion_indices(residue, _CA_ATOM_NAMES)
            if ca_indices is not None:
                result["ca_chirality"].append(ca_indices)
                theta = _dihedral_radians(positions, ca_indices)
                if theta < 0.0:
                    print(
                        "WARNING: inverted Cα chirality at "
                        f"{_residue_label(residue)} "
                        f"({math.degrees(theta):.1f} deg).")
            cb_names = _CB_ATOM_NAMES.get(residue.name)
            if cb_names is None:
                continue
            cb_indices = _torsion_indices(residue, cb_names)
            if cb_indices is None:
                continue
            result["cb_chirality"].append(cb_indices)
            theta = _dihedral_radians(positions, cb_indices)
            if theta < 0.0:
                print(
                    "WARNING: inverted Cβ chirality at "
                    f"{_residue_label(residue)} "
                    f"({math.degrees(theta):.1f} deg).")

        for res_i, res_j in zip(residues, residues[1:]):
            if res_i.name not in STANDARD_L_RESIDUES:
                continue
            if res_j.name in PROLINE_NAMES:
                continue
            ca_i = _first_atom(res_i, "CA")
            c_i = _first_atom(res_i, "C")
            n_j = _first_atom(res_j, "N")
            ca_j = _first_atom(res_j, "CA")
            if ca_i is None or c_i is None or n_j is None or ca_j is None:
                continue
            distance = float(np.linalg.norm(
                positions[c_i.index] - positions[n_j.index]))
            if distance >= PEPTIDE_BOND_CUTOFF_NM:
                continue
            omega_indices = (
                ca_i.index, c_i.index, n_j.index, ca_j.index)
            result["trans_peptide"].append(omega_indices)
            theta = _dihedral_radians(positions, omega_indices)
            if abs(theta) < math.pi / 2:
                print(
                    "WARNING: non-proline cis peptide bond "
                    f"{_residue_label(res_i)} - {_residue_label(res_j)} "
                    f"(omega {math.degrees(theta):.1f} deg).")

    print(
        f"Created {len(result['ca_chirality'])} Cα chirality restraints "
        "(CA-N-C-CB).")
    print(
        f"Created {len(result['cb_chirality'])} Cβ chirality restraints "
        "(Thr/Ile).")
    print(
        f"Created {len(result['trans_peptide'])} non-proline trans peptide "
        "restraints.")
    return result
