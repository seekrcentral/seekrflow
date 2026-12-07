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
# Ideal L improper for the hydrogen of the same centres: (CA, N, C, HA),
# (CB, CA, OG1, HB) and (CB, CA, CG1, HB). The hydrogen sits where the fourth
# heavy atom of the heavy-atom improper would be mirrored, so the sign flips.
# Restraining only CB lets a hydrogen pushed through to the CB side (e.g. by
# an overlap during minimization) pull CB to the D side once the CB restraint
# is relaxed.
HYDROGEN_CHIRALITY_THETA0 = -CHIRALITY_THETA0
# Trans peptide ω for atom order (CA_i, C_i, N_{i+1}, CA_{i+1}).
TRANS_PEPTIDE_THETA0 = math.pi
# Without topology bonds, a C–N distance above this in frame 0 is a chain
# break, not a peptide bond. mdtraj coordinates are nanometers; a peptide
# bond is about 0.133 nm. With topology bonds the bond itself decides, so a
# stretched peptide bond in a rebuilt model is still restrained.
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
_HA_ATOM_NAMES = ("CA", "N", "C", "HA")
_CBH_ATOM_NAMES = {
    "THR": ("CB", "CA", "OG1", "HB"),
    "ILE": ("CB", "CA", "CG1", "HB"),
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


def _dihedrals_over_frames(
        xyz: np.ndarray,
        indices: Torsion,
        ) -> np.ndarray:
    """
    Torsion angle in radians for every frame.

    ``xyz`` has shape ``(n_frames, n_atoms, 3)``. Same definition as OpenMM
    CustomTorsionForce.
    """
    p0 = xyz[:, indices[0], :]
    p1 = xyz[:, indices[1], :]
    p2 = xyz[:, indices[2], :]
    p3 = xyz[:, indices[3], :]
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = b1 / (np.linalg.norm(b1, axis=1, keepdims=True) + 1e-12)
    v = b0 - np.sum(b0 * b1_norm, axis=1, keepdims=True) * b1_norm
    w = b2 - np.sum(b2 * b1_norm, axis=1, keepdims=True) * b1_norm
    x = np.sum(v * w, axis=1)
    y = np.sum(np.cross(b1_norm, v) * w, axis=1)
    return np.arctan2(y, x)


def _dihedral_radians(
        positions: np.ndarray,
        indices: Torsion,
        ) -> float:
    """Torsion angle in radians. Same definition as OpenMM CustomTorsionForce."""
    return float(_dihedrals_over_frames(positions[np.newaxis, ...], indices)[0])


def _residue_label(residue: mdtraj.core.topology.Residue) -> str:
    return (
        f"{residue.name} chain {residue.chain.index} "
        f"resSeq {residue.resSeq}")


def _format_frame_list(frame_indices: np.ndarray, n_frames: int) -> str:
    """0-based frame indices. Every frame is written as ``all N frames``."""
    if int(frame_indices.size) == n_frames:
        return f"all {n_frames} frames"
    return ",".join(str(int(index)) for index in frame_indices)


def _record_failures(
        failed_frames: set[int],
        frame_indices: np.ndarray,
        ) -> None:
    failed_frames.update(int(index) for index in frame_indices)


def _print_geometry_summary(
        failed_frames: set[int],
        n_frames: int,
        ) -> None:
    if not failed_frames:
        print(f"Geometry checks passed on all {n_frames} frames.")
        return
    ordered = np.asarray(sorted(failed_frames), dtype=int)
    print(
        f"Geometry checks failed on {len(failed_frames)} of {n_frames} "
        f"frames: {_format_frame_list(ordered, n_frames)}.")


def identify_protein_stereo_torsions(
        solvated_mdtraj: mdtraj.Trajectory,
        ) -> dict[str, list[Torsion]]:
    """
    Index protein stereochemistry torsions on the solvated topology.

    Returns keys:
      * ``ca_chirality`` — (CA, N, C, CB) for each standard residue that
        has those atoms
      * ``ha_chirality`` — (CA, N, C, HA) for the same residues, if HA exists
      * ``cb_chirality`` — Thr (CB, CA, OG1, CG2) and Ile (CB, CA, CG1, CG2)
      * ``cbh_chirality`` — Thr (CB, CA, OG1, HB) and Ile (CB, CA, CG1, HB)
      * ``trans_peptide`` — (CA_i, C_i, N_{i+1}, CA_{i+1}) for non-proline
        peptide bonds

    Targets are the canonical constants, not angles measured here:
    ``CHIRALITY_THETA0`` for the heavy-atom impropers,
    ``HYDROGEN_CHIRALITY_THETA0`` for the hydrogen ones. Every frame is
    checked. An improper on the wrong side or a cis non-proline ω is reported
    with its frame indices and still returned.

    Peptide-bond membership: if the topology has bonds, every non-proline
    C_i–N_{i+1} bond counts, whatever its length (rebuilt models can stretch
    a peptide bond past the cutoff in one frame, and the list is shared by all
    frames). A topology without bonds falls back to the frame-0 C–N distance;
    then a later frame at or beyond the cutoff is not reported as cis.
    """
    result: dict[str, list[Torsion]] = {
        "ca_chirality": [],
        "ha_chirality": [],
        "cb_chirality": [],
        "cbh_chirality": [],
        "trans_peptide": [],
    }
    print("Detecting protein stereochemistry torsions...")
    if solvated_mdtraj.n_atoms == 0 or solvated_mdtraj.n_frames == 0:
        _print_created(result)
        return result

    xyz = solvated_mdtraj.xyz
    n_frames = solvated_mdtraj.n_frames
    failed_frames: set[int] = set()

    def add_improper(key, residue, names, label, theta0):
        """Record one improper; warn on frames where it has the wrong sign."""
        indices = _torsion_indices(residue, names)
        if indices is None:
            return False
        result[key].append(indices)
        theta = _dihedrals_over_frames(xyz, indices)
        bad = np.flatnonzero(np.sign(theta) != np.sign(theta0))
        if bad.size:
            _record_failures(failed_frames, bad)
            worst = float(theta[bad][np.argmax(np.abs(theta[bad]))])
            print(
                f"WARNING: inverted {label} chirality at "
                f"{_residue_label(residue)} "
                f"on frames {_format_frame_list(bad, n_frames)} "
                f"(worst {math.degrees(worst):.1f} deg).")
        return True

    bonds = {frozenset((a.index, b.index))
             for a, b in solvated_mdtraj.topology.bonds}
    for chain in solvated_mdtraj.topology.chains:
        residues = list(chain.residues)
        for residue in residues:
            if residue.name not in STANDARD_L_RESIDUES:
                continue
            if add_improper("ca_chirality", residue, _CA_ATOM_NAMES, "Cα",
                            CHIRALITY_THETA0):
                add_improper("ha_chirality", residue, _HA_ATOM_NAMES, "Cα-H",
                             HYDROGEN_CHIRALITY_THETA0)
            cb_names = _CB_ATOM_NAMES.get(residue.name)
            if cb_names is None:
                continue
            if add_improper("cb_chirality", residue, cb_names, "Cβ",
                            CHIRALITY_THETA0):
                add_improper("cbh_chirality", residue,
                             _CBH_ATOM_NAMES[residue.name], "Cβ-H",
                             HYDROGEN_CHIRALITY_THETA0)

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
            distances = np.linalg.norm(
                xyz[:, c_i.index, :] - xyz[:, n_j.index, :], axis=1)
            if bonds:
                if frozenset((c_i.index, n_j.index)) not in bonds:
                    continue
                bonded = np.ones(n_frames, dtype=bool)
            else:
                if float(distances[0]) >= PEPTIDE_BOND_CUTOFF_NM:
                    continue
                bonded = distances < PEPTIDE_BOND_CUTOFF_NM
            omega_indices = (
                ca_i.index, c_i.index, n_j.index, ca_j.index)
            result["trans_peptide"].append(omega_indices)
            theta = _dihedrals_over_frames(xyz, omega_indices)
            bad = np.flatnonzero(bonded & (np.abs(theta) < math.pi / 2))
            if bad.size:
                _record_failures(failed_frames, bad)
                failing = theta[bad]
                worst = float(failing[np.argmin(np.abs(failing))])
                print(
                    "WARNING: non-proline cis peptide bond "
                    f"{_residue_label(res_i)} - {_residue_label(res_j)} "
                    f"on frames {_format_frame_list(bad, n_frames)} "
                    f"(worst omega {math.degrees(worst):.1f} deg).")

    _print_geometry_summary(failed_frames, n_frames)
    _print_created(result)
    return result


def _print_created(result: dict[str, list[Torsion]]) -> None:
    print(
        f"Created {len(result['ca_chirality'])} Cα chirality restraints "
        "(CA-N-C-CB).")
    print(
        f"Created {len(result['ha_chirality'])} Cα-H chirality restraints "
        "(CA-N-C-HA).")
    print(
        f"Created {len(result['cb_chirality'])} Cβ chirality restraints "
        "(Thr/Ile).")
    print(
        f"Created {len(result['cbh_chirality'])} Cβ-H chirality restraints "
        "(Thr/Ile).")
    print(
        f"Created {len(result['trans_peptide'])} non-proline trans peptide "
        "restraints.")
