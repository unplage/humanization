"""Chemical side-chain atom equivalence for atom-level back-mutation scoring.

A framework back-mutation replaces the human germline residue with the donor
residue.  What matters structurally is not whether the *residue* touches the
CDR, but whether the atoms the donor adds relative to the human residue do
functional work (and, conversely, whether the atoms the human residue adds
create a buried polar/steric liability).

This module maps each residue's side-chain heavy atoms to a small set of
chemical roles so that "the same functional atom" is recognised even when the
atom *name* differs between residues (Ser ``OG`` and Thr ``OG1`` are the same
hydroxyl; Asp ``OD1/OD2`` and Glu ``OE1/OE2`` are the same carboxylate;
Asn ``ND2``/``OD1`` and Gln ``NE2``/``OE1`` are the same amide).

Only heavy atoms are listed; hydrogens are ignored throughout the pipeline.
Everything here is plain Python and residue-name based (no structures/data).
"""

from __future__ import annotations

from typing import Dict, List, Set

# Side-chain heavy atoms per residue (1-letter code).
SIDECHAIN_ATOMS: Dict[str, tuple] = {
    "A": ("CB",),
    "R": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "N": ("CB", "CG", "OD1", "ND2"),
    "D": ("CB", "CG", "OD1", "OD2"),
    "C": ("CB", "SG"),
    "Q": ("CB", "CG", "CD", "OE1", "NE2"),
    "E": ("CB", "CG", "CD", "OE1", "OE2"),
    "G": (),
    "H": ("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
    "I": ("CB", "CG1", "CG2", "CD1"),
    "L": ("CB", "CG", "CD1", "CD2"),
    "K": ("CB", "CG", "CD", "CE", "NZ"),
    "M": ("CB", "CG", "SD", "CE"),
    "F": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "P": ("CB", "CG", "CD"),
    "S": ("CB", "OG"),
    "T": ("CB", "OG1", "CG2"),
    "W": ("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3",
          "CZ2", "CZ3", "CH2"),
    "Y": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "V": ("CB", "CG1", "CG2"),
}

# Polar/functional atom roles that are equivalent across residue types.
# Any atom not listed keeps its own atom name as its role (aliphatic and
# aromatic carbons, plus the few heteroatoms with no cross-residue analogue
# such as the Met thioether sulfur or the His imidazole nitrogens).
_ROLE: Dict[tuple, str] = {
    # hydroxyl oxygen (Ser OG / Thr OG1 / Tyr OH)
    ("S", "OG"): "OH",
    ("T", "OG1"): "OH",
    ("Y", "OH"): "OH",
    # carboxylate (Asp / Glu)
    ("D", "OD1"): "COO",
    ("D", "OD2"): "COO",
    ("E", "OE1"): "COO",
    ("E", "OE2"): "COO",
    # amide carbonyl O / amide nitrogen (Asn / Gln)
    ("N", "OD1"): "AMIDO",
    ("Q", "OE1"): "AMIDO",
    ("N", "ND2"): "AMIDN",
    ("Q", "NE2"): "AMIDN",
    # guanidinium terminal nitrogens (Arg) are mutually equivalent
    ("R", "NH1"): "GUAN",
    ("R", "NH2"): "GUAN",
    # thiol (Cys)
    ("C", "SG"): "SH",
}


def sidechain_atoms(aa: str) -> tuple:
    """Heavy side-chain atom names of ``aa`` (empty tuple for Gly)."""
    return SIDECHAIN_ATOMS.get((aa or "").upper(), ())


def canonical_atom(aa: str, atom_name: str) -> str:
    """Chemical role of ``atom_name`` in residue ``aa``.

    Atoms with the same role across two residues are the *same functional
    atom* (e.g. Ser OG == Thr OG1 == Tyr OH).
    """
    aa = (aa or "").upper()
    return _ROLE.get((aa, atom_name), atom_name)


def canonical_atoms(aa: str) -> Dict[str, str]:
    """Mapping ``{atom_name: chemical_role}`` for one residue's side chain."""
    aa = (aa or "").upper()
    return {a: canonical_atom(aa, a) for a in sidechain_atoms(aa)}


def canonical_roles(aa: str) -> Set[str]:
    """Set of chemical roles present in ``aa``'s side chain."""
    return set(canonical_atoms(aa).values())


def donor_unique_atoms(donor_aa: str, human_aa: str) -> List[str]:
    """Donor side-chain atom *names* whose chemical role the human residue lacks.

    A non-empty result means the donor contributes a chemical group the human
    residue does not have; contacts made by these atoms are genuinely
    donor-specific.  An empty result means every donor side-chain role is
    shared with the human residue (e.g. Ser/Thr differ only by the Thr methyl).
    """
    human_roles = canonical_roles(human_aa)
    return sorted(a for a, role in canonical_atoms(donor_aa).items()
                  if role not in human_roles)


def human_unique_atoms(donor_aa: str, human_aa: str) -> List[str]:
    """Human side-chain atom names with no chemically equivalent donor atom."""
    donor_roles = canonical_roles(donor_aa)
    return sorted(a for a, role in canonical_atoms(human_aa).items()
                  if role not in donor_roles)


def is_polar_atom(atom_name: str) -> bool:
    """True for an O/N/S-containing (polar) heavy atom name."""
    return bool(atom_name) and atom_name[0] in ("N", "O", "S")


def human_polar_liability(donor_aa: str, human_aa: str) -> List[str]:
    """Human-unique atoms that are polar (desolvation risk in a buried core)."""
    return [a for a in human_unique_atoms(donor_aa, human_aa)
            if is_polar_atom(a)]
