"""AlphaFold3 adapter and structure-based scoring.

* Builds AF3 request JSONs (Fv or Fv + antigen) and submits them to a local
  AF3 binary or an AF3-compatible API endpoint.
* Parses PDB output (AF3 `--output_format=pdb`) with a tiny dependency-free
  PDB reader and computes the structure hints consumed by back-mutation
  scoring: per-residue buriedness (SASA proxy), CDR contacts and
  antigen contacts, plus CDR-loop RMSD vs a reference model.
 * When no structure is available (AF3 mode off and no --donor-structure),
  all hints are None; the pipeline then relies on sequence-only rules.

Full SASA uses FreeSASA when installed (Lee & Richards); without it, a
cheap heavy-atom-neighbourhood proxy is used.
"""

from __future__ import annotations

import json
import math
import os
import statistics
import subprocess
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .backmut import StructureHints
from .config import SIDECHAIN_BURIAL

AA_ATOMS = {
    "A": 5, "R": 11, "N": 8, "D": 8, "C": 6, "Q": 9, "E": 9, "G": 4, "H": 10,
    "I": 8, "L": 8, "K": 9, "M": 8, "F": 11, "P": 7, "S": 6, "T": 7, "W": 14,
    "Y": 12, "V": 7,
}


@dataclass
class PDBAtom:
    name: str
    resname: str
    chain: str
    resseq: int
    x: float
    y: float
    z: float
    plddt: float = 0.0  # AF3 confidence score (B-factor column)


@dataclass
class PDBModel:
    atoms: List[PDBAtom] = field(default_factory=list)

    def residues(self) -> Dict[Tuple[str, int], Dict[str, Tuple[float, float, float]]]:
        out = {}
        for a in self.atoms:
            out.setdefault((a.chain, a.resseq), {})[a.name] = (a.x, a.y, a.z)
        return out

    def heavy_atoms(self) -> List[Tuple[Tuple[str, int], str, Tuple[float, float, float]]]:
        return [
            ((a.chain, a.resseq), a.name, (a.x, a.y, a.z))
            for a in self.atoms if a.name[0] != "H"
        ]


#: Offset that marks an *encoded* residue key (residue number + insertion
#: code).  Plain residue numbers are stored bare, so every value below the
#: offset is an ordinary residue number and every value at or above it carries
#: an insertion code.  Keeping the two ranges disjoint is what makes the
#: encoding unambiguous: a plain residue number of 1234 (a large antigen, a
#: UniProt-based numbering) must never be read as "residue 1 with code X".
RESSEQ_ENCODED_OFFSET = 1_000_000_000


def _encode_resseq_icode(resseq: int, icode: str) -> int:
    """Encode a PDB insertion code into resseq so residues stay unique.

    PDB insertion codes (column 27) distinguish residues like 100, 100A,
    100B that share the same integer residue number.  A non-blank iCode is
    folded into resseq as ``RESSEQ_ENCODED_OFFSET + resseq * 1000 +
    ord(icode)`` so that 100A → 100000000065 and 100B → 100000000066.
    Plain residues are stored as the bare integer.

    The offset keeps the encoded range disjoint from every plausible plain
    residue number, so the encoding is unambiguous for *any* numbering (the
    previous ``resseq * 1000 + ord(icode)`` scheme collided with plain
    numbers >= 1000, and its old ``>= 100000`` decoding threshold silently
    mis-decoded low insertion codes such as 27A and 52A).

    The encoded value is a *unique key only*: it must not be used for
    numeric ordering (100000000065 > 101 would put 100A after 101).  Use
    :func:`resseq_sort_key` for any residue-order operation.
    """
    if icode and icode not in (" ", "\x00", ""):
        return RESSEQ_ENCODED_OFFSET + resseq * 1000 + ord(icode)
    return resseq


def _decode_resseq_icode(encoded: int) -> Tuple[int, str]:
    """Inverse of :func:`_encode_resseq_icode` -> (resseq, icode).

    Only values at or above :data:`RESSEQ_ENCODED_OFFSET` are decoded, so a
    plain residue number (however large) is returned unchanged and a low
    insertion code (27A → 27065, 52A → 52065) is still recovered.
    """
    if encoded >= RESSEQ_ENCODED_OFFSET:
        base, code = divmod(encoded - RESSEQ_ENCODED_OFFSET, 1000)
        if code:
            return base, chr(code)
        return base, " "
    return encoded, " "


def resseq_sort_key(encoded: int) -> Tuple[int, str]:
    """Order encoded residue numbers as (resseq, insertion-code).

    Plain residues sort before insertion-coded residues at the same resseq
    (100 < 100A < 100B < 101), regardless of the integer key used in dicts.
    """
    return _decode_resseq_icode(encoded)


def parse_pdb(path: str) -> Optional[PDBModel]:
    model = PDBModel()
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                # NOTE: the PDB element column (76:78) is not parsed; hydrogen
                # filtering happens in heavy_atoms() via the atom-name prefix
                # check (a.name[0] != "H").
                try:
                    # AF3 stores pLDDT in the B-factor column (60:66)
                    plddt = float(line[60:66]) if len(line) > 66 else 0.0
                    resseq_raw = int(line[22:26].strip())
                    icode = line[26] if len(line) > 26 else " "
                    model.atoms.append(PDBAtom(
                        name=line[12:16].strip(),
                        resname=line[17:20].strip(),
                        chain=line[21],
                        resseq=_encode_resseq_icode(resseq_raw, icode),
                        x=float(line[30:38]),
                        y=float(line[38:46]),
                        z=float(line[46:54]),
                        plddt=plddt,
                    ))
                except (ValueError, IndexError):
                    continue
    return model if model.atoms else None


def parse_cif_atom_site(path: str) -> Optional[PDBModel]:
    """Parse the _atom_site loop of an mmCIF file (AF3 fallback)."""
    model = PDBModel()
    cols: List[str] = []
    in_loop = False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                in_loop = True
                cols.append(s[len("_atom_site."):].strip())
                continue
            if in_loop and (s.startswith("#") or s == "" or s.startswith("loop_")):
                # End of loop: a blank line, a comment, or a new loop_
                # keyword all terminate the current _atom_site loop.
                in_loop = False
                cols = []
                continue
            if in_loop and not s.startswith(("_", "#")):
                parts = s.split()
                if len(parts) >= len(cols):
                    d = dict(zip(cols, parts))
                    if d.get("group_PDB") in ("ATOM", "HETATM"):
                        try:
                            b_iso = d.get("B_iso_or_equiv", "0")
                            plddt = float(b_iso) if b_iso not in (".", "?") else 0.0
                            icode = d.get("pdbx_PDB_ins_code", " ")
                            if icode in (".", "?", None):
                                icode = " "
                            resseq_raw = int(d.get("auth_seq_id",
                                                    d.get("label_seq_id", "0")))
                            model.atoms.append(PDBAtom(
                                name=d.get("auth_atom_id", d.get("label_atom_id", "?")),
                                resname=d.get("auth_comp_id", d.get("label_comp_id", "?")),
                                chain=d.get("auth_asym_id", d.get("label_asym_id", "?")),
                                resseq=_encode_resseq_icode(resseq_raw, icode),
                                x=float(d["Cartn_x"]),
                                y=float(d["Cartn_y"]),
                                z=float(d["Cartn_z"]),
                                plddt=plddt,
                            ))
                        except (ValueError, KeyError):
                            continue
    return model if model.atoms else None


def load_model(path: str) -> Optional[PDBModel]:
    if path.endswith(".pdb"):
        m = parse_pdb(path)
        if m:
            return m
    if path.endswith(".cif"):
        return parse_cif_atom_site(path)
    return None


# ---------------------------------------------------------------------------
# chain assignment (PDB chain -> input chain)
# ---------------------------------------------------------------------------

_AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def longest_common_run(a: str, b: str) -> int:
    """Length of the longest contiguous residue run shared by two sequences
    (classic DP; O(len_a * len_b), fine for ~120-aa V domains). Robust to
    terminal tags, truncations and numbering offsets in structures."""
    if not a or not b:
        return 0
    prev = [0] * (len(b) + 1)
    best = 0
    for ca in a:
        cur = [0] * (len(b) + 1)
        for j, cb in enumerate(b, 1):
            if ca == cb:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best:
                    best = cur[j]
        prev = cur
    return best


def chain_sequence(pdb_chains: Dict[str, list], chain_id: str) -> str:
    """One-letter sequence of a PDB chain from its CA atoms (in resseq order)."""
    cas = sorted(((a.resseq, a.resname) for a in pdb_chains[chain_id]
                  if a.name == "CA"),
                 key=lambda t: (resseq_sort_key(t[0]), t[1]))
    return "".join(_AA3TO1.get(rn, "X") for _, rn in cas)


def sequence_identity(a: str, b: str, max_offset: int = 5) -> float:
    """Best position-wise identity over the shorter sequence, allowing a small
    terminal offset (terminal tags / truncation). O(max_offset * len)."""
    if not a or not b:
        return 0.0
    best = 0.0
    for offset in range(-max_offset, max_offset + 1):
        i0, j0 = max(0, offset), max(0, -offset)
        n = min(len(a) - i0, len(b) - j0)
        if n <= 0:
            continue
        same = sum(1 for k in range(n) if a[i0 + k] == b[j0 + k])
        best = max(best, same / n)
    return best


def match_pdb_chain(pdb_chains: Dict[str, list], donor_seq: str,
                    min_run: int = 20) -> Optional[str]:
    """Pick the PDB chain whose residue sequence shares the longest exact
    run with the donor sequence. First-residue matching is unreliable:
    unrelated VH and VL chains frequently share the same N-terminal residue,
    and two heavy domains even share the QVQL.. prefix."""
    best_cid, best_run = None, 0
    for cid in pdb_chains:
        run = longest_common_run(donor_seq, chain_sequence(pdb_chains, cid))
        if run > best_run:
            best_cid, best_run = cid, run
    return best_cid if best_run >= min_run else None


def match_pdb_chain_loose(pdb_chains: Dict[str, list], donor_seq: str,
                          min_identity: float = 0.70) -> Optional[str]:
    """Fallback chain match by global sequence identity.

    Used when no chain shares a long exact run (renumbered/tagged structures,
    or a sequence that differs from the model beyond the framework). Returns
    the best chain only when its identity clears ``min_identity``; otherwise
    None, so the caller can skip structure hints instead of annotating the
    wrong positions.
    """
    best_cid, best_id = None, 0.0
    tol = max(10, int(0.25 * len(donor_seq)))
    for cid in pdb_chains:
        s = chain_sequence(pdb_chains, cid)
        if not s or abs(len(s) - len(donor_seq)) > tol:
            continue  # wrong length for a V domain: never a valid match
        idn = sequence_identity(donor_seq, s)
        if idn > best_id:
            best_cid, best_id = cid, idn
    return best_cid if (best_cid is not None and best_id >= min_identity) else None


# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------

def _dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


# ---------------------------------------------------------------------------
# per-loop geometry (D3: loop-class weighting / position-set correction)
# ---------------------------------------------------------------------------

LOOP_ORDER = ("CDR1", "CDR2", "CDR3")


def _dihedral(p0, p1, p2, p3) -> Optional[float]:
    """Dihedral angle p0-p1-p2-p3 in degrees (None if degenerate)."""
    b0 = [p0[i] - p1[i] for i in range(3)]
    b1 = [p2[i] - p1[i] for i in range(3)]
    b2 = [p3[i] - p2[i] for i in range(3)]
    n = math.sqrt(sum(x * x for x in b1))
    if n < 1e-6:
        return None
    b1 = [x / n for x in b1]
    d0 = sum(b0[i] * b1[i] for i in range(3))
    d2 = sum(b2[i] * b1[i] for i in range(3))
    v = [b0[i] - d0 * b1[i] for i in range(3)]
    w = [b2[i] - d2 * b1[i] for i in range(3)]
    x = sum(v[i] * w[i] for i in range(3))
    cross = [b1[1] * v[2] - b1[2] * v[1],
             b1[2] * v[0] - b1[0] * v[2],
             b1[0] * v[1] - b1[1] * v[0]]
    y = sum(cross[i] * w[i] for i in range(3))
    return math.degrees(math.atan2(y, x))


def _torsion_class(deg: Optional[float]) -> str:
    """Coarse main-chain conformational class of a phi angle.

    A = right-handed alpha basin, B = beta basin, L = left-handed (glycine)
    basin, C = coil/other. Canonical loop classes (Chothia) are defined by
    this kind of main-chain conformation, so the string of these classes is a
    structural fingerprint of the loop's actual class.
    """
    if deg is None:
        return "C"
    if -100.0 <= deg <= -30.0:
        return "A"
    if -170.0 <= deg < -100.0:
        return "B"
    if 30.0 <= deg <= 100.0:
        return "L"
    return "C"


def _loop_conformation(by_res, chain_label, loop_resseqs):
    """Per-loop main-chain conformation fingerprint and regularity.

    ``regularity`` = fraction of loop residues whose phi lies in a standard
    (alpha/beta/left-handed) basin. Canonical classes only exist for
    well-ordered backbones; an irregular loop has no class to support, so the
    canonical-support weight is scaled down (see loopclass.py).
    """
    chain_res = sorted((r for (ch, r) in by_res if ch == chain_label),
                       key=resseq_sort_key)
    index = {r: i for i, r in enumerate(chain_res)}
    out = {}
    for loop, resseqs in loop_resseqs.items():
        chars = []
        regular = 0
        for r in resseqs:
            i = index.get(r)
            if i is None or i == 0 or i + 1 >= len(chain_res):
                continue
            at = {name: xyz for name, xyz in by_res.get((chain_label, r), [])}
            ap = {name: xyz for name, xyz
                  in by_res.get((chain_label, chain_res[i - 1]), [])}
            if not all(k in at for k in ("N", "CA", "C")) or "C" not in ap:
                continue
            phi = _dihedral(ap["C"], at["N"], at["CA"], at["C"])
            cls = _torsion_class(phi)
            chars.append(cls)
            if cls != "C":
                regular += 1
        n = len(chars)
        out[loop] = {
            "length": len(resseqs),
            "signature": "".join(chars),
            "regularity": round(regular / n, 3) if n else 0.0,
        }
    return out


# Reference (theoretical) maximum SASA per residue, Tien et al. 2013.
REF_SASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0,
    "CYS": 167.0, "GLU": 223.0, "GLN": 225.0, "GLY": 104.0,
    "HIS": 224.0, "ILE": 197.0, "LEU": 201.0, "LYS": 236.0,
    "MET": 224.0, "PHE": 240.0, "PRO": 159.0, "SER": 155.0,
    "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}

# Reference maximum side-chain SASA (A^2), side chain *excluding* CA, from the
# NACCESS Ala-X-Ala extended-tripeptide values shipped with FreeSASA
# (classifier_naccess.c; Hubbard & Thornton, NACCESS 1993).  These are the
# side-chain counterparts of REF_SASA and must not be used for whole-residue
# normalisation: REF_SASA already includes the backbone, so dividing a
# side-chain-only area by it compresses every value toward zero and biases the
# buried/exposed call by residue size.  Gly has no side chain beyond CA.
SIDECHAIN_REF_SASA = {
    "ALA": 63.94, "ARG": 196.61, "ASN": 102.94, "ASP": 98.72,
    "CYS": 92.33, "GLU": 130.37, "GLN": 136.52, "GLY": 0.0,
    "HIS": 143.99, "ILE": 133.94, "LEU": 138.90, "LYS": 158.49,
    "MET": 152.00, "PHE": 161.27, "PRO": 108.76, "SER": 73.18,
    "THR": 97.55, "TRP": 206.59, "TYR": 174.10, "VAL": 110.23,
}

# Bondi van der Waals radii (A) for the elements found in proteins.
VDW_RADIUS = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "SE": 1.90,
}

PROBE_RADIUS = 1.4  # water probe, as in FreeSASA's default Lee-Richards run


def _element_of(atom_name: str) -> str:
    """Derive the element symbol from a (protein) PDB atom name."""
    name = "".join(c for c in atom_name.upper() if c.isalpha())
    if not name:
        return "C"
    if name[:2] in VDW_RADIUS:          # SE, CL, BR ...
        return name[:2]
    return name[0]


def _fibonacci_sphere(n: int) -> List[Tuple[float, float, float]]:
    """Unit-sphere points from a Fibonacci lattice (deterministic, no RNG)."""
    pts = []
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - 2.0 * i / (n - 1)
        r = math.sqrt(max(0.0, 1.0 - y * y))
        theta = golden * i
        pts.append((math.cos(theta) * r, y, math.sin(theta) * r))
    return pts


def _shrake_rupley_buriedness(
    model: PDBModel,
    chain_label: str,
    resseq_to_pos: Dict[int, str],
    n_points: int = 92,
) -> Dict[str, Tuple[bool, float]]:
    """Dependency-free Shrake & Rupley (1973) solvent-accessible surface.

    Used whenever FreeSASA is unavailable **or** the structure file is not in
    PDB format (FreeSASA cannot read mmCIF). Operates on the in-memory model,
    so it works identically for PDB and CIF input and uses exactly the same
    coordinates as the contact/buriedness hints.

    Per atom, a Fibonacci-distributed set of probe-centre points on a sphere
    of radius ``r_vdw + 1.4 A`` is tested against every neighbouring atom; the
    accessible fraction of those points gives the atom's SASA. The residue
    SASA is normalised by the Tien et al. (2013) theoretical maximum.

    Returns {pos: (rel_sasa < 0.20, rel_sasa)} for residues of ``chain_label``.
    """
    heavy = model.heavy_atoms()
    if not heavy:
        return {}

    atoms = []
    for (ch, resseq), name, xyz in heavy:
        r = VDW_RADIUS.get(_element_of(name), 1.70) + PROBE_RADIUS
        atoms.append((ch, resseq, name, xyz, r))
    n = len(atoms)

    # Spatial hash with cell size = 2 * max radius so ±1 cell is sufficient.
    cell = 2.0 * max(a[4] for a in atoms)
    grid: Dict[Tuple[int, int, int], List[int]] = {}
    for idx, (_, _, _, xyz, _) in enumerate(atoms):
        key = (int(xyz[0] // cell), int(xyz[1] // cell), int(xyz[2] // cell))
        grid.setdefault(key, []).append(idx)

    # Pre-compute the neighbour list once (atoms whose spheres can overlap).
    neighbours: List[List[int]] = []
    for i, (_, _, _, (xi, yi, zi), ri) in enumerate(atoms):
        cx, cy, cz = int(xi // cell), int(yi // cell), int(zi // cell)
        cand: List[int] = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand.extend(grid.get((cx + dx, cy + dy, cz + dz), ()))
        ri2 = ri
        near = []
        for j in cand:
            if j == i:
                continue
            _, _, _, (xj, yj, zj), rj = atoms[j]
            # overlap possible only if centres are closer than ri + rj
            if (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2 < (ri2 + rj) ** 2:
                near.append(j)
        neighbours.append(near)

    sphere = _fibonacci_sphere(n_points)
    atom_sasa = [0.0] * n
    # For each neighbour list, store (x, y, z, r^2) to keep the inner loop tight.
    nb_data = [
        [(atoms[j][3][0], atoms[j][3][1], atoms[j][3][2], atoms[j][4] ** 2)
         for j in near]
        for near in neighbours
    ]
    for i, (_, _, _, (xi, yi, zi), ri) in enumerate(atoms):
        nb = nb_data[i]
        if not nb:
            atom_sasa[i] = 4.0 * math.pi * ri * ri
            continue
        acc = 0
        for (ux, uy, uz) in sphere:
            px, py, pz = xi + ux * ri, yi + uy * ri, zi + uz * ri
            exposed = True
            for (xj, yj, zj, rj2) in nb:
                if (px - xj) ** 2 + (py - yj) ** 2 + (pz - zj) ** 2 < rj2:
                    exposed = False
                    break
            if exposed:
                acc += 1
        atom_sasa[i] = 4.0 * math.pi * ri * ri * (acc / n_points)

    res_sasa: Dict[Tuple[str, int], float] = {}
    for i, (ch, resseq, _, _, _) in enumerate(atoms):
        res_sasa[(ch, resseq)] = res_sasa.get((ch, resseq), 0.0) + atom_sasa[i]

    # residue name (3-letter) from the model, for the reference-SASA lookup
    res_name: Dict[Tuple[str, int], str] = {}
    for a in model.atoms:
        res_name.setdefault((a.chain, a.resseq), a.resname.upper())

    out: Dict[str, Tuple[bool, float]] = {}
    for resseq, pos in resseq_to_pos.items():
        key = (chain_label, resseq)
        abs_sasa = res_sasa.get(key)
        rname = res_name.get(key)
        if abs_sasa is None or not rname or rname not in REF_SASA:
            continue
        rel = abs_sasa / REF_SASA[rname]
        out[pos] = (rel < 0.20, rel)
    return out


def _shrake_rupley_atom_areas(
    atoms: List[Tuple[str, int, str, Tuple[float, float, float], float]],
    n_points: int = 64,
) -> List[float]:
    """Per-atom SASA for a list of ``(chain, resseq, name, xyz, radius)``.

    ``radius`` already includes the probe radius.  A small brute-force path is
    used for short lists (isolated residues) and a spatial hash otherwise.
    """
    n = len(atoms)
    if n == 0:
        return []
    sphere = _fibonacci_sphere(n_points)
    if n <= 48:
        nb_data: List[List[Tuple[float, float, float, float]]] = []
        for i, (_, _, _, (xi, yi, zi), ri) in enumerate(atoms):
            near = []
            for j, (_, _, _, (xj, yj, zj), rj) in enumerate(atoms):
                if j == i:
                    continue
                if (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2 < (ri + rj) ** 2:
                    near.append((xj, yj, zj, rj * rj))
            nb_data.append(near)
    else:
        cell = 2.0 * max(a[4] for a in atoms)
        grid: Dict[Tuple[int, int, int], List[int]] = {}
        for idx, (_, _, _, xyz, _) in enumerate(atoms):
            grid.setdefault((int(xyz[0] // cell), int(xyz[1] // cell),
                             int(xyz[2] // cell)), []).append(idx)
        nb_data = []
        for i, (_, _, _, (xi, yi, zi), ri) in enumerate(atoms):
            cx, cy, cz = int(xi // cell), int(yi // cell), int(zi // cell)
            near = []
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for j in grid.get((cx + dx, cy + dy, cz + dz), ()):
                            if j == i:
                                continue
                            _, _, _, (xj, yj, zj), rj = atoms[j]
                            if (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2 < (ri + rj) ** 2:
                                near.append((xj, yj, zj, rj * rj))
            nb_data.append(near)

    areas = [0.0] * n
    for i, (_, _, _, (xi, yi, zi), ri) in enumerate(atoms):
        nb = nb_data[i]
        if not nb:
            areas[i] = 4.0 * math.pi * ri * ri
            continue
        acc = 0
        for (ux, uy, uz) in sphere:
            px, py, pz = xi + ux * ri, yi + uy * ri, zi + uz * ri
            exposed = True
            for (xj, yj, zj, rj2) in nb:
                if (px - xj) ** 2 + (py - yj) ** 2 + (pz - zj) ** 2 < rj2:
                    exposed = False
                    break
            if exposed:
                acc += 1
        areas[i] = 4.0 * math.pi * ri * ri * (acc / n_points)
    return areas


def _sidechain_relative_exposure(
    model: PDBModel,
    chain_label: str,
    resseq_to_pos: Dict[int, str],
    n_points: int = 64,
) -> Dict[str, float]:
    """Side-chain-only relative solvent exposure, per residue position.

    ``rel_sasa`` (whole-residue SASA / Tien max) is dominated by the backbone
    for extended beta-strand framework residues, which can make an exposed
    backbone hide a buried side chain.  Side-chain accessibility is the
    quantity that matters for a side-chain swap, so this reports the sum of
    the side-chain atoms' SASA divided by the NACCESS Ala-X-Ala maximum
    *side-chain* SASA (:data:`SIDECHAIN_REF_SASA`), not by the whole-residue
    reference.  Using the whole-residue reference here would put the values on
    a compressed scale and make burial depend on residue size.
    """
    heavy = model.heavy_atoms()
    if not heavy:
        return {}
    full: List[Tuple[str, int, str, Tuple[float, float, float], float]] = []
    by_res: Dict[Tuple[str, int], List[int]] = {}
    for idx, ((ch, resseq), name, xyz) in enumerate(heavy):
        r = VDW_RADIUS.get(_element_of(name), 1.70) + PROBE_RADIUS
        full.append((ch, resseq, name, xyz, r))
        by_res.setdefault((ch, resseq), []).append(idx)
    areas = _shrake_rupley_atom_areas(full, n_points)
    backbone = {"N", "CA", "C", "O"}
    res_name: Dict[Tuple[str, int], str] = {}
    for a in model.atoms:
        res_name.setdefault((a.chain, a.resseq), a.resname.upper())

    accessible: Dict[int, float] = {}
    for (ch, resseq), idxs in by_res.items():
        if ch != chain_label:
            continue
        sc_idx = [i for i in idxs if full[i][2] not in backbone]
        if not sc_idx:
            continue
        accessible[resseq] = sum(areas[i] for i in sc_idx)

    out: Dict[str, float] = {}
    for resseq, pos in resseq_to_pos.items():
        a = accessible.get(resseq)
        rname = res_name.get((chain_label, resseq))
        ref = SIDECHAIN_REF_SASA.get(rname or "")
        if a is None or not ref:
            continue
        out[pos] = round(max(0.0, min(1.0, a / ref)), 4)
    return out


def _try_freesasa_buriedness(
    pdb_path: str,
    chain_label: str,
    resseq_to_pos: Dict[int, str],
) -> Optional[Dict[str, Tuple[bool, float]]]:
    """Compute buriedness with FreeSASA if it is installed and readable.

    Returns None when FreeSASA is missing, the file is not a PDB (FreeSASA
    cannot read mmCIF), or FreeSASA raises for any reason. The caller then
    falls back to the in-process Shrake-Rupley implementation, so a CIF
    donor structure — or a malformed/unsupported PDB — never aborts a run.
    """
    try:
        import freesasa
        from collections import defaultdict

        structure = freesasa.Structure(pdb_path)
        result = freesasa.calc(structure)

        sasa_by_residue = defaultdict(float)
        residue_names = {}
        for i in range(structure.nAtoms()):
            chain = structure.chainLabel(i)
            res_num = structure.residueNumber(i)
            if isinstance(res_num, str):
                res_num = int(res_num.strip())
            sasa_by_residue[(chain, res_num)] += result.atomArea(i)
            residue_names[(chain, res_num)] = structure.residueName(i)

        buried = {}
        for resseq, pos in resseq_to_pos.items():
            key = (chain_label, resseq)
            if key in sasa_by_residue:
                resname = residue_names.get(key)
                if resname and resname in REF_SASA:
                    rel_sasa = sasa_by_residue[key] / REF_SASA[resname]
                    buried[pos] = (rel_sasa < 0.20, rel_sasa)
        return buried if buried else None
    except ImportError:
        return None
    except Exception:
        # FreeSASA only parses PDB; CIF input (and unusual PDB records) raise
        # here. Degrade to the built-in SASA instead of crashing the pipeline.
        return None


def looks_like_predicted_structure(path: str) -> bool:
    """Heuristic: does this structure file carry per-residue pLDDT in B-factor?

    Predictors (AF3, Boltz, ColabFold, OpenFold, ESMFold) usually name their
    outputs with a recognisable token or write a REMARK/TITLE/category that
    mentions the method or pLDDT. When neither is present we cannot tell a
    prediction's pLDDT from a crystallographic B-factor, so we return False
    and the caller emits a warning instead of silently ignoring either.
    """
    if not path:
        return False
    name = os.path.basename(path).lower()
    # Do NOT use the generic token "model": many experimental files are
    # named model.pdb / 1abc_model.pdb, and treating their temperature
    # factors as pLDDT would silently disable the structure evidence.
    if any(k in name for k in ("af3", "alphafold", "boltz", "colabfold",
                                "openfold", "esmfold")):
        return True
    try:
        with open(path, "rt", errors="ignore") as fh:
            head = "".join(fh.readline() for _ in range(80)).lower()
    except Exception:
        return False
    return any(k in head for k in ("alphafold", "boltz", "colabfold",
                                    "openfold", "esmfold", "plddt", "predicted"))


def _compute_buriedness(
    model: PDBModel,
    chain_label: str,
    resseq_to_pos: Dict[int, str],
    pdb_path: Optional[str] = None,
) -> Tuple[Dict[str, Tuple[bool, float]], str]:
    """Validated buriedness: FreeSASA for PDB when available, else Shrake-Rupley.

    Returns ({pos: (is_buried, rel_sasa)}, method_name).
    """
    is_pdb = bool(pdb_path) and pdb_path.lower().endswith((".pdb", ".ent"))
    if is_pdb and pdb_path is not None:
        data = _try_freesasa_buriedness(pdb_path, chain_label, resseq_to_pos)
        if data:
            return data, "freesasa"
    return _shrake_rupley_buriedness(model, chain_label, resseq_to_pos), "shrake-rupley"


def plddt_scale_for_model(model: PDBModel) -> float:
    """Return 100.0 for 0–1 pLDDT output, else 1.0 for native 0–100 pLDDT.

    AF3 and its derivatives normally write 0–100 into the B-factor column,
    but some pipelines/tools write probabilities in 0–1.  Treating a 0.85
    probability as 0.85 pLDDT would down-weight every structural feature by
    ~40x, so detect the scale once per model.
    """
    vals = [a.plddt for a in model.atoms
            if a.name == "CA" and a.plddt > 0]
    if vals and max(vals) <= 1.0:
        return 100.0
    return 1.0


def compute_hints(
    model: PDBModel,
    chain_label: str,
    position_map: Dict[str, int],
    cdr_positions: Dict[str, int],
    antigen_chains: Optional[List[str]] = None,
    partner_chains: Optional[List[str]] = None,
    pdb_path: Optional[str] = None,
    literature_positions: Optional[set] = None,
    use_plddt: bool = True,
    cdr_loops: Optional[Dict[str, str]] = None,
) -> StructureHints:
    """Compute per-position hints for a chain in the model.

    chain_label:  PDB chain id of the target chain (e.g. "H").
    position_map: {Kabat pos: residue number} for ALL residues of the chain.
    cdr_positions:{Kabat pos: residue number} for CDR residues only.
    pdb_path:     Optional path to PDB file for FreeSASA calculation.
    literature_positions: Optional set of positions with literature evidence
                         (vernier/canonical/interface). If provided, structural
                         evidence is only applied to these positions.
    use_plddt:    Interpret the B-factor column as an AF3 pLDDT score. Must be
                  False for experimental PDB/CIF files, whose B-factor is a
                  crystallographic temperature factor, not a confidence score.
    cdr_loops:    {CDR pos: "CDR1"|"CDR2"|"CDR3"}, enabling the per-loop
                  geometry that drives the loop-class position-set correction
                  (loopclass.py). Without it no loop keys are emitted and the
                  structure path is byte-identical to the previous behaviour.
    """
    heavy = model.heavy_atoms()
    by_res: Dict[Tuple[str, int], List] = {}
    for (ch, resseq), name, xyz in heavy:
        by_res.setdefault((ch, resseq), []).append((name, xyz))

    # which residues are CDR residues
    cdr_resseqs = {v for v in cdr_positions.values() if isinstance(v, int)}
    # chain-aware filtering is essential: AF3 numbers every chain from 1,
    # so resseq-only filtering would mix the target chain's own atoms into
    # the CDR/antigen pools and corrupt every contact hint.
    cdr_atoms = [a for a in heavy
                 if a[0][0] == chain_label and a[0][1] in cdr_resseqs]
    ag_atoms = ([a for a in heavy if a[0][0] in antigen_chains]
                if antigen_chains else [])
    # VH/VL partner chain (Fab only). A framework residue whose side chain
    # packs against the partner is under functional selection even when it
    # touches no CDR; the literature interface tables alone miss such
    # positions, so this is measured evidence rather than a literature set.
    partner_atoms = ([a for a in heavy if a[0][0] in partner_chains]
                     if partner_chains else [])

    # per-loop CDR atom pools (loop-class correction, D3). ``loop_lengths``
    # is the length DEFINED by the numbering/graft map; only loops whose
    # residues are all present in the model yield distances. A truncated loop
    # (fully or partially missing) therefore has no ``loop_min_dist`` entry,
    # and loopclass.py turns the whole correction into a no-op instead of
    # calling every framework residue "far" from an incomplete loop.
    loop_resseqs: Dict[str, set] = {}
    if cdr_loops:
        for pos, loop in cdr_loops.items():
            r = cdr_positions.get(pos)
            if isinstance(r, int) and loop in LOOP_ORDER:
                loop_resseqs.setdefault(loop, set()).add(r)
    loop_atoms: Dict[str, List] = {}
    loop_resseq_set: Dict[str, set] = {}
    for loop, rs in loop_resseqs.items():
        atoms = [a for a in heavy
                 if a[0][0] == chain_label and a[0][1] in rs]
        present = {a[0][1] for a in atoms}
        if present and present == rs:
            loop_atoms[loop] = atoms
            loop_resseq_set[loop] = present
    loop_lengths = {loop: len(rs) for loop, rs in loop_resseqs.items()}
    # Per-loop mean pLDDT: a canonical class only exists for a reliably
    # modelled loop, so the canonical claim is scaled by this confidence.
    loop_plddt: Dict[str, float] = {}
    loop_classes = _loop_conformation(
        by_res, chain_label,
        {k: sorted(v, key=resseq_sort_key) for k, v in loop_resseq_set.items()})
    loop_min_dist: Dict[str, Dict[str, float]] = {}
    loop_min_dist_sc: Dict[str, Dict[str, float]] = {}
    loop_contact_count: Dict[str, Dict[str, int]] = {}
    loop_contact_sc_count: Dict[str, Dict[str, int]] = {}

    # map resseq -> kabat pos
    resseq_to_pos = {v: k for k, v in position_map.items()}

    plddt_scale = plddt_scale_for_model(model) if use_plddt else 1.0
    if use_plddt:
        plddt_by_resseq: Dict[Tuple[str, int], float] = {}
        for a in model.atoms:
            if a.chain == chain_label and a.name == "CA" and a.plddt > 0:
                plddt_by_resseq.setdefault((chain_label, a.resseq),
                                           a.plddt * plddt_scale)
        for loop, rs in loop_resseq_set.items():
            vals = [plddt_by_resseq[(chain_label, r)]
                    for r in sorted(rs, key=resseq_sort_key)
                    if (chain_label, r) in plddt_by_resseq]
            if vals:
                loop_plddt[loop] = round(sum(vals) / len(vals), 2)

    # Extract pLDDT from model (AF3 B-factor column). Skipped for experimental
    # structures where the B-factor is a temperature factor, not pLDDT.
    plddt_by_pos: Dict[str, float] = {}
    if use_plddt:
        for a in model.atoms:
            if a.chain == chain_label and a.plddt > 0:
                pos = resseq_to_pos.get(a.resseq)
                if pos and pos not in plddt_by_pos:
                    plddt_by_pos[pos] = a.plddt * plddt_scale

    # Solvent accessibility from a validated implementation. FreeSASA is used
    # for PDB input; Shrake-Rupley (pure Python) covers CIF input and any
    # environment without FreeSASA. Both normalise by the same Tien et al.
    # reference so relSASA is directly comparable across the two paths.
    sasa_data, sasa_method = _compute_buriedness(
        model, chain_label, resseq_to_pos, pdb_path)
    # Side-chain-only relative exposure: the quantity that governs whether a
    # side-chain swap perturbs packing.  Preferred over whole-residue relSASA
    # for the buried classification when available.
    rel_sasa_sc = _sidechain_relative_exposure(model, chain_label, resseq_to_pos)

    # Build buried dict with a hysteresis confidence band.
    buried: Dict[str, Optional[bool]] = {}
    rel_sasa: Dict[str, float] = {}
    sb = SIDECHAIN_BURIAL
    for pos, (is_buried, sasa_val) in sasa_data.items():
        rel_sasa[pos] = sasa_val
        # Prefer side-chain exposure for the burial call: whole-residue SASA
        # can label a beta-strand residue exposed because of its backbone.
        sc_val = rel_sasa_sc.get(pos)
        if sc_val is not None:
            if sb["deadband_low"] <= sc_val <= sb["deadband_high"]:
                buried[pos] = None
            else:
                buried[pos] = sc_val < sb["buried_below"]
        elif 0.15 <= sasa_val <= 0.25:
            # relSASA 0.15-0.25 is within the numerical uncertainty of both
            # SASA engines and of what a side-chain swap can actually change.
            buried[pos] = None
        else:
            buried[pos] = is_buried
    # A position that only had a side-chain SASA entry still needs a buried
    # call (normally rel_sasa_sc keys are a subset of rel_sasa keys).
    for pos, sc_val in rel_sasa_sc.items():
        if pos in buried:
            continue
        if sb["deadband_low"] <= sc_val <= sb["deadband_high"]:
            buried[pos] = None
        else:
            buried[pos] = sc_val < sb["buried_below"]

    # Residue order per chain, used to exclude immediate sequence neighbours.
    # Covalent i±1 proximity (<4.5 A is normal for adjacent CA/backbone atoms)
    # is fixed by the polypeptide backbone and is not a functional contact;
    # counting it as CDR/framework packing would promote nearly every residue
    # at a loop boundary.
    chain_order: Dict[str, List[int]] = {}
    for (ch, resseq) in by_res:
        chain_order.setdefault(ch, []).append(resseq)
    chain_index: Dict[str, Dict[int, int]] = {}
    for ch, rs in chain_order.items():
        rs.sort(key=resseq_sort_key)
        chain_index[ch] = {r: i for i, r in enumerate(rs)}

    def _adjacent(ch1: str, r1: int, ch2: str, r2: int) -> bool:
        if ch1 != ch2:
            return False
        idx = chain_index.get(ch1, {})
        return abs(idx.get(r1, -999) - idx.get(r2, -999)) == 1

    cdr_contact: Dict[str, bool] = {}
    cdr_contact_sc: Dict[str, bool] = {}
    ag_contact: Dict[str, bool] = {}
    cdr_partners: Dict[str, List[str]] = {}
    cdr_partners_sc: Dict[str, List[str]] = {}
    partner_contact: Dict[str, bool] = {}
    partner_contact_sc: Dict[str, bool] = {}
    framework_nbr: Dict[str, int] = {}
    sidechain_atom_contacts: Dict[str, Dict[str, dict]] = {}
    for (ch, resseq), atoms in by_res.items():
        if ch != chain_label:
            continue
        pos = resseq_to_pos.get(resseq)
        if pos is None:
            continue
        # CDR contact: any heavy atom within 4.5 A of any CDR heavy atom.
        # All atoms of the residue are tested (not just the first one), so a
        # side-chain-mediated contact is not missed. We additionally record
        # whether the contact involves the framework SIDE CHAIN: contacts
        # mediated only by backbone atoms (N/CA/C/O) are fixed beta-sheet
        # geometry and are unchanged by a side-chain substitution, so they
        # must not be treated as functional CDR contacts during Step 3.
        backbone = {"N", "CA", "C", "O"}
        sidechain = [(n1, a1) for (n1, a1) in atoms if n1 not in backbone]
        partners = set()
        partners_sc = set()
        for (r2, _n2, a2) in cdr_atoms:
            ppos = resseq_to_pos.get(r2[1])
            if not ppos:
                continue
            if _adjacent(ch, resseq, r2[0], r2[1]):
                continue
            if any(_dist(a2, a1) < 4.5 for (_n1, a1) in atoms):
                partners.add(ppos)
            if sidechain and any(_dist(a2, a1) < 4.5 for (_n1, a1) in sidechain):
                partners_sc.add(ppos)
        cdr_contact[pos] = bool(partners)
        if partners:
            cdr_partners[pos] = sorted(partners)
        cdr_contact_sc[pos] = bool(partners_sc)
        if partners_sc:
            cdr_partners_sc[pos] = sorted(partners_sc)
        if ag_atoms:
            ag_contact[pos] = any(
                _dist(a2, a1) < 4.5
                for (r2, _n2, a2) in ag_atoms for (_n1, a1) in atoms
            )
        if partner_atoms:
            # Measured VH/VL packing contact. Backbone-only proximity is not
            # recorded as functional evidence for the same reason as CDR
            # contacts: a side-chain swap cannot change it.
            partner_contact[pos] = any(
                _dist(a2, a1) < 4.5
                for (r2, _n2, a2) in partner_atoms for (_n1, a1) in atoms
            )
            if sidechain:
                partner_contact_sc[pos] = any(
                    _dist(a2, a1) < 4.5
                    for (r2, _n2, a2) in partner_atoms for (_n1, a1) in sidechain
                )
        # Framework-packing neighbours: side-chain contacts to OTHER
        # framework residues of the same chain (CDRs excluded). A buried,
        # tightly packed framework position can be destabilised even by a
        # near-isosteric substitution (cavity creation); the sequence-only
        # 40 A^3 cutoff cannot see this.
        if sidechain:
            nbr = 0
            for (och, ores), oatoms in by_res.items():
                if och != chain_label or ores == resseq or ores in cdr_resseqs:
                    continue
                if _adjacent(chain_label, resseq, och, ores):
                    continue
                osc = [(n1, a1) for n1, a1 in oatoms
                       if n1 not in {"N", "CA", "C", "O"}]
                if any(_dist(a1, a2) < 4.5
                       for (_n1, a1) in sidechain for (_n2, a2) in osc):
                    nbr += 1
            framework_nbr[pos] = nbr
        # Atom-level side-chain contact profile. Records, per side-chain atom,
        # which CDR/antigen/partner atoms it approaches and how many
        # framework side chains pack against it. This lets back-mutation
        # scoring ask whether the atoms the donor adds relative to the human
        # residue actually do functional work (see chem_atoms.py), instead of
        # treating any side-chain contact as equivalent.
        if sidechain:
            prof: Dict[str, dict] = {}
            cdr_prof: Dict[str, dict] = {}
            for (n1, a1) in sidechain:
                best = None
                best_sc = None
                partners_atom = set()
                for (r2, n2, a2) in cdr_atoms:
                    ppos = resseq_to_pos.get(r2[1])
                    if not ppos:
                        continue
                    if _adjacent(ch, resseq, r2[0], r2[1]):
                        continue
                    dd = _dist(a1, a2)
                    if dd < 4.5:
                        partners_atom.add(ppos)
                        if best is None or dd < best:
                            best = dd
                        if n2 not in {"N", "CA", "C", "O"}:
                            if best_sc is None or dd < best_sc:
                                best_sc = dd
                if best is not None:
                    cdr_prof[n1] = {
                        "d": round(best, 2),
                        "d_sc": (round(best_sc, 2) if best_sc is not None else None),
                        "n": len(partners_atom),
                        "partners": sorted(partners_atom),
                    }
            if cdr_prof:
                prof["cdr"] = cdr_prof
            if ag_atoms:
                ag_prof: Dict[str, float] = {}
                for (n1, a1) in sidechain:
                    md = None
                    for (_r2, _n2, a2) in ag_atoms:
                        dd = _dist(a1, a2)
                        if md is None or dd < md:
                            md = dd
                    if md is not None and md < 4.5:
                        ag_prof[n1] = round(md, 2)
                if ag_prof:
                    prof["antigen"] = ag_prof
            if partner_atoms:
                pa_prof: Dict[str, float] = {}
                for (n1, a1) in sidechain:
                    md = None
                    for (_r2, _n2, a2) in partner_atoms:
                        dd = _dist(a1, a2)
                        if md is None or dd < md:
                            md = dd
                    if md is not None and md < 4.5:
                        pa_prof[n1] = round(md, 2)
                if pa_prof:
                    prof["partner"] = pa_prof
            packing_prof: Dict[str, int] = {}
            for (n1, a1) in sidechain:
                cnt = 0
                for (och, ores), oatoms in by_res.items():
                    if och != chain_label or ores == resseq or ores in cdr_resseqs:
                        continue
                    if _adjacent(chain_label, resseq, och, ores):
                        continue
                    osc = [(n2, a2) for (n2, a2) in oatoms
                           if n2 not in {"N", "CA", "C", "O"}]
                    if any(_dist(a1, a2) < 4.5 for (_n2, a2) in osc):
                        cnt += 1
                if cnt:
                    packing_prof[n1] = cnt
            if packing_prof:
                prof["packing"] = packing_prof
            if prof:
                sidechain_atom_contacts[pos] = prof
        # per-loop distance / contact profile (skip the loop's own residues)
        if loop_atoms:
            ld: Dict[str, float] = {}
            lc: Dict[str, int] = {}
            lc_sc: Dict[str, int] = {}
            lds: Dict[str, float] = {}
            for loop, latoms in loop_atoms.items():
                if resseq in loop_resseq_set[loop] or not atoms:
                    continue
                latoms_nb = [t for t in latoms
                             if not _adjacent(chain_label, resseq,
                                              t[0][0], t[0][1])]
                if not latoms_nb:
                    continue
                ld[loop] = min(_dist(a1, a2)
                               for (_n1, a1) in atoms
                               for (_r2, _n2, a2) in latoms_nb)
                if sidechain:
                    lds[loop] = min(_dist(a1, a2)
                                    for (_n1, a1) in sidechain
                                    for (_r2, _n2, a2) in latoms_nb)
                lc[loop] = len({r2[1] for (r2, _n2, a2) in latoms_nb
                                if any(_dist(a2, a1) < 4.5
                                       for (_n1, a1) in atoms)})
                lc_sc[loop] = len({r2[1] for (r2, _n2, a2) in latoms_nb
                                   if any(_dist(a2, a1) < 4.5
                                          for (_n1, a1) in sidechain)}) \
                    if sidechain else 0
            loop_min_dist[pos] = ld
            if lds:
                loop_min_dist_sc[pos] = lds
            loop_contact_count[pos] = lc
            loop_contact_sc_count[pos] = lc_sc

    # Disulfide bonds: two Cys SG atoms within 2.5 A are covalently bonded.
    # Recorded for the target chain so that only a *verified* disulfide (or a
    # conserved framework one) is protected from humanisation; an unpaired
    # (free) thiol is a developability liability and must not be frozen.
    cys_sg = [((ch, resseq), xyz)
              for (ch, resseq), atoms in by_res.items()
              for name, xyz in atoms if name == "SG"]
    disulfide: Dict[str, str] = {}
    for i in range(len(cys_sg)):
        (k1, x1) = cys_sg[i]
        for j in range(i + 1, len(cys_sg)):
            (k2, x2) = cys_sg[j]
            if _dist(x1, x2) > 2.5:
                continue
            p1 = resseq_to_pos.get(k1[1]) if k1[0] == chain_label else None
            p2 = resseq_to_pos.get(k2[1]) if k2[0] == chain_label else None
            if p1:
                disulfide[p1] = p2 or ""
            if p2:
                disulfide[p2] = p1 or ""

    # 方案5: 文献交叉验证 - 仅限文献位置集合
    # 如果提供了文献位置集合，仅在这些位置应用结构证据
    if literature_positions is not None:
        for pos in list(buried.keys()):
            if pos not in literature_positions:
                del buried[pos]
        for pos in list(cdr_contact.keys()):
            if pos not in literature_positions:
                del cdr_contact[pos]
        for pos in list(cdr_contact_sc.keys()):
            if pos not in literature_positions:
                del cdr_contact_sc[pos]
        for pos in list(ag_contact.keys()):
            if pos not in literature_positions:
                del ag_contact[pos]
        for pos in list(sidechain_atom_contacts.keys()):
            if pos not in literature_positions:
                del sidechain_atom_contacts[pos]
        for pos in list(rel_sasa_sc.keys()):
            if pos not in literature_positions:
                del rel_sasa_sc[pos]
        for pos in list(loop_min_dist.keys()):
            if pos not in literature_positions:
                del loop_min_dist[pos]
                loop_min_dist_sc.pop(pos, None)
                loop_contact_count.pop(pos, None)
                loop_contact_sc_count.pop(pos, None)

    return StructureHints({
        "buried": buried,
        "cdr_contact": cdr_contact,
        "cdr_contact_sc": cdr_contact_sc,
        "antigen_contact": ag_contact,
        "cdr_partners": cdr_partners,
        "cdr_partners_sc": cdr_partners_sc,
        "partner_contact": partner_contact,
        "partner_contact_sc": partner_contact_sc,
        "framework_nbr": framework_nbr,
        "sidechain_atom_contacts": sidechain_atom_contacts,
        "plddt": plddt_by_pos,
        "rel_sasa": rel_sasa,
        "rel_sasa_sc": rel_sasa_sc,
        "sasa_method": sasa_method,
        "disulfide": disulfide,
        "loop_min_dist": loop_min_dist,
        "loop_min_dist_sc": loop_min_dist_sc,
        "loop_contacts": loop_contact_count,
        "loop_contacts_sc": loop_contact_sc_count,
        "loop_lengths": loop_lengths,
        "loop_classes": loop_classes,
        "loop_plddt": loop_plddt,
        "n_models": 1,
    })


def compute_multi_model_consensus(
    pdb_paths: List[str],
    chain_label: str,
    position_map: Dict[str, int],
    cdr_positions: Dict[str, int],
    antigen_chains: Optional[List[str]] = None,
    partner_chains: Optional[List[str]] = None,
    min_consensus: Optional[int] = None,
    use_plddt: bool = True,
    cdr_loops: Optional[Dict[str, str]] = None,
) -> StructureHints:
    """Compute structure hints from multiple models (e.g., AF3 rank_1-N).

    Buried / CDR-contact / antigen-contact calls require a majority of the
    models to agree. By default the threshold is the same fractional majority
    used by the loop-class correction (``LOOP_CLASS["vote_fraction"]``, i.e.
    2-of-3, 3-of-5), so every structure signal in a run uses one consistent
    voting rule. CDR partner lists are unioned across models, and pLDDT /
    relSASA are averaged, so the structure-derived features consumed by
    Step 3 (minimal reversion, paratope grafting) are all preserved.
    Per-loop geometry (``cdr_loops``) is aggregated with medians / votes so
    the loop-class correction is not driven by a single outlier model.

    Args:
        pdb_paths: PDB file paths (e.g. rank_1.pdb ... rank_N.pdb)
        chain_label: PDB chain id of the target chain
        position_map: {Kabat pos: residue number}
        cdr_positions: {Kabat pos: residue number} for CDR residues
        antigen_chains: Optional antigen chain ids
        partner_chains: Optional partner (VH/VL) chain ids for Fab interface hints
        min_consensus: Legacy explicit override; when None (default) the
            fractional-majority rule is used
        use_plddt: Interpret the B-factor column as an AF3 pLDDT score.
        cdr_loops: {CDR pos: loop} passed through to compute_hints.

    Returns:
        Consensus StructureHints (all fields populated when available).
    """
    if not pdb_paths:
        return StructureHints()

    buried_votes: Dict[str, List[bool]] = {}
    cdr_votes: Dict[str, List[bool]] = {}
    cdr_sc_votes: Dict[str, List[bool]] = {}
    ag_votes: Dict[str, List[bool]] = {}
    partners_all: Dict[str, set] = {}
    partners_sc_all: Dict[str, set] = {}
    plddt_vals: Dict[str, List[float]] = {}
    sasa_vals: Dict[str, List[float]] = {}
    loop_dist_vals: Dict[str, Dict[str, List[float]]] = {}
    loop_dist_sc_vals: Dict[str, Dict[str, List[float]]] = {}
    loop_cnt_vals: Dict[str, Dict[str, List[int]]] = {}
    loop_sc_vals: Dict[str, Dict[str, List[int]]] = {}
    loop_len_vals: Dict[str, List[int]] = {}
    loop_cls_vals: Dict[str, List[dict]] = {}
    loop_plddt_vals: Dict[str, List[float]] = {}
    loop_shell_votes: Dict[str, Dict[str, int]] = {}
    loop_contact_votes: Dict[str, Dict[str, int]] = {}
    loop_buried_votes: Dict[str, int] = {}
    disulfide_votes: Dict[str, List[str]] = {}
    partner_votes: Dict[str, List[bool]] = {}
    partner_sc_votes: Dict[str, List[bool]] = {}
    framework_nbr_vals: Dict[str, List[int]] = {}
    sasa_sc_vals: Dict[str, List[float]] = {}
    atom_contact_vals: Dict[tuple, List] = {}
    n_models = 0

    for pdb_path in pdb_paths:
        if not os.path.exists(pdb_path):
            continue
        model = load_model(pdb_path)
        if not model:
            continue
        hints = compute_hints(
            model, chain_label, position_map, cdr_positions,
            antigen_chains, partner_chains=partner_chains,
            pdb_path=pdb_path, use_plddt=use_plddt, cdr_loops=cdr_loops,
        )
        n_models += 1
        for pos, v in (hints.data.get("buried") or {}).items():
            if v is not None:
                buried_votes.setdefault(pos, []).append(v)
        for pos, v in (hints.data.get("cdr_contact") or {}).items():
            cdr_votes.setdefault(pos, []).append(bool(v))
        for pos, v in (hints.data.get("cdr_contact_sc") or {}).items():
            cdr_sc_votes.setdefault(pos, []).append(bool(v))
        for pos, v in (hints.data.get("antigen_contact") or {}).items():
            ag_votes.setdefault(pos, []).append(bool(v))
        for pos, ps in (hints.data.get("cdr_partners") or {}).items():
            partners_all.setdefault(pos, set()).update(ps)
        for pos, ps in (hints.data.get("cdr_partners_sc") or {}).items():
            partners_sc_all.setdefault(pos, set()).update(ps)
        for pos, v in (hints.data.get("plddt") or {}).items():
            plddt_vals.setdefault(pos, []).append(v)
        for pos, v in (hints.data.get("rel_sasa") or {}).items():
            sasa_vals.setdefault(pos, []).append(v)
        for pos, partner in (hints.data.get("disulfide") or {}).items():
            disulfide_votes.setdefault(pos, []).append(partner)
        for pos, v in (hints.data.get("partner_contact") or {}).items():
            partner_votes.setdefault(pos, []).append(bool(v))
        for pos, v in (hints.data.get("partner_contact_sc") or {}).items():
            partner_sc_votes.setdefault(pos, []).append(bool(v))
        for pos, v in (hints.data.get("framework_nbr") or {}).items():
            framework_nbr_vals.setdefault(pos, []).append(int(v))
        for pos, v in (hints.data.get("rel_sasa_sc") or {}).items():
            sasa_sc_vals.setdefault(pos, []).append(float(v))
        for pos, prof in (hints.data.get("sidechain_atom_contacts") or {}).items():
            for channel, amap in prof.items():
                for atom, val in amap.items():
                    atom_contact_vals.setdefault((pos, channel, atom), []).append(val)
        for pos, per_loop in (hints.data.get("loop_min_dist") or {}).items():
            for loop, d in per_loop.items():
                loop_dist_vals.setdefault(pos, {}).setdefault(loop, []).append(d)
        for pos, per_loop in (hints.data.get("loop_min_dist_sc") or {}).items():
            for loop, d in per_loop.items():
                loop_dist_sc_vals.setdefault(pos, {}).setdefault(loop, []).append(d)
        for pos, per_loop in (hints.data.get("loop_contacts") or {}).items():
            for loop, n in per_loop.items():
                loop_cnt_vals.setdefault(pos, {}).setdefault(loop, []).append(n)
        for pos, per_loop in (hints.data.get("loop_contacts_sc") or {}).items():
            for loop, n in per_loop.items():
                loop_sc_vals.setdefault(pos, {}).setdefault(loop, []).append(n)
        for loop, n in (hints.data.get("loop_lengths") or {}).items():
            loop_len_vals.setdefault(loop, []).append(n)
        for loop, info in (hints.data.get("loop_classes") or {}).items():
            loop_cls_vals.setdefault(loop, []).append(info)
        for loop, v in (hints.data.get("loop_plddt") or {}).items():
            loop_plddt_vals.setdefault(loop, []).append(float(v))
        # Per-model votes for the measured shell evidence: a residue must be
        # in the second shell of the same loop in most models, otherwise a
        # single noisy model could create a feature.
        from .loopclass import is_buriedish, shell_evidence
        for pos in (hints.data.get("loop_min_dist_sc") or {}):
            for loop, kind in shell_evidence(hints, chain_label, pos).items():
                table = (loop_shell_votes if kind == "shell"
                         else loop_contact_votes)
                table.setdefault(pos, {}).setdefault(loop, 0)
                table[pos][loop] += 1
            if is_buriedish(hints, chain_label, pos):
                loop_buried_votes[pos] = loop_buried_votes.get(pos, 0) + 1

    if n_models == 0:
        return StructureHints()
    # Agreement threshold. The default is the same fractional-majority rule
    # used by the loop-class correction (LOOP_CLASS["vote_fraction"], 60%):
    # 2-of-3, 3-of-5, ... ``min_consensus`` remains available as an explicit
    # legacy override but is no longer used by the pipeline, because a fixed
    # 3-of-3 requirement turned three AF3 seeds into a unanimity vote while
    # the shell evidence in the very same run used 2-of-3.
    if min_consensus is not None:
        thr = min(max(1, min_consensus), n_models)
    else:
        from .loopclass import vote_threshold
        thr = vote_threshold(n_models)

    consensus_buried: Dict[str, Optional[bool]] = {}
    for pos, vs in buried_votes.items():
        if len(vs) >= thr:
            t = sum(1 for v in vs if v)
            f = len(vs) - t
            consensus_buried[pos] = True if t >= thr else (False if f >= thr else None)

    consensus_cdr = {
        pos: sum(1 for v in vs if v) >= thr
        for pos, vs in cdr_votes.items() if len(vs) >= thr
    }
    consensus_cdr_sc = {
        pos: sum(1 for v in vs if v) >= thr
        for pos, vs in cdr_sc_votes.items() if len(vs) >= thr
    }
    consensus_ag = {
        pos: sum(1 for v in vs if v) >= thr
        for pos, vs in ag_votes.items() if len(vs) >= thr
    }
    consensus_partners = {
        pos: sorted(ps) for pos, ps in partners_all.items() if ps
    }
    consensus_partners_sc = {
        pos: sorted(ps) for pos, ps in partners_sc_all.items() if ps
    }
    avg_plddt = {p: sum(v) / len(v) for p, v in plddt_vals.items() if v}
    avg_sasa = {p: sum(v) / len(v) for p, v in sasa_vals.items() if v}
    consensus_partner = {
        pos: sum(1 for v in vs if v) >= thr
        for pos, vs in partner_votes.items() if len(vs) >= thr
    }
    consensus_partner_sc = {
        pos: sum(1 for v in vs if v) >= thr
        for pos, vs in partner_sc_votes.items() if len(vs) >= thr
    }
    consensus_framework_nbr = {
        pos: int(statistics.median(vs)) for pos, vs in framework_nbr_vals.items()
    }
    avg_sasa_sc = {p: sum(v) / len(v) for p, v in sasa_sc_vals.items() if v}
    consensus_atom_contacts: Dict[str, Dict[str, dict]] = {}
    for (pos, channel, atom), vals in atom_contact_vals.items():
        if len(vals) < thr:
            continue
        if channel == "cdr":
            ds = [float(v["d"]) for v in vals if isinstance(v, dict) and "d" in v]
            if not ds:
                continue
            dscs = [float(v["d_sc"]) for v in vals
                    if isinstance(v, dict) and v.get("d_sc") is not None]
            ns = [int(v.get("n", 1)) for v in vals if isinstance(v, dict)]
            partner_counts: Dict[str, int] = {}
            for v in vals:
                if not isinstance(v, dict):
                    continue
                for p in v.get("partners") or []:
                    partner_counts[p] = partner_counts.get(p, 0) + 1
            consensus_atom_contacts.setdefault(pos, {}).setdefault(channel, {})[atom] = {
                "d": round(statistics.median(ds), 2),
                "d_sc": (round(statistics.median(dscs), 2) if dscs else None),
                "n": int(statistics.median(ns)) if ns else 1,
                "partners": sorted(p for p, cnt in partner_counts.items()
                                  if cnt >= thr),
            }
        elif channel in ("antigen", "partner"):
            consensus_atom_contacts.setdefault(pos, {}).setdefault(channel, {})[atom] = round(
                float(statistics.median(vals)), 2)
        elif channel == "packing":
            consensus_atom_contacts.setdefault(pos, {}).setdefault(channel, {})[atom] = int(
                statistics.median(vals))
    consensus_disulfide: Dict[str, str] = {}
    for pos, ps in disulfide_votes.items():
        # Every entry here is a string: a partner position, or "" for an
        # inter-chain bond. Both mean "bonded" and must be preserved.
        bonded = [p for p in ps if p is not None]
        if len(bonded) >= thr:
            consensus_disulfide[pos] = Counter(bonded).most_common(1)[0][0]

    # per-loop geometry: median distance / count, modal length & class
    consensus_loop_dist = {
        pos: {loop: statistics.median(ds) for loop, ds in per_loop.items()}
        for pos, per_loop in loop_dist_vals.items()
    }
    consensus_loop_dist_sc = {
        pos: {loop: statistics.median(ds) for loop, ds in per_loop.items()}
        for pos, per_loop in loop_dist_sc_vals.items()
    }
    consensus_loop_cnt = {
        pos: {loop: int(statistics.median(ns)) for loop, ns in per_loop.items()}
        for pos, per_loop in loop_cnt_vals.items()
    }
    consensus_loop_sc = {
        pos: {loop: int(statistics.median(ns)) for loop, ns in per_loop.items()}
        for pos, per_loop in loop_sc_vals.items()
    }
    consensus_loop_len = {
        loop: Counter(ns).most_common(1)[0][0] for loop, ns in loop_len_vals.items()
    }
    consensus_loop_cls: Dict[str, dict] = {}
    for loop, infos in loop_cls_vals.items():
        sig = Counter(i.get("signature", "") for i in infos).most_common(1)[0][0]
        regs = [i.get("regularity", 0.0) for i in infos
                if i.get("signature", "") == sig]
        consensus_loop_cls[loop] = {
            "length": Counter(i.get("length", 0) for i in infos).most_common(1)[0][0],
            "signature": sig,
            "regularity": round(statistics.median(regs), 3) if regs else 0.0,
        }

    return StructureHints({
        "buried": consensus_buried,
        "cdr_contact": consensus_cdr,
        "cdr_contact_sc": consensus_cdr_sc,
        "antigen_contact": consensus_ag,
        "cdr_partners": consensus_partners,
        "cdr_partners_sc": consensus_partners_sc,
        "partner_contact": consensus_partner,
        "partner_contact_sc": consensus_partner_sc,
        "framework_nbr": consensus_framework_nbr,
        "sidechain_atom_contacts": consensus_atom_contacts,
        "plddt": avg_plddt,
        "rel_sasa": avg_sasa,
        "rel_sasa_sc": avg_sasa_sc,
        "sasa_method": "freesasa+shrake-rupley",
        "disulfide": consensus_disulfide,
        "loop_min_dist": consensus_loop_dist,
        "loop_min_dist_sc": consensus_loop_dist_sc,
        "loop_contacts": consensus_loop_cnt,
        "loop_contacts_sc": consensus_loop_sc,
        "loop_lengths": consensus_loop_len,
        "loop_classes": consensus_loop_cls,
        "loop_plddt": {loop: statistics.median(vs)
                       for loop, vs in loop_plddt_vals.items()},
        "loop_shell_votes": loop_shell_votes,
        "loop_contact_votes": loop_contact_votes,
        "loop_buried_votes": loop_buried_votes,
        "n_models": n_models,
    })


def cdr_rmsd(model_a: PDBModel, model_b: PDBModel, resseqs: List[int]) -> Optional[float]:
    """CA-based RMSD of a residue subset between two models in the SAME frame
    (no superposition). Kept for callers that already share a coordinate
    frame; use ``structure_rmsd`` for independently predicted models."""
    def ca(model):
        out = {}
        for a in model.atoms:
            if a.name == "CA":
                out[(a.chain, a.resseq)] = (a.x, a.y, a.z)
        return out

    ca_a, ca_b = ca(model_a), ca(model_b)
    pairs = []
    for ch in set(k[0] for k in ca_a) & set(k[0] for k in ca_b):
        for resseq in resseqs:
            if (ch, resseq) in ca_a and (ch, resseq) in ca_b:
                pairs.append((ca_a[(ch, resseq)], ca_b[(ch, resseq)]))
    if not pairs:
        return None
    s = sum(_dist(a, b) ** 2 for a, b in pairs)
    return math.sqrt(s / len(pairs))


# ---------------------------------------------------------------------------
# Superposition + CDR-RMSD validation (AF3 variant structures)
# ---------------------------------------------------------------------------

def ca_map(model: PDBModel, chain: str) -> Dict[int, Tuple[float, float, float]]:
    """{resseq: CA xyz} for one chain."""
    return {a.resseq: (a.x, a.y, a.z)
            for a in model.atoms if a.chain == chain and a.name == "CA"}


def kabsch_superpose(
    mobile: List[Tuple[float, float, float]],
    target: List[Tuple[float, float, float]],
):
    """Least-squares superposition of ``mobile`` onto ``target`` (Horn 1987).

    Returns ``(rmsd, R, t)`` where R is a 3x3 rotation matrix and t a
    translation, such that ``R @ mobile_i + t ~= target_i``. Pure stdlib
    (quaternion power iteration); no numpy required.
    """
    n = len(mobile)
    if n == 0 or n != len(target):
        return None
    cm = [sum(p[i] for p in mobile) / n for i in range(3)]
    ct = [sum(p[i] for p in target) / n for i in range(3)]
    P = [[p[i] - cm[i] for i in range(3)] for p in mobile]
    Q = [[p[i] - ct[i] for i in range(3)] for p in target]

    # covariance S = sum p_i q_i^T
    S = [[sum(P[k][i] * Q[k][j] for k in range(n)) for j in range(3)]
         for i in range(3)]
    Sxx, Sxy, Sxz = S[0]
    Syx, Syy, Syz = S[1]
    Szx, Szy, Szz = S[2]
    N = [
        [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
        [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
        [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
        [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ]
    # Shift eigenvalues positive so power iteration finds the LARGEST
    # algebraic eigenvalue (the rotation solution), not the largest-magnitude
    # eigenvalue (which can be negative for elongated/collinear point sets).
    # The Horn matrix trace is always 0, so we use a Gershgorin-type bound:
    # c = max row sum of |N[i][j]| guarantees all eigenvalues of N + c*I
    # are >= 0, making the desired eigenvalue the unique largest.
    shift = max(sum(abs(N[i][j]) for j in range(4)) for i in range(4))
    for i in range(4):
        N[i][i] += shift
    # Power iteration with convergence check (relative eigenvector change).
    v = [1.0, 0.0, 0.0, 0.0]
    for _ in range(500):
        w = [sum(N[i][j] * v[j] for j in range(4)) for i in range(4)]
        norm = math.sqrt(sum(x * x for x in w))
        if norm < 1e-12:
            break
        v_new = [x / norm for x in w]
        delta = sum((v_new[i] - v[i]) ** 2 for i in range(4))
        v = v_new
        if delta < 1e-20:
            break
    qw, qx, qy, qz = v
    R = [
        [qw * qw + qx * qx - qy * qy - qz * qz, 2 * (qx * qy - qw * qz),
         2 * (qx * qz + qw * qy)],
        [2 * (qx * qy + qw * qz), qw * qw - qx * qx + qy * qy - qz * qz,
         2 * (qy * qz - qw * qx)],
        [2 * (qx * qz - qw * qy), 2 * (qy * qz + qw * qx),
         qw * qw - qx * qx - qy * qy + qz * qz],
    ]
    t = [ct[i] - sum(R[i][j] * cm[j] for j in range(3)) for i in range(3)]
    s = 0.0
    for p, q in zip(mobile, target):
        rp = [sum(R[i][j] * p[j] for j in range(3)) + t[i] for i in range(3)]
        s += _dist(rp, q) ** 2
    return math.sqrt(s / n), R, tuple(t)


def _apply(R, t, pt):
    return tuple(sum(R[i][j] * pt[j] for j in range(3)) + t[i] for i in range(3))


def count_clashes(model: PDBModel, min_dist: float = 2.0) -> Dict:
    """Count inter-residue heavy-atom clashes below ``min_dist`` (grid-accelerated).

    Covalent bonds are excluded: the peptide C(i)-N(i+1) bond and disulfide
    SG-SG bonds are not steric clashes even though their length is below
    ``min_dist``.

    Returns ``{n_clashes, worst, examples}``; ``examples`` are
    ``(chain,resseq,atom,chain,resseq,atom,distance)`` tuples (up to 5).
    """
    heavy = model.heavy_atoms()  # [((ch, resseq), name, xyz)]
    if len(heavy) < 2:
        return {"n_clashes": 0, "worst": None, "examples": []}
    cell = max(min_dist, 0.1)
    grid: Dict[Tuple[int, int, int], List[int]] = {}
    key_of = [(int(math.floor(xyz[0] / cell)),
               int(math.floor(xyz[1] / cell)),
               int(math.floor(xyz[2] / cell))) for _, _, xyz in heavy]
    for i, k in enumerate(key_of):
        grid.setdefault(k, []).append(i)
    n_clashes = 0
    worst = None
    examples = []
    for i, ((res_i, name_i, xyz_i), k) in enumerate(zip(heavy, key_of)):
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in grid.get((k[0] + dx, k[1] + dy, k[2] + dz), ()):
                        if j <= i:
                            continue
                        res_j, name_j, xyz_j = heavy[j]
                        if res_i == res_j:
                            continue
                        same_chain = res_i[0] == res_j[0]
                        adjacent = same_chain and abs(res_i[1] - res_j[1]) == 1
                        if adjacent and {name_i, name_j} == {"C", "N"}:
                            continue
                        d = _dist(xyz_i, xyz_j)
                        if (name_i == "SG" and name_j == "SG"
                                and d < 2.5):
                            continue
                        if d < min_dist:
                            n_clashes += 1
                            if worst is None or d < worst:
                                worst = d
                            if len(examples) < 5:
                                examples.append(
                                    (res_i[0], res_i[1], name_i,
                                     res_j[0], res_j[1], name_j, round(d, 2)))
    return {"n_clashes": n_clashes,
            "worst": round(worst, 2) if worst is not None else None,
            "examples": examples}


def _pos_key(pos: str):
    return (int("".join(c for c in pos if c.isdigit())), pos)


def _get_fr_region(pos: str, chain_type: str) -> str:
    """Get FR/CDR region label from a Kabat position string.

    Uses the same CDR windows as ``schemespec.cdr_windows("kabat","kabat")``
    so CDR positions are correctly labelled (CDR1/CDR2/CDR3) rather than
    being silently folded into an FR region.  The caller only collects FR
    labels into ``fr_regions``; CDR labels are ignored, which is the
    intended behaviour.

    VH: FR1 1-30, CDR1 31-35, FR2 36-49, CDR2 50-65, FR3 66-92,
        CDR3 93-102, FR4 103-113
    VL: FR1 1-23, CDR1 24-34, FR2 35-49, CDR2 50-56, FR3 57-88,
        CDR3 89-97, FR4 98-107
    """
    # Extract numeric position from strings like "H31", "H100A", "L27E"
    num_str = ""
    for c in pos[1:]:  # Skip chain letter
        if c.isdigit():
            num_str += c
        elif num_str:  # Stop at first non-digit after digits
            break

    if not num_str:
        return "FR4"  # Default for unknown positions

    num = int(num_str)

    # CDR windows (matching schemespec.cdr_windows for kabat/kabat)
    if chain_type == "H":
        if 31 <= num <= 35:
            return "CDR1"
        if 50 <= num <= 65:
            return "CDR2"
        if 93 <= num <= 102:
            return "CDR3"
        if num <= 30:
            return "FR1"
        if num <= 49:
            return "FR2"
        if num <= 92:
            return "FR3"
        return "FR4"
    else:  # L chain
        if 24 <= num <= 34:
            return "CDR1"
        if 50 <= num <= 56:
            return "CDR2"
        if 89 <= num <= 97:
            return "CDR3"
        if num <= 23:
            return "FR1"
        if num <= 49:
            return "FR2"
        if num <= 88:
            return "FR3"
        return "FR4"


def structure_rmsd(
    donor_model: PDBModel,
    donor_chain: str,
    donor_pos_to_resseq: Dict[str, int],
    variant_model: PDBModel,
    variant_chain: str,
    variant_pos_to_resseq: Dict[str, int],
    cdr_sets: Dict[str, set],
    framework_positions: set,
    chain_type: str = "H",
    pos_regions: Optional[Dict[str, str]] = None,
) -> Dict:
    """Superpose a variant on the donor framework, then measure CDR CA-RMSD.

    ``*_pos_to_resseq`` are {Kabat pos: PDB residue number} maps. Returns
    ``{cdr_rmsd, fr_rmsd, n_cdr, n_fr, per_cdr, per_fr}`` (RMSD in Angstrom, None when
    there is not enough aligned structure).

    ``framework_positions`` defines the FR1-FR3 fit set. ``pos_regions`` is an
    optional {Kabat pos: region} map (from the donor NumberedChain); when given,
    ``per_fr`` is reported over every FR position present in both structures,
    including FR4. FR4 is deliberately *not* part of the fit (its sequence comes
    from the human J gene, so the deviation is measured post-fit and reveals how
    much the J-region swap perturbs the CDR3-adjacent backbone).
    """
    dca = ca_map(donor_model, donor_chain)
    vca = ca_map(variant_model, variant_chain)

    def xyz_map(pos_to_resseq, ca):
        out = {}
        for pos, resseq in pos_to_resseq.items():
            if resseq in ca:
                out[pos] = ca[resseq]
        return out

    dxyz = xyz_map(donor_pos_to_resseq, dca)
    vxyz = xyz_map(variant_pos_to_resseq, vca)

    fr_common = [p for p in sorted(framework_positions, key=_pos_key)
                 if p in dxyz and p in vxyz]
    if len(fr_common) < 3:
        return {"cdr_rmsd": None, "fr_rmsd": None, "n_cdr": 0,
                "n_fr": len(fr_common), "per_cdr": {}, "per_fr": {}}
    fit = kabsch_superpose([dxyz[p] for p in fr_common],
                           [vxyz[p] for p in fr_common])
    if fit is None:
        return {"cdr_rmsd": None, "fr_rmsd": None, "n_cdr": 0,
                "n_fr": len(fr_common), "per_cdr": {}, "per_fr": {}}
    fr_rmsd, R, t = fit

    per_cdr: Dict[str, Optional[float]] = {}
    all_pairs: List[float] = []
    for name, posset in cdr_sets.items():
        common = [p for p in sorted(posset, key=_pos_key)
                  if p in dxyz and p in vxyz]
        if not common:
            per_cdr[name] = None
            continue
        ss = sum(_dist(_apply(R, t, dxyz[p]), vxyz[p]) ** 2 for p in common)
        per_cdr[name] = round(math.sqrt(ss / len(common)), 3)
        all_pairs.extend(
            _dist(_apply(R, t, dxyz[p]), vxyz[p]) for p in common)

    cdr_rmsd = (round(math.sqrt(sum(d * d for d in all_pairs) / len(all_pairs)), 3)
                if all_pairs else None)
    
    # Calculate per-FR RMSD (FR1, FR2, FR3, FR4). With pos_regions, measure
    # every FR position present in both structures (FR4 included, post-fit);
    # otherwise fall back to the fitted FR1-FR3 positions.
    per_fr: Dict[str, Optional[float]] = {}
    fr_regions: Dict[str, List[str]] = {"FR1": [], "FR2": [], "FR3": [], "FR4": []}
    if pos_regions:
        for p in (set(dxyz) & set(vxyz)):
            region = pos_regions.get(p)
            if region in fr_regions:
                fr_regions[region].append(p)
    else:
        for p in fr_common:
            region = _get_fr_region(p, chain_type)
            fr_regions[region].append(p)
    
    for region, positions in fr_regions.items():
        if not positions:
            per_fr[region] = None
            continue
        ss = sum(_dist(_apply(R, t, dxyz[p]), vxyz[p]) ** 2 for p in positions)
        per_fr[region] = round(math.sqrt(ss / len(positions)), 3)
    
    return {
        "cdr_rmsd": cdr_rmsd,
        "fr_rmsd": round(fr_rmsd, 3),
        "n_cdr": len(all_pairs),
        "n_fr": len(fr_common),
        "per_cdr": per_cdr,
        "per_fr": per_fr,
    }


# ---------------------------------------------------------------------------
# AF3 runner
# ---------------------------------------------------------------------------

@dataclass
class AF3Config:
    mode: str = "off"           # off | local | api
    binary: str = "run_alphafold.py"
    docker: bool = False
    workdir: str = "af3"
    model_dir: str = ""
    db_dir: str = ""
    api_url: str = ""
    api_token: str = ""
    n_structs: int = 2          # unused legacy field (seeds are hardcoded in make_af3_input)


def make_af3_input(
    sequences: Dict[str, str],
    name: str,
    outdir: str,
) -> str:
    """Write an AF3 request JSON: sequences = {chain_id: aa_sequence}."""
    os.makedirs(outdir, exist_ok=True)
    payload = {
        "name": name,
        "modelSeeds": [1, 2, 3][:3],
        "sequences": [{"proteinChain": {"sequence": seq, "count": 1}} for seq in sequences.values()],
    }
    path = os.path.join(outdir, f"{name}.json")
    with open(path, "w") as fh:
        json.dump(payload, fh)
    return path


def run_af3(cfg: AF3Config, input_json: str, outdir: str, tag: str = "") -> Optional[str]:
    """Submit to local AF3 (or API) and return the output PDB path."""
    if cfg.mode == "off":
        return None
    cmd: List[str] = []
    if cfg.mode == "local":
        if cfg.docker:
            cmd = ["docker", "run", "--gpus", "all", "-v", f"{outdir}:/app/data",
                   "-v", f"{cfg.model_dir}:/app/models", cfg.binary]
        else:
            cmd = [cfg.binary]
        cmd += [
            "--json_path", input_json,
            "--output_dir", outdir,
            "--output_format", "pdb",
        ]
        if cfg.model_dir:
            cmd += ["--model_dir", cfg.model_dir]
        if cfg.db_dir:
            cmd += ["--db_dir", cfg.db_dir]
        env = dict(os.environ)
        proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if proc.returncode != 0:
            raise RuntimeError(f"AF3 failed: {proc.stderr[-2000:]}")
        # locate the output pdb
        import glob
        pdbs = sorted(glob.glob(os.path.join(outdir, "**", "*_model_*.pdb"), recursive=True))
        return pdbs[0] if pdbs else None
    if cfg.mode == "api":
        import urllib.request
        from urllib.error import URLError, HTTPError
        with open(input_json, "rb") as fh:
            payload = fh.read()
        req = urllib.request.Request(
            cfg.api_url, data=payload,
            headers={"Content-Type": "application/json",
                     "Authorization": f"Bearer {cfg.api_token}"},
        )
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                out = json.loads(r.read())
        except (URLError, HTTPError, json.JSONDecodeError, OSError) as e:
            import warnings as _w
            _w.warn(f"[AF3 API] request failed: {e}")
            return None
        return out.get("pdb_path") or out.get("structure")
    return None


def predict_fv(
    cfg: AF3Config,
    vh_seq: str,
    vl_seq: Optional[str],
    antigen_seq: Optional[str],
    tag: str,
) -> Optional[str]:
    """Predict Fv (and optional complex) structure. Returns PDB path or None."""
    if cfg.mode == "off":
        return None
    chains: Dict[str, str] = {"H": vh_seq}
    if vl_seq:
        chains["L"] = vl_seq
    if antigen_seq:
        chains["A"] = antigen_seq
    os.makedirs(cfg.workdir, exist_ok=True)
    job = os.path.join(cfg.workdir, tag)
    inp = make_af3_input(chains, tag, job)
    return run_af3(cfg, inp, job, tag)
