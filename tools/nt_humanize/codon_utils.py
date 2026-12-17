"""Nucleotide translation and degenerate-codon utilities for nt_humanize."""

from __future__ import annotations

import itertools
from functools import lru_cache
from typing import Dict, FrozenSet, Iterable, List, Tuple

_STANDARD_AAS = (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)

STANDARD_CODE: Dict[str, str] = {}
_i = 0
for _b1 in "TCAG":
    for _b2 in "TCAG":
        for _b3 in "TCAG":
            STANDARD_CODE[_b1 + _b2 + _b3] = _STANDARD_AAS[_i]
            _i += 1

IUPAC_BASES: Dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

HUMAN_PREFERRED_CODON: Dict[str, str] = {
    "A": "GCC",
    "C": "TGC",
    "D": "GAC",
    "E": "GAG",
    "F": "TTC",
    "G": "GGC",
    "H": "CAC",
    "I": "ATC",
    "K": "AAG",
    "L": "CTG",
    "M": "ATG",
    "N": "AAC",
    "P": "CCC",
    "Q": "CAG",
    "R": "CGC",
    "S": "AGC",
    "T": "ACC",
    "V": "GTG",
    "W": "TGG",
    "Y": "TAC",
}


def translate_dna(raw: str) -> Tuple[str, List[str], List[str]]:
    """Translate a nucleotide sequence with the standard genetic code.

    Returns (amino_acid_sequence, codons, warnings). Trailing stop codon is
    removed with a warning; internal stops or ambiguous/invalid bases are
    rejected. U is accepted as T.
    """
    seq = "".join(ch for ch in raw.upper() if not ch.isspace())
    seq = seq.replace("U", "T")
    if not seq:
        raise ValueError("empty nucleotide sequence")
    invalid = sorted(set(seq) - set("ACGT"))
    if invalid:
        raise ValueError(
            f"invalid nucleotide character(s): {''.join(invalid)} "
            "(only A/C/G/T/U are accepted)")
    if len(seq) % 3 != 0:
        raise ValueError(
            f"nucleotide length {len(seq)} is not a multiple of 3 "
            "(complete codons required)")
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    aas: List[str] = []
    stops: List[int] = []
    for idx, codon in enumerate(codons):
        aa = STANDARD_CODE[codon]
        if aa == "*":
            stops.append(idx)
        aas.append(aa)
    warnings: List[str] = []
    if stops:
        if len(stops) == 1 and stops[0] == len(codons) - 1:
            aas.pop()
            codons.pop()
            warnings.append("已去除序列末端的终止密码子")
        else:
            pos = ", ".join(str(i * 3 + 1) for i in stops)
            raise ValueError(f"internal stop codon(s) at nucleotide position {pos}")
    return "".join(aas), codons, warnings


def human_preferred_codon(aa: str) -> str:
    if aa not in HUMAN_PREFERRED_CODON:
        raise ValueError(f"no human-preferred codon for amino acid {aa!r}")
    return HUMAN_PREFERRED_CODON[aa]


def codons_for_aa(aa: str) -> List[str]:
    return sorted(c for c, a in STANDARD_CODE.items() if a == aa)


def hamming_distance(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def closest_codon_to_donor(aa: str, donor_codon: str = "") -> str:
    """Choose a codon for aa closest to donor_codon (minimal base changes).

    If every codon for aa differs from donor_codon at all three positions,
    fall back to the human-preferred codon. Among equally close codons, prefer
    the human-preferred codon when present, otherwise use deterministic
    lexicographic ordering.
    """
    preferred = human_preferred_codon(aa)
    donor = (donor_codon or "").upper()
    if len(donor) != 3 or any(ch not in "ACGT" for ch in donor):
        return preferred
    candidates = codons_for_aa(aa)
    if not candidates:
        return preferred
    dists = [(hamming_distance(c, donor), c) for c in candidates]
    min_dist = min(d for d, _ in dists)
    if min_dist == 3:
        return preferred
    closest = [c for d, c in dists if d == min_dist]
    if preferred in closest:
        return preferred
    return sorted(closest)[0]


def _expand_codon(codon: str) -> Iterable[str]:
    choices = [IUPAC_BASES[b] for b in codon]
    for bases in itertools.product(*choices):
        yield "".join(bases)


def _codon_expansion(codon: str) -> List[str]:
    return list(_expand_codon(codon))


@lru_cache(maxsize=1)
def _degenerate_codons_by_aa_set() -> Dict[FrozenSet[str], List[Tuple[str, int, int]]]:
    """Map exact AA-set -> list of (degenerate codon, degeneracy, n_degenerate_bases)."""
    index: Dict[FrozenSet[str], List[Tuple[str, int, int]]] = {}
    symbols = list(IUPAC_BASES)
    for chars in itertools.product(symbols, repeat=3):
        codon = "".join(chars)
        expanded = _codon_expansion(codon)
        aa_set = frozenset(STANDARD_CODE[c] for c in expanded)
        if "*" in aa_set:
            continue
        n_deg_bases = sum(1 for ch in chars if ch not in "ACGT")
        index.setdefault(aa_set, []).append((codon, len(expanded), n_deg_bases))
    return index


def exact_degenerate_codons(
    aa1: str,
    aa2: str,
    donor_codon: str = "",
    human_codon: str = "",
) -> List[Dict[str, object]]:
    """All IUPAC degenerate codons whose translated AA set is exactly {aa1, aa2}.

    Results are ranked to prefer a codon that expands to exactly the provided
    donor/human codons, then minimal degeneracy, then fewer degenerate symbols.
    Each item: {"codon", "degeneracy", "expanded_codons", "extra_codons"}.
    """
    if aa1 == aa2:
        return []
    target = frozenset({aa1, aa2})
    preferred = {c for c in (donor_codon, human_codon) if c}
    records: List[Tuple[int, int, int, str, Dict[str, object]]] = []
    for codon, degeneracy, n_deg in _degenerate_codons_by_aa_set().get(target, []):
        expanded = _codon_expansion(codon)
        extra = [c for c in expanded if c not in preferred] if preferred else []
        item: Dict[str, object] = {
            "codon": codon,
            "degeneracy": degeneracy,
            "expanded_codons": expanded,
            "extra_codons": extra,
        }
        records.append((len(extra), degeneracy, n_deg, codon, item))
    records.sort(key=lambda rec: rec[:4])
    return [rec[4] for rec in records]


def best_degenerate_codon(
    aa1: str,
    aa2: str,
    donor_codon: str = "",
    human_codon: str = "",
) -> Dict[str, object]:
    rows = exact_degenerate_codons(aa1, aa2, donor_codon, human_codon)
    if not rows:
        return {
            "exact": False,
            "codon": None,
            "degeneracy": None,
            "candidates": [],
            "fallback_codons": [donor_codon, human_codon],
        }
    best = rows[0]
    return {
        "exact": True,
        "codon": best["codon"],
        "degeneracy": best["degeneracy"],
        "expanded_codons": best["expanded_codons"],
        "candidates": rows,
        "fallback_codons": [],
    }
