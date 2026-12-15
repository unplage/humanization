#!/usr/bin/env python3
"""PTM Rescue Planner

Decide **which residue of a PTM motif to mutate, and to what**, from four
independent lines of evidence:

1. **Motif re-scan** — a substitution must actually remove the liability. Many
   "fixes" merely rename it: ``DG -> D-X`` (acid hydrolysis), ``DG -> DS``
   (isomerization of a different kind), ``D -> N`` followed by G (new NG
   deamidation). Candidates that do not lower the risk class are rejected.
2. **ProteinMPNN** — inverse folding; ``P(amino acid | backbone, rest = WT)`` at
   the mutated position. Structural tolerance of the substitution.
3. **BioPhi Sapiens** — human-likeness; whole-chain mean score on the variant
   plus the 20-aa probability matrix at the site.
4. **BioPhi OASis** — human repertoire frequency (needs the 22 GB OASis DB).
   Inside CDR3 the covering 9-mers are usually absent from every human subject,
   so the identity is often unchanged (Δ=0) and cannot discriminate; the report
   says so explicitly instead of pretending the tie is evidence.

Core-portable: this file is standard library only. Each engine is optional and
missing engines degrade the report instead of failing it.

Usage:
    python3 tools/ptm_rescue/ptm_rescue.py --pdb structure.pdb --chain H --pos 104

    # all evidence, explicit candidates
    python3 tools/ptm_rescue/ptm_rescue.py --pdb s.pdb --chain H --pos 104 \
        --candidates D104E,D104S --sapiens --oasis-db data/biophi/OASis_9mers_v1.db \
        --mpnn-python ~/miniconda3/envs/proteinMPNN/bin/python \
        --proteinmpnn-dir ~/ThermoMPNN \
        --weights ~/ThermoMPNN/vanilla_model_weights/v_48_020.pt

Options that unlock one column each:
    --ptm-python + freesasa      exposure numbers from tools/ptm_exposure
    --sapiens                    BioPhi Sapiens (wrapper runs in its conda env)
    --oasis-db PATH              BioPhi OASis
    --mpnn-python / --proteinmpnn-dir / --weights   ProteinMPNN
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from scripts.humanize.config import RISK_MOTIFS  # noqa: E402

_PTM_TOOLS = os.path.join(_REPO_ROOT, "tools", "ptm_exposure")
if _PTM_TOOLS not in sys.path:
    sys.path.insert(0, _PTM_TOOLS)
try:  # risk level + exposure threshold live next to the PTM scanner
    from ptm_core import MOTIF_SPECS  # noqa: E402
except Exception:  # pragma: no cover
    MOTIF_SPECS = {}

RISK_ORDER = {"low": 1, "medium": 2, "high": 3}
DEFAULT_THRESHOLD = 0.40

AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}

# Conservative-first candidate sets per wild-type residue. The list is
# deliberately short: same-size/charge-preserving swaps first, then the
# chemically plausible alternatives a protein engineer would actually test.
CANDIDATE_AA = {
    "D": ["E", "S", "N", "A", "T", "Q"],
    "N": ["Q", "D", "S", "T", "A"],
    "G": ["A", "S"],
    "S": ["A", "T", "N"],
    "T": ["S", "A", "V"],
    "M": ["L", "I", "Q"],
    "W": ["Y", "F", "H"],
}


# ---------------------------------------------------------------------------
# Structure parsing (stdlib only)
# ---------------------------------------------------------------------------

@dataclass
class ChainSeq:
    chain: str
    seq: str


def read_pdb_chain(pdb_path: str, chain: str) -> ChainSeq:
    """Extract one chain's sequence from a PDB file, preserving file order."""
    order: List[str] = []
    seen = set()
    with open(pdb_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
                continue
            if line[21] != chain:
                continue
            res_name = line[17:20].strip().upper()
            if res_name not in AA1:
                continue
            key = (line[22:26].strip(), line[26].strip())
            if key in seen:
                continue
            seen.add(key)
            order.append(AA1[res_name])
    if not order:
        raise ValueError(f"chain {chain!r} not found in {pdb_path}")
    return ChainSeq(chain=chain, seq="".join(order))


# ---------------------------------------------------------------------------
# Motif handling
# ---------------------------------------------------------------------------

def motif_risk(name: str) -> str:
    spec = MOTIF_SPECS.get(name)
    return spec[0] if spec else "medium"


@dataclass
class MotifHit:
    name: str
    start: int
    end: int
    span: str
    risk: str


def scan_motifs(seq: str, first: int = 1) -> List[MotifHit]:
    """Scan a sequence for pair-motifs; ``first`` is the 1-based origin offset."""
    hits: List[MotifHit] = []
    for name, pattern in RISK_MOTIFS.items():
        if name.startswith(("oxidation", "unpaired")):
            continue  # single-residue liabilities, not rescue-relevant motifs
        for match in re.finditer(pattern, seq):
            hits.append(MotifHit(name=name, start=match.start() + first,
                                 end=match.end() + first - 1, span=match.group(0),
                                 risk=motif_risk(name)))
    hits.sort(key=lambda h: (h.start, -RISK_ORDER[h.risk]))
    return hits


def hits_covering(hits: List[MotifHit], pos: int) -> List[MotifHit]:
    return [h for h in hits if h.start <= pos <= h.end]


def worst_risk(hits: List[MotifHit]) -> Optional[str]:
    if not hits:
        return None
    return max((h.risk for h in hits), key=lambda r: RISK_ORDER[r])


# ---------------------------------------------------------------------------
# Candidates
# ---------------------------------------------------------------------------

@dataclass
class Candidate:
    label: str
    pos: int
    wt: str
    mut: str
    source: str = "auto"
    residual: List[MotifHit] = field(default_factory=list)
    added: List[MotifHit] = field(default_factory=list)
    rejected: Optional[str] = None
    mpnn_p: Optional[float] = None
    wt_mpnn_p: Optional[float] = None
    sapiens_mean: Optional[float] = None
    sapiens_delta: Optional[float] = None
    sapiens_site_p: Optional[float] = None
    wt_sapiens_p: Optional[float] = None
    oasis_identity: Optional[float] = None
    rank_score: float = 0.0


def build_candidates(seq: str, pos: int, target_hits: List[MotifHit],
                     explicit: Optional[List[str]] = None) -> List[Candidate]:
    if explicit:
        out = []
        for spec in explicit:
            spec = spec.strip().upper()
            match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", spec)
            if not match:
                raise ValueError(f"bad candidate {spec!r}; expected e.g. D104S")
            out.append(Candidate(label=spec, pos=int(match.group(2)),
                                 wt=match.group(1), mut=match.group(3), source="user"))
        return out

    positions: List[int] = []
    for hit in target_hits:
        for p in (hit.start, hit.end):
            if p not in positions:
                positions.append(p)
    if not positions:
        positions = [pos]
    out = []
    for p in positions:
        wt = seq[p - 1]
        for mut in CANDIDATE_AA.get(wt, []):
            out.append(Candidate(label=f"{wt}{p}{mut}", pos=p, wt=wt, mut=mut))
    return out


def annotate_candidates(seq: str, target_hits: List[MotifHit], candidates: List[Candidate]) -> None:
    """Re-scan each variant and reject substitutions that do not lower the risk class."""
    baseline = worst_risk(target_hits) or "medium"
    baseline_names = {h.name for h in target_hits}
    for cand in candidates:
        if not 1 <= cand.pos <= len(seq):
            cand.rejected = f"position {cand.pos} outside chain"
            continue
        if seq[cand.pos - 1] != cand.wt:
            cand.rejected = f"wild type mismatch (found {seq[cand.pos - 1]})"
            continue
        variant = seq[: cand.pos - 1] + cand.mut + seq[cand.pos:]
        lo = max(0, cand.pos - 3)
        hi = min(len(variant), cand.pos + 2)
        local = scan_motifs(variant[lo:hi], first=lo + 1)
        at_site = hits_covering(local, cand.pos)
        cand.residual = [h for h in at_site if h.name in baseline_names]
        cand.added = [h for h in at_site if h.name not in baseline_names]
        new_worst = worst_risk(at_site)
        if new_worst is None:
            continue                              # liability cleared
        if RISK_ORDER[new_worst] >= RISK_ORDER[baseline]:
            detail = ", ".join(f"{h.name}" for h in at_site)
            cand.rejected = f"risk not reduced ({new_worst}: {detail})"
        else:
            cand.residual = at_site


# ---------------------------------------------------------------------------
# Evidence engines
# ---------------------------------------------------------------------------

def _run(cmd: List[str], timeout: int = 3600) -> Tuple[int, str]:
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return proc.returncode, (proc.stdout or "") + (proc.stderr or "")


def write_fasta(path: str, records: List[Tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def run_ptm_exposure(python_exe: str, pdb: str, chain: str, outdir: str) -> Dict[int, dict]:
    """Run tools/ptm_exposure and index its JSON by sequence position."""
    script = os.path.join(_REPO_ROOT, "tools", "ptm_exposure", "analyze_ptm.py")
    os.makedirs(outdir, exist_ok=True)
    code, out = _run([python_exe, script, "--pdb", pdb, "--json", "--output", outdir])
    if code != 0:
        raise RuntimeError(f"ptm_exposure failed: {out.strip()[-400:]}")
    payload = None
    for root, _dirs, files in os.walk(outdir):
        for name in files:
            if name.endswith("_ptm.json"):
                with open(os.path.join(root, name), encoding="utf-8") as handle:
                    payload = json.load(handle)
    if payload is None:
        raise RuntimeError("ptm_exposure produced no JSON report")
    sites = (payload.get("chains", {}).get(chain, {}) or {}).get("ptm_sites", []) or []
    return {int(site["res_num"]): site for site in sites if "res_num" in site}


def read_pdb_chains(pdb_path: str) -> List[str]:
    """Return the polymer chain ids of a PDB file in file order."""
    chains: List[str] = []
    with open(pdb_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("ATOM") or len(line) < 27:
                continue
            if line[17:20].strip().upper() not in AA1:
                continue
            chain = line[21]
            if chain not in chains:
                chains.append(chain)
    return chains


def run_mpnn(mpnn_python: str, pdb: str, target_chain: str, context_chains: List[str],
             proteinmpnn_dir: str, weights: str,
             positions: List[int]) -> Dict[int, Dict[str, float]]:
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mpnn_conditional.py")
    cmd = [mpnn_python, script, "--pdb", pdb, "--chains", ",".join(context_chains),
           "--target-chain", target_chain,
           "--positions", ",".join(str(p) for p in positions),
           "--proteinmpnn-dir", proteinmpnn_dir, "--weights", weights]
    code, out = _run(cmd)
    if code != 0:
        raise RuntimeError(f"ProteinMPNN failed: {out.strip()[-400:]}")
    payload = json.loads(out[out.find("{"): out.rfind("}") + 1])
    return {int(k): v for k, v in payload["positions"].items()}


def run_biophi_sapiens(python_exe: str, fasta: str, outdir: str) -> Tuple[Optional[float], Dict[int, float]]:
    """Return (chain mean sapiens score, {position: score of the introduced AA})."""
    script = os.path.join(_REPO_ROOT, "tools", "biophi", "biophi_analyze.py")
    code, out = _run([python_exe, script, "sapiens", "--input", fasta, "--outdir", outdir])
    if code != 0:
        raise RuntimeError(f"BioPhi sapiens failed: {out.strip()[-400:]}")
    mean = None
    site: Dict[int, float] = {}
    for root, _dirs, files in os.walk(outdir):
        for name in files:
            path = os.path.join(root, name)
            if name.endswith("_biophi_sapiens.csv"):
                with open(path, encoding="utf-8") as handle:
                    for row in csv.DictReader(handle):
                        mean = float(row["sapiens_score"])
            elif name.endswith("_biophi_scores.csv"):
                with open(path, encoding="utf-8") as handle:
                    for row in csv.DictReader(handle):
                        site[int(row["position"])] = float(row["sapiens_score"])
    return mean, site


def run_biophi_oasis(python_exe: str, fasta: str, db: str, outdir: str) -> Optional[float]:
    script = os.path.join(_REPO_ROOT, "tools", "biophi", "biophi_analyze.py")
    code, out = _run([python_exe, script, "oasis", "--input", fasta, "--oasis-db", db,
                      "--min-percent-subjects", "10", "--outdir", outdir])
    if code != 0:
        raise RuntimeError(f"BioPhi oasis failed: {out.strip()[-400:]}")
    for root, _dirs, files in os.walk(outdir):
        for name in files:
            if name.endswith("_biophi_oasis.csv"):
                with open(os.path.join(root, name), encoding="utf-8") as handle:
                    return float(next(csv.DictReader(handle))["OASis Identity"])
    return None


# ---------------------------------------------------------------------------
# Ranking and rendering
# ---------------------------------------------------------------------------

def keep_wild_type(candidates: List[Candidate]) -> bool:
    """True when every viable candidate is worse than the wild type on the evidence we have.

    A rescue mutation has to buy something. If no candidate improves human-likeness
    and none is preferred by inverse folding, the honest recommendation is to leave
    the residue alone (the liability is then a monitoring item, not a design change).
    """
    viable = [c for c in candidates if not c.rejected]
    if not viable:
        return False
    delta_known = [c.sapiens_delta for c in viable if c.sapiens_delta is not None]
    if delta_known and max(delta_known) >= 0:
        return False
    mpnn_known = [(c.mpnn_p, c.wt_mpnn_p) for c in viable
                  if c.mpnn_p is not None and c.wt_mpnn_p is not None]
    if mpnn_known and any(mut > wt for mut, wt in mpnn_known):
        return False
    return bool(delta_known or mpnn_known)


def rank_candidates(candidates: List[Candidate]) -> List[Candidate]:
    """Order candidates: safety first, then human-likeness, then structure.

    The order is lexicographic on purpose:
      1. residual PTM risk class (a lower class always wins),
      2. BioPhi Sapiens Δ mean (when available), compared at 0.001 resolution so
         that noise between near-identical variants does not decide,
      3. ProteinMPNN P(mut) — the tie-breaker when humanness cannot separate them.
    """
    viable = [c for c in candidates if not c.rejected]

    def risk_class(cand: Candidate) -> int:
        risk = worst_risk(cand.residual)
        return RISK_ORDER[risk] if risk else 0

    def sapiens_key(cand: Candidate) -> float:
        return -round(cand.sapiens_delta, 3) if cand.sapiens_delta is not None else 0.0

    def mpnn_key(cand: Candidate) -> float:
        return -(cand.mpnn_p if cand.mpnn_p is not None else 0.0)

    viable.sort(key=lambda c: (risk_class(c), sapiens_key(c), mpnn_key(c)))
    for idx, cand in enumerate(viable):
        cand.rank_score = float(idx)
    return viable


def _fmt(value: Optional[float], spec: str, dash: str = "—") -> str:
    return dash if value is None else format(value, spec)


def render_markdown(chain: ChainSeq, pos: int, kabat: Optional[str], region: Optional[str],
                    target_hits: List[MotifHit], exposure: Optional[dict],
                    candidates: List[Candidate], ranked: List[Candidate],
                    notes: List[str], title: str, keep_wt: bool = False) -> str:
    lines = [f"# {title}", ""]
    lines.append(f"- Chain: **{chain.chain}**, sequence position **{pos}** ({chain.seq[pos - 1]})"
                 + (f", Kabat **{kabat}**" if kabat else "")
                 + (f", region **{region}**" if region else ""))
    if target_hits:
        lines.append("- Motif: " + ", ".join(f"**{h.name}** ({h.risk})" for h in target_hits))
    else:
        lines.append("- Motif: none detected at this site")
    if exposure:
        rel = exposure.get("rel_sasa")
        lines.append(f"- Exposure: relSASA **{rel:.3f}** ({exposure.get('sasa_classification')}),"
                     f" adjusted risk after exposure: **{exposure.get('adjusted_risk')}**"
                     if isinstance(rel, (int, float)) else "- Exposure: unavailable")
    wt_p = next((c.wt_mpnn_p for c in candidates if c.wt_mpnn_p is not None), None)
    wt_s = next((c.wt_sapiens_p for c in candidates if c.wt_sapiens_p is not None), None)
    if wt_p is not None or wt_s is not None:
        parts = []
        if wt_p is not None:
            parts.append(f"MPNN P(WT) **{wt_p:.3f}**")
        if wt_s is not None:
            parts.append(f"Sapiens P(WT) **{wt_s:.3f}**")
        lines.append("- Wild-type reference: " + ", ".join(parts))
    lines.append("")

    if ranked:
        lines += ["## Decision table", "",
                  "| rank | candidate | MPNN P(mut) | Sapiens mean | Δ Sapiens | OASis identity | residual motif |",
                  "|---|---|---|---|---|---|---|"]
        for idx, cand in enumerate(ranked, 1):
            residual = ", ".join(h.name for h in cand.residual) or "cleared"
            lines.append(f"| {idx} | **{cand.label}** | {_fmt(cand.mpnn_p, '.3f')} | "
                         f"{_fmt(cand.sapiens_mean, '.4f')} | {_fmt(cand.sapiens_delta, '+.4f')} | "
                         f"{_fmt(cand.oasis_identity, '.4f')} | {residual} |")
        lines += ["",
                  "Ordering: lowest residual risk class first, then BioPhi Sapiens Δ mean"
                  " (0.001 resolution), then ProteinMPNN P(mut) as the tie-breaker.", ""]
        if keep_wt:
            lines += [f"**Recommendation: keep the wild type (`{chain.seq[pos - 1]}{pos}`).** "
                      "No candidate improves human-likeness or fold preference over the wild type,"
                      " so the liability is a monitoring item rather than a design change.", ""]
        else:
            lines += [f"**Recommended: `{ranked[0].label}`**", ""]

        with_mpnn = [c for c in ranked if c.mpnn_p is not None]
        if with_mpnn and not keep_wt:
            best = max(with_mpnn, key=lambda c: c.mpnn_p)
            if best.label != ranked[0].label:
                lines.append(f"- Structure-first alternative: `{best.label}` (MPNN P {best.mpnn_p:.3f} vs "
                             f"{_fmt(ranked[0].mpnn_p, '.3f')} for the recommendation, "
                             f"Sapiens Δ {_fmt(best.sapiens_delta, '+.4f')}).")
                lines.append("")
        with_sapiens = [c for c in ranked if c.sapiens_delta is not None]
        if with_sapiens and not keep_wt:
            best_h = max(with_sapiens, key=lambda c: c.sapiens_delta)
            lines.append(f"- Human-likeness leader: `{best_h.label}` (Δ {best_h.sapiens_delta:+.4f}), "
                         f"{len(ranked)} viable candidates compared.")
            lines.append("")

    rejected = [c for c in candidates if c.rejected]
    if rejected:
        lines += ["## Rejected", ""]
        lines += [f"- `{cand.label}` — {cand.rejected}" for cand in rejected]
        lines += [""]

    if notes:
        lines += ["## Notes", ""] + [f"- {note}" for note in notes] + [""]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _kabat_annotation(seq: str, chain_type: str, pos: int) -> Tuple[Optional[str], Optional[str]]:
    try:
        try:
            from scripts.humanize.numbering import number_heavy, number_light
        except ImportError:  # launched with ``scripts`` already on sys.path
            from humanize.numbering import number_heavy, number_light
        numbered = number_heavy(seq) if chain_type.upper() == "H" else number_light(seq)
        for residue in numbered.residues:
            if residue.index == pos - 1:
                return residue.pos, residue.region
    except Exception:
        pass
    return None, None


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Plan a rescue mutation for a high-risk PTM motif")
    parser.add_argument("--pdb", required=True, help="PDB structure")
    parser.add_argument("--chain", required=True, help="chain id")
    parser.add_argument("--pos", type=int, required=True, help="1-based position in the chain sequence")
    parser.add_argument("--candidates", default=None, help="comma separated, e.g. D104S,D104E")
    parser.add_argument("--outdir", default="outputs/ptm_rescue")
    parser.add_argument("--tag", default=None, help="file name stem for the reports")
    parser.add_argument("--sapiens", action="store_true", help="run BioPhi Sapiens per candidate")
    parser.add_argument("--oasis-db", default=None, help="OASis database (enables OASis)")
    parser.add_argument("--biophi-python", default="python3", help="interpreter for the BioPhi wrapper")
    parser.add_argument("--ptm-python", default="python3", help="interpreter with freesasa")
    parser.add_argument("--mpnn-python", default=None, help="interpreter with torch")
    parser.add_argument("--proteinmpnn-dir", default=None)
    parser.add_argument("--weights", default=None)
    parser.add_argument("--context-chains", default=None,
                        help="chains given to ProteinMPNN as structural context (default: every chain in the PDB)")
    parser.add_argument("--json", action="store_true", help="also write a JSON report")
    args = parser.parse_args(argv)

    chain_seq = read_pdb_chain(args.pdb, args.chain)
    if not 1 <= args.pos <= len(chain_seq.seq):
        parser.error(f"--pos {args.pos} outside chain {args.chain} (length {len(chain_seq.seq)})")
    seq = chain_seq.seq
    notes: List[str] = []

    all_hits = scan_motifs(seq)
    target_hits = hits_covering(all_hits, args.pos)
    if not target_hits:
        target_hits = [h for h in all_hits if abs(h.start - args.pos) <= 2 or abs(h.end - args.pos) <= 2]
        notes.append(f"No motif covers position {args.pos}; used the nearest motif(s) instead.")

    kabat, region = _kabat_annotation(seq, args.chain, args.pos)
    if kabat:
        notes.append(f"Kabat {kabat} ({region}); other tools report sequence positions, so expect a different number.")
    if args.pos <= 3 or args.pos >= len(seq) - 2:
        notes.append("Terminal residue: coordinates, inverse-folding preferences and exposure are least reliable "
                     "at chain termini; weigh the humanness column more heavily here.")

    exposure = None
    try:
        index = run_ptm_exposure(args.ptm_python, args.pdb, args.chain,
                                 os.path.join(args.outdir, "ptm_exposure"))
        exposure = index.get(args.pos)
        if exposure is None:
            notes.append("ptm_exposure returned no row for this site.")
    except Exception as exc:
        notes.append(f"ptm_exposure skipped: {exc}")

    candidates = build_candidates(seq, args.pos, target_hits,
                                  explicit=args.candidates.split(",") if args.candidates else None)
    annotate_candidates(seq, target_hits, candidates)

    if args.mpnn_python and args.proteinmpnn_dir and args.weights:
        try:
            context = ([c.strip() for c in args.context_chains.split(",") if c.strip()]
                       if args.context_chains else read_pdb_chains(args.pdb))
            if args.chain not in context:
                context = [args.chain] + context
            tables = run_mpnn(args.mpnn_python, args.pdb, args.chain, context,
                              args.proteinmpnn_dir, args.weights,
                              sorted({c.pos for c in candidates}))
            for cand in candidates:
                table = tables.get(cand.pos, {})
                cand.mpnn_p = table.get(cand.mut)
                cand.wt_mpnn_p = table.get(cand.wt)
            notes.append(f"ProteinMPNN context chains: {', '.join(context)}.")
        except Exception as exc:
            notes.append(f"ProteinMPNN skipped: {exc}")
    else:
        notes.append("ProteinMPNN skipped: pass --mpnn-python, --proteinmpnn-dir and --weights.")

    if args.sapiens or args.oasis_db:
        os.makedirs(args.outdir, exist_ok=True)
        stem = os.path.splitext(os.path.basename(args.pdb))[0]
        wt_fasta = os.path.join(args.outdir, "wt.fasta")
        write_fasta(wt_fasta, [(f"{stem}_{args.chain}", seq)])
        try:
            wt_mean, wt_site = run_biophi_sapiens(args.biophi_python, wt_fasta,
                                                  os.path.join(args.outdir, "biophi_wt"))
            for cand in candidates:
                cand.wt_sapiens_p = wt_site.get(cand.pos)
                if cand.rejected:
                    continue
                variant = seq[: cand.pos - 1] + cand.mut + seq[cand.pos:]
                fasta = os.path.join(args.outdir, f"{cand.label}.fasta")
                write_fasta(fasta, [(f"{stem}_{args.chain}", variant)])
                mean, site = run_biophi_sapiens(args.biophi_python, fasta,
                                                os.path.join(args.outdir, f"biophi_{cand.label}"))
                cand.sapiens_mean = mean
                cand.sapiens_site_p = site.get(cand.pos)
                if wt_mean is not None and mean is not None:
                    cand.sapiens_delta = mean - wt_mean
                if args.oasis_db:
                    try:
                        cand.oasis_identity = run_biophi_oasis(
                            args.biophi_python, fasta, args.oasis_db,
                            os.path.join(args.outdir, f"oasis_{cand.label}"))
                    except Exception as exc:
                        notes.append(f"OASis skipped for {cand.label}: {exc}")
            if wt_mean is not None:
                notes.append(f"Wild type: Sapiens mean {wt_mean:.4f}, site probability "
                             f"{wt_site.get(args.pos, float('nan')):.4f}.")
            if args.oasis_db:
                notes.append("OASis identity is a whole-chain fraction; when the covering 9-mers are absent "
                             "from human repertoires a single substitution leaves it unchanged and it cannot "
                             "discriminate between candidates.")
        except Exception as exc:
            notes.append(f"BioPhi skipped: {exc}")
    else:
        notes.append("BioPhi skipped: pass --sapiens and/or --oasis-db for human-likeness evidence.")

    ranked = rank_candidates(candidates)
    keep_wt = keep_wild_type(candidates)

    tag = args.tag or f"{os.path.splitext(os.path.basename(args.pdb))[0]}_{args.chain}{args.pos}"
    os.makedirs(args.outdir, exist_ok=True)
    markdown = render_markdown(chain_seq, args.pos, kabat, region, target_hits, exposure,
                               candidates, ranked, notes,
                               f"PTM rescue plan: {os.path.basename(args.pdb)} {args.chain}{args.pos}",
                               keep_wt=keep_wt)
    md_path = os.path.join(args.outdir, f"{tag}_rescue.md")
    with open(md_path, "w", encoding="utf-8") as handle:
        handle.write(markdown)

    if args.json:
        payload = {
            "pdb": args.pdb, "chain": args.chain, "position": args.pos,
            "kabat": kabat, "region": region, "wild_type": seq[args.pos - 1],
            "motifs": [h.__dict__ for h in target_hits],
            "exposure": exposure, "notes": notes,
            "keep_wild_type": keep_wt,
            "recommended": None if keep_wt or not ranked else ranked[0].label,
            "candidates": [{**c.__dict__,
                            "residual": [h.__dict__ for h in c.residual],
                            "added": [h.__dict__ for h in c.added]} for c in candidates],
        }
        with open(os.path.join(args.outdir, f"{tag}_rescue.json"), "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, ensure_ascii=False)

    print(markdown)
    print(f"\n[ptm_rescue] report: {md_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
