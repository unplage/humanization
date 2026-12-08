#!/usr/bin/env python3
"""Word (.docx) report for the chain-specific PK loss screen.

Readable, shareable rendering of the same analysis result produced by
``pk_core.analyze_structure``. python-docx is optional: if it is not installed
the caller gets a warning and no file is written (the JSON/Markdown/CSV paths
still work).
"""

from __future__ import annotations

import os
from typing import Any, Dict, List, Optional

_METRIC_LABELS = {
    "interface_hydrophobic_buried_area": "Interface hydrophobic buried area (A^2)",
    "exposed_hydrophobic_count": "Exposed hydrophobic residues",
    "protease_exposed_candidates": "Exposed protease candidate sites",
    "free_cys": "Free cysteines",
}

_COMPUTABILITY_COLORS = {
    "computed": (0x00, 0x80, 0x00),
    "estimated": (0xC0, 0x66, 0x00),
    "requires_external": (0x60, 0x60, 0x60),
    "requires_experiment": (0xB0, 0x00, 0x00),
}

_MAX_TABLE_ROWS = 25


def _set_cell(cell, text: str, *, bold: bool = False, size: int = 9,
              color: Optional[tuple] = None) -> None:
    cell.text = ""
    p = cell.paragraphs[0]
    run = p.add_run(text)
    run.font.bold = bold
    run.font.size = _Pt(size)
    if color is not None:
        run.font.color.rgb = _RGBColor(*color)


def _Pt(n: int):
    from docx.shared import Pt
    return Pt(n)


def _RGBColor(r: int, g: int, b: int):
    from docx.shared import RGBColor
    return RGBColor(r, g, b)


def _header_row(table, headers: List[str]) -> None:
    for i, h in enumerate(headers):
        _set_cell(table.rows[0].cells[i], h, bold=True, size=9)


def _add_kv_table(doc, rows: List[tuple]) -> None:
    table = doc.add_table(rows=len(rows), cols=2)
    table.style = "Light Grid Accent 1"
    for i, (label, value) in enumerate(rows):
        _set_cell(table.rows[i].cells[0], label, bold=True, size=9)
        _set_cell(table.rows[i].cells[1], str(value), size=9)


def save_word_report(result: Dict[str, Any], output_path: str,
                     title: Optional[str] = None) -> bool:
    """Render ``result`` to a Word document. Returns True if written."""
    try:
        from docx import Document
        from docx.enum.table import WD_TABLE_ALIGNMENT
        from docx.enum.text import WD_ALIGN_PARAGRAPH
    except ImportError:
        print("  WARNING: python-docx not installed; skipping Word report.",
              file=__import__("sys").stderr)
        print("  Install with: pip install python-docx", file=__import__("sys").stderr)
        return False

    doc = Document()

    # ---- title / metadata -------------------------------------------------
    heading = doc.add_heading(
        title or f"Chain-Specific PK Loss Screen - {result.get('pdb_file', '')}", 0)
    heading.alignment = WD_ALIGN_PARAGRAPH.CENTER

    asm = result.get("assembly", {})
    params = result.get("params", {})
    doc.add_paragraph(
        f"Assembly: {asm.get('mode', '?')}  "
        f"(heavy={asm.get('heavy') or '-'}, light={asm.get('light') or '-'})  |  "
        f"Chains: {', '.join(result.get('chains', {}))}")
    doc.add_paragraph(
        f"Exposure cutoff: relSASA >= {params.get('exposure_cutoff', 0.25)}  |  "
        f"pH {params.get('ph', 7.4)}  |  formulation pH "
        f"{params.get('formulation_ph', 6.0)}  |  pKa set "
        f"{params.get('pka_set', 'IPC_protein')}")
    doc.add_paragraph(
        "Screening tool only - NOT an in-vivo PK model. Mechanisms that need "
        "the Fc, the antigen or in-vivo sampling are marked explicitly.",
        style="Intense Quote")

    # ---- mechanism checklist ---------------------------------------------
    checklist = result.get("mechanism_checklist", [])
    if checklist:
        doc.add_heading("Mechanism checklist", level=1)
        doc.add_paragraph(
            "Each mechanism is labelled by how much can be computed from an "
            "isolated V-domain structure.")
        table = doc.add_table(rows=1, cols=3)
        table.style = "Light Grid Accent 1"
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        _header_row(table, ["Mechanism", "Computability", "Interpretation"])
        for m in checklist:
            row = table.add_row()
            _set_cell(row.cells[0], m.get("label", m.get("id", "")), bold=True)
            comp = m.get("computability", "")
            _set_cell(row.cells[1], comp, bold=True,
                      color=_COMPUTABILITY_COLORS.get(comp))
            interp = m.get("verdict", "")
            if m.get("caveat"):
                interp += f"\nNote: {m['caveat']}"
            _set_cell(row.cells[2], interp)
            for cell in row.cells:
                for p in cell.paragraphs:
                    for run in p.runs:
                        run.font.size = _Pt(9)

    # ---- cross-chain comparison ------------------------------------------
    chain_specific = result.get("chain_specific") or {}
    chain_ids = list(result.get("chains", {}))
    if len(chain_ids) > 1 and chain_specific:
        doc.add_heading("Chain-specific comparison", level=1)
        metrics = [k for k in _METRIC_LABELS if k in chain_specific]
        table = doc.add_table(rows=1, cols=2 + len(chain_ids))
        table.style = "Light Grid Accent 1"
        _header_row(table, ["Metric"] + chain_ids + ["Higher"])
        for key in metrics:
            entry = chain_specific[key]
            row = table.add_row()
            _set_cell(row.cells[0], _METRIC_LABELS[key], bold=True)
            higher = entry.get("higher")
            for j, c in enumerate(chain_ids):
                val = entry.get("values", {}).get(c)
                txt = "-" if val is None else (
                    f"{val:.1f}" if isinstance(val, float) else str(val))
                _set_cell(row.cells[1 + j], txt,
                          bold=(c == higher),
                          color=(0x00, 0x60, 0xC0) if c == higher else None)
            _set_cell(row.cells[1 + len(chain_ids)], higher or "tie",
                      bold=True,
                      color=(0x00, 0x60, 0xC0) if higher else None)
            for cell in row.cells:
                for p in cell.paragraphs:
                    for run in p.runs:
                        run.font.size = _Pt(9)

    # ---- per-chain detail -------------------------------------------------
    for cid, d in result.get("chains", {}).items():
        heading_txt = (f"Chain {cid} ({d.get('chain_type', '?')}, "
                       f"{d.get('length', '?')} aa)")
        doc.add_heading(heading_txt, level=1)

        iface = d.get("interface", {})
        prot = d.get("protease", {})
        ss = d.get("disulfide", {})
        hyd = d.get("exposed_hydrophobic", {})
        pi = d.get("pi") or {}
        ptm_sites = d.get("ptm_sites", [])

        rows = [
            ("Role", d.get("role", "?")),
            ("Fv interface", f"{iface.get('n_residues', 0)} residues, "
                             f"{iface.get('buried_area', 0.0):.1f} A^2 buried, "
                             f"{iface.get('hydrophobic_fraction', 0.0) * 100:.0f}% hydrophobic"),
            ("Exposed hydrophobic surface",
             f"{hyd.get('n_residues', 0)} residues, {hyd.get('total_area', 0.0):.1f} A^2"),
            ("Protease candidates",
             f"{prot.get('n_exposed', 0)} exposed "
             f"({prot.get('n_exposed_cdr', 0)} in CDRs) of {prot.get('n_sites', 0)} motif hits"),
            ("Disulfides",
             f"{len(ss.get('disulfides', []))} paired; "
             f"{ss.get('n_free_cys', 0)} free Cys"),
            ("Exposed PTM sites",
             f"{sum(1 for s in ptm_sites if s.get('exposed'))}/{len(ptm_sites)}"),
        ]
        if pi:
            rows.append((
                "pI / net charge",
                f"pI {pi.get('pI_selected', float('nan')):.2f}; "
                f"q(pH7.4) {pi.get('net_charge_ph74', float('nan')):+.2f}; "
                f"q(form) {pi.get('net_charge_formulation_ph', float('nan')):+.2f}"))
        _add_kv_table(doc, rows)

        # exposed interface-core hydrophobics
        core = d.get("interface_core_exposed_hydrophobic", [])
        if core:
            doc.add_heading("Exposed former-interface hydrophobics", level=2)
            for r in core:
                doc.add_paragraph(
                    f"{r['pos']} {r['aa']} ({r.get('region', '-')}), "
                    f"relSASA={r.get('rel_sasa', 0.0):.2f}",
                    style="List Bullet")
        elif d.get("chain_type") == "H" or len(chain_ids) == 1:
            doc.add_paragraph("No exposed former-interface hydrophobic residues detected.")

        # protease candidate table
        sites = prot.get("exposed_sites", [])
        if sites:
            doc.add_heading("Exposed protease candidate sites", level=2)
            table = doc.add_table(rows=1, cols=5)
            table.style = "Light Grid Accent 1"
            _header_row(table, ["Position", "AA", "Region", "relSASA", "Protease family"])
            for site in sites[:_MAX_TABLE_ROWS]:
                row = table.add_row()
                _set_cell(row.cells[0], site.get("pos", ""))
                _set_cell(row.cells[1], site.get("aa", ""))
                region = site.get("region", "-")
                _set_cell(row.cells[2], region,
                          bold=region.startswith("CDR"),
                          color=(0xB0, 0x00, 0x00) if region.startswith("CDR") else None)
                _set_cell(row.cells[3], f"{site.get('rel_sasa', 0.0):.3f}")
                families = ", ".join(sorted({m.get("protease", "")
                                             for m in site.get("motifs", [])}))
                _set_cell(row.cells[4], families)
                for cell in row.cells:
                    for p in cell.paragraphs:
                        for run in p.runs:
                            run.font.size = _Pt(9)
            if len(sites) > _MAX_TABLE_ROWS:
                doc.add_paragraph(
                    f"... {len(sites) - _MAX_TABLE_ROWS} more exposed sites "
                    f"in the CSV/JSON report.")

        # borderline protease candidates (below cutoff, near-cutoff)
        borderline = prot.get("borderline_sites", [])
        if borderline:
            lo = result.get("params", {}).get("borderline_cutoff", 0.15)
            hi = result.get("params", {}).get("exposure_cutoff", 0.25)
            doc.add_heading("Borderline protease candidates", level=2)
            doc.add_paragraph(
                f"relSASA between {lo:.2f} and {hi:.2f}: below the exposure "
                f"cutoff, listed for manual review (not counted as exposed).")
            table = doc.add_table(rows=1, cols=5)
            table.style = "Light Grid Accent 1"
            _header_row(table, ["Position", "AA", "Region", "relSASA", "Protease family"])
            for site in borderline[:_MAX_TABLE_ROWS]:
                row = table.add_row()
                _set_cell(row.cells[0], site.get("pos", ""))
                _set_cell(row.cells[1], site.get("aa", ""))
                region = site.get("region", "-")
                _set_cell(row.cells[2], region,
                          bold=region.startswith("CDR"),
                          color=(0xB0, 0x00, 0x00) if region.startswith("CDR") else None)
                _set_cell(row.cells[3], f"{site.get('rel_sasa', 0.0):.3f}")
                families = ", ".join(sorted({m.get("protease", "")
                                             for m in site.get("motifs", [])}))
                _set_cell(row.cells[4], families)
                for cell in row.cells:
                    for p in cell.paragraphs:
                        for run in p.runs:
                            run.font.size = _Pt(9)
            if len(borderline) > _MAX_TABLE_ROWS:
                doc.add_paragraph(
                    f"... {len(borderline) - _MAX_TABLE_ROWS} more borderline "
                    f"sites in the CSV/JSON report.")

        # PTM table
        if ptm_sites:
            doc.add_heading("Chemical PTM liabilities", level=2)
            ordered = sorted(ptm_sites,
                             key=lambda s: (not s.get("exposed"),
                                            -s.get("rel_sasa", 0.0)))
            table = doc.add_table(rows=1, cols=6)
            table.style = "Light Grid Accent 1"
            _header_row(table, ["Position", "AA", "Region", "relSASA",
                                "Motif", "Risk / exposure"])
            for site in ordered[:_MAX_TABLE_ROWS]:
                row = table.add_row()
                _set_cell(row.cells[0], site.get("pos", ""))
                _set_cell(row.cells[1], site.get("aa", ""))
                _set_cell(row.cells[2], site.get("region", "-"))
                _set_cell(row.cells[3], f"{site.get('rel_sasa', 0.0):.3f}")
                _set_cell(row.cells[4], site.get("motif", ""))
                risk = site.get("motif_risk", "")
                exposed = "exposed" if site.get("exposed") else "buried"
                color = (0xB0, 0x00, 0x00) if site.get("exposed") else (0x60, 0x60, 0x60)
                _set_cell(row.cells[5], f"{risk} / {exposed}",
                          bold=bool(site.get("exposed")), color=color)
                for cell in row.cells:
                    for p in cell.paragraphs:
                        for run in p.runs:
                            run.font.size = _Pt(9)
            if len(ordered) > _MAX_TABLE_ROWS:
                doc.add_paragraph(
                    f"... {len(ordered) - _MAX_TABLE_ROWS} more PTM sites "
                    f"in the CSV/JSON report.")

        for w in d.get("warnings", []):
            p = doc.add_paragraph(style="List Bullet")
            r = p.add_run(w)
            r.font.color.rgb = _RGBColor(0xC0, 0x66, 0x00)

    # ---- global warnings / limitations -----------------------------------
    if result.get("warnings"):
        doc.add_heading("Warnings", level=1)
        for w in result["warnings"]:
            doc.add_paragraph(w, style="List Bullet")

    if result.get("limitations"):
        doc.add_heading("Limitations", level=1)
        for lim in result["limitations"]:
            doc.add_paragraph(lim, style="List Bullet")

    outdir = os.path.dirname(output_path)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    doc.save(output_path)
    return True
