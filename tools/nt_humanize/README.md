# Nucleotide-Input Antibody Humanization Tool (`nt_humanize`)

Independent antibody humanization tool for **nucleotide FASTA** input
(Fab VH+VL or a single VHH). It is separate from the main humanization
pipeline and reuses its germline database, Kabat/IMGT numbering, germline
comparison, and CDR definitions read-only. No main-pipeline files are modified.

Default numbering is **Kabat**. Optional `--numbering imgt` runs the whole
search/report workflow in IMGT numbering space and requires ANARCI.

## Files

| File | Purpose |
|------|---------|
| `nt_humanize.py` | CLI (`search` / `report`), sequence comparison, CDR grafting, Word report and FASTA/JSON output |
| `codon_utils.py` | standard genetic-code translation, human-preferred codons, exact IUPAC degenerate-codon search |
| `README.md` | this document |

## Requirements

- Python 3 (standard library) for translation, numbering, candidate search, and
  sequence generation.
- `python-docx` for the Word report (`report` subcommand):
  `pip install python-docx`.
- Bundled human germline databases:
  `data/germline/human_germline_kabat.json` (Kabat numbering space) and
  `data/germline/abnumber_human_imgt.json` (IMGT numbering space).
- `ANARCI` for optional `--numbering imgt` (`pip install anarci` or
  bioconda). Kabat mode does not require it.

No external alignment/AlphaFold/ProteinMPNN tools are required by this tool.
IMGT mode performs numbering through the main pipeline's ANARCI-backed
classifier; there is no portable IMGT fallback.

## Input

A nucleotide FASTA file with one record per V domain (`VH` + `VL` for Fab,
or a single VHH record). Example public dataset:

```bash
data/examples/mouse_4d5_nt_fab.fasta
```

Rules:
- Standard genetic code; complete codons required (length multiple of 3).
- Only `A/C/G/T` (case-insensitive; `U` is accepted as `T`).
- A single terminal stop codon is removed with a warning; internal stops or
  ambiguous bases are rejected.
- Chain type and Fab/VHH format are auto-detected by the existing numbering
  logic; a single heavy chain without VHH hallmarks is treated as VHH with a
  warning.
- Input FASTA headers/sequences should be parsable as standard FASTA.

## Workflow

### Step 1 — `search`: translate and compare human germline candidates

```bash
python3 tools/nt_humanize/nt_humanize.py search \
  --input data/examples/mouse_4d5_nt_fab.fasta \
  --outdir outputs
```

Add `--numbering imgt` (search and report must use the same value) to run the
entire workflow in IMGT numbering space:

```bash
python3 tools/nt_humanize/nt_humanize.py search \
  --input data/examples/mouse_4d5_nt_fab.fasta \
  --numbering imgt --outdir outputs
```

For each chain the tool:

1. Translates the nucleotide sequence to amino acids (standard code) and
   numbers it in Kabat (default) or IMGT (`--numbering imgt`) space with the
   main pipeline's numbering engine.
2. Runs the main pipeline's 9-strategy germline comparison
   (`fr_best`, `cdr_best`, `composite`, `cvi_best`, `min_backmutations`,
   `current`, `adimab_frequency`, `pioneer_frequency`, `composite_3axis`)
   and lists up to the **top 10 candidates per strategy** returned by the
   main pipeline (some strategies, e.g. `current` in IMGT mode, may return
   fewer qualifying candidates).
3. Adds, for every candidate, the **amino-acid mismatch count in
   `FR1 / FR2 / FR3 / CDR1 / CDR2`** (CDR3 excluded), plus their sum and
   insertion/deletion flags. FR1-FR3 counts use the same donor<->germline
   framework correspondence as grafting (donor FR insertions are listed
   separately and never double-counted as mismatches); strict-Kabat H93/H94
   CDR3-loop positions are excluded from FR3. CDR1/CDR2 counts are
   evaluation-only mismatches vs germline (the grafted sequence still keeps
   donor CDR1/CDR2).
4. Lists all **J gene candidates** for each chain (sorted by FR4 identity,
   then usage frequency, then matched length `n_compared` desc, then allele
   name — mirroring the main pipeline's J selection) with FR4 mismatch counts,
   compared positions, donor insertions, and J-only positions. A notice is
   printed for candidates tied on FR4 identity and usage frequency, explaining
   that the default recommendation is advisory and the user makes the final J
   choice.
5. If the donor has residues at positions absent from a candidate germline
   (i.e. region residue counts do not match), flags `INS:`/`DEL:` in the table
   and prints a detailed candidate insertion/deletion report.

Notes:
- FR1-FR3 mismatch counts use the selected numbering space's scheme FR ranges
  and the same donor<->germline framework correspondence as grafting, so a
  donor insertion is reported once as an insertion and not also as a
  mismatch. In strict Kabat, `H93/H94` belong to the CDR3 loop and are
  excluded from FR3; in IMGT, native IMGT CDR windows are used (IMGT CDR3 =
  105-117).
- Insertions/deletions (including multiple FR events in a chain) are reported
  separately from mismatch counts, and their positions follow donor sequence
  order rather than lexical position-label order.

Full candidate tables are always persisted (never rely on terminal scrollback):
- `outputs/<stem>_nt_candidates.txt` — complete human-readable tables
- `outputs/<stem>_nt_candidates.json` — machine-readable candidate data

Choose a V and J gene for every chain (all genes in the candidate tables are
valid choices), then continue to Step 2.

### Step 2 — `report`: generate humanized sequences and Word report

Numbering and CDR-graft definition:
- `--numbering kabat|imgt` (default `kabat`) selects the numbering coordinate
  space for input numbering, germline DB loading, candidate comparison, J/FR4
  matching, FR-indel detection, and grafting.
- `--scheme kabat|chothia|abm|imgt` selects the CDR-graft definition. With
  default Kabat numbering, the scheme defaults to `kabat` and other schemes
  are allowed on the Kabat backbone.
- With `--numbering imgt`, the scheme defaults to `imgt` and must remain
  `imgt`: `--numbering imgt --scheme kabat` is rejected as an incompatible
  cross-space combination.
- `--germline-dir` points to a different germline database directory
  (default `data/germline/`).

Non-interactive:

```bash
python3 tools/nt_humanize/nt_humanize.py report \
  --input data/examples/mouse_4d5_nt_fab.fasta \
  --outdir outputs \
  --v-gene H=IGHV1-3*01 L=IGKV1-39*01 \
  --j-gene H=IGHJ6*01 L=IGKJ1*01
```

Interactive selection (also triggered automatically when `--v-gene`/`--j-gene`
are omitted, or when `--interactive` is supplied):

```bash
python3 tools/nt_humanize/nt_humanize.py report \
  --input data/examples/mouse_4d5_nt_fab.fasta \
  --interactive
```

The prompt accepts a list index (or gene ID) for V and J; pressing Enter uses
the displayed default (main-pipeline J ordering for J; main-pipeline hybrid
choice for V, both computed in the selected numbering space). The J prompt
also prints the ordering rule and equal-frequency tie notices; the user can
always override the default and makes the final choice.

IMGT report example:

```bash
python3 tools/nt_humanize/nt_humanize.py report \
  --input data/examples/mouse_4d5_nt_fab.fasta \
  --numbering imgt --outdir outputs \
  --v-gene H=IGHV1-3*01 L=IGKV1D-13*01 \
  --j-gene H=IGHJ4*01 L=IGKJ1*01
```

#### Humanized sequence definition

- Standard **CDR grafting** (in the selected numbering/scheme space):
  - `FR1–FR3` from the selected human V germline
  - `FR4` from the selected human J gene
  - `CDR1–CDR3` from the donor (including the full CDR3 loop; for Kabat heavy
    chains H93–H102, and for IMGT the native IMGT CDR windows)
- VHH hallmark positions always keep the donor residue: Kabat 37/44/45/47 or
  IMGT 42/49/50/52 when `--numbering imgt` is used.
- **Donor V FR insertions** (FR1–FR3 relative to V) are identified with the
  main pipeline's numbering-aware `detect_fr_indels` and are **not retained by
  default**. The report contains a prominent warning box listing the inserted
  residue and states that retention should be judged from structure. Add
  `--keep-fr-insertions` to retain them (in interactive mode the tool asks
  `[y/N]` when V FR insertions are detected). Positions present in donor FR4
  but absent from the selected J are retained from donor by the graft to avoid
  FR4 truncation and are reported separately with `source="J"`; they are not
  controlled by `--keep-fr-insertions`.
- **CDR1/CDR2 donor insertions** belong to the donor CDR and are retained by
  standard CDR grafting; the report highlights them for structural review.
- **Donor FR deletions** (FR1–FR3 positions present in the human V germline
  but absent from the donor) are **filled with the human germline residue by
  default**. The report contains a prominent warning box listing the missing
  positions and states that germline retention is the default; deletion
  positions are also reported in the indel table and difference table.
- Non-interactive runs default to removing donor V FR insertions and keeping
  human germline residues at donor FR deletions; J-missing FR4 positions
  remain donor-derived. The report always carries prominent warnings so the
  user can decide based on structure.

#### Codon and degenerate-codon design

- Unchanged amino-acid positions reuse the original donor codon.
- Changed or newly introduced positions normally use a human-preferred codon:
  `A GCC, C TGC, D GAC, E GAG, F TTC, G GGC, H CAC, I ATC, K AAG, L CTG,
  M ATG, N AAC, P CCC, Q CAG, R CGC, S AGC, T ACC, V GTG, W TGG, Y TAC`.
- **Fallback/redundant mismatch positions** (no exact no-redundancy degenerate
  codon): the human/germline codon is chosen to be as close as possible to the
  mouse donor codon (minimal nucleotide Hamming distance, e.g. one base change
  when possible); only when all three bases would differ does it use the
  human-preferred codon. Ties prefer the human-preferred codon when it is among
  the closest, otherwise deterministic lexicographic order.
- For every donor vs humanized **amino-acid mismatch** (`donor AA != human AA`),
  the tool enumerates IUPAC degenerate codons and looks for a codon whose
  translation set is **exactly `{donor AA, human AA}`** (no extra amino acids).
  - If one or more exist, it lists the preferred one (preferring a codon that
    corresponds to the original/human codons and minimal degeneracy), together
    with its degeneracy, e.g. `SAG (2 codons)` for `E/Q`.
  - If none exists, the report marks `无无冗余兼并密码子` and lists two
    ordinary codons as the fallback: the donor original codon and the
    human-preferred codon.
- This degenerate codon is a design suggestion for variant/library construction;
  it is not embedded into the single humanized sequence.
- Insertion/deletion positions (one side absent) do not have a two-AA
  degenerate codon; the table shows `—`.
- **CDR1/CDR2 degenerate evaluation (donor vs selected germline)**: when the
  selected human V germline has the same residue counts and one-to-one aligned
  positions as the donor for **both** CDR1 and CDR2, the tool additionally
  evaluates every CDR1/CDR2 amino-acid mismatch between donor and germline.
  It searches for the same exact no-redundancy degenerate codon encoding
  `{donor CDR AA, germline CDR AA}`, falling back to the donor codon and the
  human-preferred codon for the germline AA. Because the germline database
  stores amino acids only, the germline reference codon is the human-preferred
  codon, not an experimentally observed germline codon. Standard CDR grafting
  still keeps the donor CDR1/CDR2 in the humanized sequence; this evaluation
  is supplementary for degenerate-library design. The germline reference codon
  uses the human-preferred codon when an exact degenerate codon exists; for
  fallback entries, it likewise uses the codon closest to the donor codon (or
  the human-preferred codon when all three bases differ). If either CDR1 or
  CDR2 count/aligned position set differs, the evaluation is skipped and noted
  in the report.

## Report contents (`<stem>_nt_humanize_report.docx`)

Landscape Word report with:
- Header recording input format, CDR graft scheme, and numbering space
- Prominent red warning boxes for donor FR insertions (default not retained),
  donor FR deletions (default germline residues retained), donor CDR
  insertions (retained by CDR grafting), and J-missing FR4 positions
- Per-chain basic info, selected V/J, numbering space, and per-region mismatch
  statistics (`FR1/FR2/FR3/CDR1/CDR2` and `FR4(J)`)
- Insertion/deletion detail table with treatment
- Amino-acid sequence comparison and nucleotide comparison, aligned by
  numbered position, with differences/insertion-deletions in **red**
- Difference table with position, region, original/humanized AA, codons,
  exact no-redundancy degenerate codon, and fallback two-codon suggestion
- CDR1/CDR2 degenerate evaluation table (donor AA vs selected germline AA,
  donor codon, germline reference codon with donor-nearest preference for
  fallback entries, degenerate suggestion), or an explicit skip note when
  CDR1/CDR2 lengths do not both align
- Original and humanized FASTA sequences (nucleotide and amino acid) with
  differing positions/codons highlighted in red, plus two extra degenerate NT
  sequences (`_original_nt_degenerate`, `_humanized_nt_degenerate`): positions
  with an exact no-redundancy degenerate codon (from the difference table and
  CDR1/CDR2 evaluation) are replaced by that codon; difference-table mismatch
  positions whose only suggestion is redundant/fallback keep their original
  codon unchanged and are highlighted in blue (CDR evaluation fallback
  positions are not marked blue because they are not sequence-difference
  positions)
- Output file names

## Outputs (all under the chosen `--outdir`, default `outputs/`)

| File | Description |
|------|-------------|
| `<stem>_nt_candidates.txt` | Full 9-strategy candidate tables + J tables + indel warnings |
| `<stem>_nt_candidates.json` | Candidate data (machine-readable) |
| `<stem>_nt_humanize_report.docx` | Word report |
| `<stem>_nt_humanized.fasta` | Humanized nucleotide FASTA |
| `<stem>_nt_humanized_aa.fasta` | Humanized amino-acid FASTA |
| `<stem>_nt_humanize_result.json` | Selected genes, stats, events, differences, degenerate codons, CDR1/CDR2 degenerate evaluation |

Outputs are written to `outputs/` by default, which is gitignored; results are
never intended to be committed.

## Testing

```bash
python3 tests/test_nt_humanize.py
```

The tests use only public examples/synthetic inputs and temporary output
directories; they cover translation, degenerate codons, search tables, report
generation, FR/CDR insertion handling, VHH hallmark preservation, CDR1/CDR2
degenerate evaluation (aligned and skipped cases), and full IMGT
search/report/VHH modes (including cross-space scheme rejection).

## Limitations / notes

- Default numbering space is Kabat. IMGT is optional via `--numbering imgt`
  and requires ANARCI; `report --numbering imgt` enforces `--scheme imgt`.
- FR1–FR3 insertion/deletion detection uses the main pipeline's numbering
  space; FR1-FR3 mismatch counts and grafting use the resulting framework
  correspondence (the tool locally fixes donor-deletion correspondence so
  downstream positions are not shifted). CDR1/CDR2 mismatch counts remain
  shared-position evaluation counts (CDR3 excluded).
- Candidate FR1-FR3 mismatch counts follow the aligned graft correspondence;
  CDR1/CDR2 are evaluation mismatches and CDR3 is excluded. Insertions/
  deletions are flagged and detailed separately. The `current` strategy may
  return fewer than 10 candidates because it reports only germlines passing
  its top-frequency threshold.
- The main pipeline is intentionally not modified. For donor-deletion
  regions, the independent tool builds a local deletion-safe framework
  correspondence and graft assembly (shared scheme labels for matched
  positions; germline-only labels reported as deletions and retained by
  default).
- The report is an informational design aid; FR insertion retention and
  back-mutation/library design should be confirmed with structural analysis.
