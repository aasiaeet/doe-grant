# DOE Genesis Mission Phase I --- Proposal Repository

**Title.** From Microbial Dark Matter to Causal Metabolite Control Points in DOE Rhizosphere Systems

**RFA.** DE-FOA-0003612 (Genesis Mission, Focus Area 2-C: Predictive Engineering of Microbial Communities)

**PIs.** Siyuan Ma (lead) and Amir Asiaee (co-PI) — both in the Department of Biostatistics, Vanderbilt University Medical Center.

**Deadline.** 2026-04-28.

## Status

First complete draft, compiled and page-compliant. Narrative = 5 pages exactly; Project Summary = 1 page. Siyuan is lead PI. Citations are bare superscript (no brackets), clickable via hyperref. Section 3 includes three compact equations (ICP invariance, Double ML orthogonalization, weighted conformal interval). Figure 2 (milestones) is a compact wrapfig sitting alongside the M1/M2/M3 text. Siyuan's voice preserved throughout Section 1 (Background) and Section 2 Aim 2 (SynCom nomination).

## File tree

```
doc/
  proposal.tex                 # full proposal: title + 5-pg narrative + appendices
  project_summary.tex          # 1-page abstract (separate file per FOA)
  siyuan_aims_ported.tex       # pandoc port of Siyuan-aims.docx (reference only)
  Makefile                     # make proposal | summary | all | clean
  README.md                    # this file
  appendices/
    facilities.tex             # Appendix 2 (1 page)
    equipment.tex              # Appendix 3 (0.5 page)
    synergistic_asiaee.tex     # Appendix 5 - Amir (1 page) -- PLACEHOLDER
    synergistic_ma.tex         # Appendix 5 - Siyuan (1 page) -- PLACEHOLDER
    foreign_connections.tex    # Appendix 6
    letters.tex                # Appendix 7 - letter templates
  bib/
    references.bib             # 48 BibTeX entries (14 flagged % VERIFY)
  figures/
    fig1_architecture.tex      # TikZ: 3-layer pipeline (Fig 1 in Narrative)
    fig2_milestones.tex        # pgfgantt: 9-month timeline (Fig 2 in Narrative)
```

## Build

```bash
make proposal    # → proposal.pdf (15 pages: 1 title + 5 narrative + 3 bib + 6 appendices)
make summary     # → project_summary.pdf (1 page + header block)
make all         # both
make clean
```

## DOE FOA format requirements (DE-FOA-0003612)

| Item                                    | Limit / spec                          |
|-----------------------------------------|---------------------------------------|
| Paper size                              | 8.5 x 11 in                           |
| Margins                                 | 1 in on all four sides                |
| Body font                               | >= 11 point, any standard font        |
| Project Narrative                       | 5 pages MAX (figures/tables included) |
| Project Summary / Abstract              | 1 page MAX                            |
| Appendix 1 (Bibliography)               | no page limit                         |
| Appendix 2 (Facilities & Resources)     | 1 page MAX                            |
| Appendix 3 (Equipment)                  | 0.5 page MAX                          |
| Appendix 5 (Synergistic Activities)     | 1 page per senior/key person MAX      |
| Letters of Commitment (per institution) | 1 page each                           |
| Letters of Collaboration                | EXACTLY 2 sentences each              |
| Submission format                       | single machine-readable PDF           |

## TODO before submission

### Critical (must-do, 9-day timeline)

- [ ] **Confirm partnership with Chris Henry (Argonne).** Subagent has not been contacted yet; Siyuan's student arranges intro. Budget line: $20K subaward.
- [ ] **Confirm VUMC limited submission clearance** — VUMC OSP must approve DE-FOA-0003612 Focus Area 2-C as a lead submission for Asiaee.
- [ ] **Confirm SAM.gov and Grants.gov registrations** — both VUMC and Vanderbilt must be actively registered.
- [ ] **Title-page fill-ins** (`proposal.tex`): phone number; admin contact name/phone/email; final budget numbers. Currently marked \textit{TBD}.
- [ ] **Budget + budget justification** — separate R\&R Budget form in Grants.gov; SF-424. Phase I cap \$500K--\$750K. Argonne subaward $20K (partner). Remaining: VUMC personnel (Asiaee %effort + postdoc/student), VU personnel (Ma %effort + postdoc/student), computing, indirect, travel.
- [ ] **Biosketches + current/pending support** — both PIs, Henry. Separate Grants.gov forms.
- [ ] **Excel Application Template** (Field 12 of SF-424) — senior/key personnel list, computational-resource estimate, focus area. Download from Grants.gov "Related Documents" on the RFA page.

### Bibliography flags (`bib/references.bib`)

14 entries are marked `% VERIFY`. Most are Siyuan's refs where the docx truncated co-authors; co-authors should be filled in before submission. Specifically:

- Siyuan refs 4, 5, 6, 11, 13, 14, 15, 16, 18, 19, 20, 23 — co-authors truncated
- `wang2025genomeocean` — first-author name needs confirmation from bioRxiv
- `asiaee2025causaldiscovery`, `asiaee2026conformal`, `asiaee2026causalwrap` — the subagent's arXiv search returned IDs with a nonstandard month prefix (26XX). **Amir should replace these with the correct arXiv IDs and full author lists, or remove entries not yet on arXiv.** The proposal body currently does NOT cite these (citations were replaced with the general Vovk conformal-prediction reference to be safe).

### Appendices

- [ ] **Synergistic Activities** (`synergistic_asiaee.tex`, `synergistic_ma.tex`) — these are placeholders. Both PIs should review and edit their own lists.
- [ ] **Facilities** — replace `\textit{TBD}` fields if necessary (current content is plausible for Vanderbilt; verify ACCRE allocation details).
- [ ] **Letters of Commitment (3)** — VUMC, Vanderbilt, Argonne. 1 page each, institution-signed.
- [ ] **Letter of Collaboration** — Chris Henry (exact 2-sentence format, `appendices/letters.tex` has the template).

### Optional / parallel

- Preliminary figures: a separate AI coder prompt at `/home/amir/repo/DOE/coder_prompt.md` specifies 3 feasibility experiments (ESM2 dark-matter UMAP, TabPFN vs MelonnPan benchmark, ICP synthetic demo). If results arrive before April 28, add 1--2 figures to Section 3 of the narrative (will require trimming text elsewhere to stay at 5 pages).
- Narrative revisions based on Siyuan's feedback. Draft is deliberately assertive and DOE-language-forward (``causal control points,'' ``AI advantage'') to match FOA review criteria; soften if Siyuan prefers.

## Bibliography key convention

`firstAuthorLastname + year + shortKeyword`, e.g., `schadt2024populus`, `hollmann2025tabpfn`, `peters2016invariant`.
