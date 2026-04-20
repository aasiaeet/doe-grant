# External Audit Prompt: DOE Genesis Mission Phase I Proposal

## Paper / proposal overview

- **Title.** From Microbial Dark Matter to Causal Metabolite Control Points in DOE Rhizosphere Systems
- **Venue.** U.S. Department of Energy, Genesis Mission, **FOA DE-FOA-0003612**, **Phase I** ($500K--$750K, 9 months), **Focus Area 2-C: Predictive Engineering of Microbial Communities** (Biological and Environmental Research, Office of Science)
- **Submission deadline.** 2026-04-28, 11:59 PM Eastern
- **Current compiled artifacts.** Project Narrative `proposal.pdf` (18 pages total: 1 title page + 7 narrative pages + 3 bibliography pages + 7 appendices). Project Summary `project_summary.pdf` (1 page)
- **FOA page limits.** Project Narrative: 5 pages MAX (includes figures, tables, captions). Project Summary: 1 page MAX. Appendix 2 Facilities: 1 page MAX. Appendix 3 Equipment: 0.5 page MAX. Appendix 5 Synergistic Activities: 1 page per senior personnel. Letters of Collaboration: EXACTLY 2 sentences each. Body font ≥ 11 point, 1-inch margins on all four sides.
- **Current narrative page count.** 7 pages (TWO pages OVER the 5-page FOA limit). The narrative needs trimming before submission, but content-level correctness is the priority for this audit; the PI will compress afterward.
- **Lead PI.** Siyuan Ma, PhD (Department of Biostatistics, Vanderbilt University Medical Center). **Co-PI.** Amir Asiaee, PhD (Department of Biostatistics, VUMC). **Intellectual partner (Category 1 DOE Lab).** Christopher S. Henry (Argonne National Laboratory; KBase / ModelSEED).
- **One-paragraph summary.** The proposal combines protein-language-model (ESM2) embeddings of microbial dark-matter genes, tabular-foundation-model (TabPFN v2) prediction of rhizosphere metabolite modules, and a causal-identification + uncertainty layer (invariant causal prediction + debiased machine learning + selective conformal inference under intervention) to identify candidate causal control points for DOE bioenergy-relevant rhizosphere chemistry. Primary benchmark: Bio-Scales *Populus* (NMDC `nmdc:sty-11-r2h77870`); external transfer test: WHONDRS / River Corridor. The proposal positions itself as *complementary* to DOE's GenomeOcean and OPAL foundation-model efforts, adding the causal layer those programs do not provide.

## Prior self-audit

A senior-developer audit (`PROGRESS.md`) was performed internally. Summary: two of three preliminary experiments (Task A: real NMDC ESM2 UMAP; Task C: synthetic ICP recovery) land and are cited in the narrative; one (Task B: TabPFN+ESM2 vs MelonnPan on human-gut IBDMDB) was a negative result and is **intentionally not cited** in the narrative. Decision-gate criterion G1 was softened from "≥0.10 Spearman lift" to "≥0.05 lift OR ≥55% win rate" based on Task B pattern. **Do not trust the self-audit.** Verify independently.

## File manifest (audit package)

```
audit_package/
  AUDIT_PROMPT.md                          (this file)
  proposal.tex                             (Project Narrative; LaTeX source)
  proposal.pdf                             (compiled narrative; 18 pages)
  project_summary.tex                      (1-page abstract; LaTeX source)
  project_summary.pdf                      (compiled 1-page abstract)
  bib/references.bib                       (54 entries; 18 lines marked "% VERIFY")
  appendices/
    facilities.tex                         (Appendix 2, 1 page)
    equipment.tex                          (Appendix 3, 0.5 page, proposes $50K GPU server)
    synergistic_asiaee.tex                 (Appendix 5, Co-PI)
    synergistic_ma.tex                     (Appendix 5, Lead PI)
    foreign_connections.tex                (Appendix 6)
    letters.tex                            (Appendix 7, commitment + collaboration letter templates)
  figures/
    fig1_architecture.tex                  (TikZ: 3-layer pipeline)
    fig2_milestones.tex                    (TikZ: 9-month Gantt/milestone chart)
    fig_scm.tex                            (TikZ: variable-annotation causal DAG)
    prelim/
      ranking.md                           (preliminary-experiment triage)
      taskA/                               (real NMDC ESM2 UMAP; code + figure + data)
        run_taskA.py
        summary.md
        fig_esm2_dark_matter_umap.{pdf,png}
      taskB/                               (real TabPFN v2 baseline comparison)
        run_taskB_benchmark.py
        summary.md
        fig_baseline_comparison.{pdf,png}
        results.csv
      taskC/                               (synthetic ICP recovery)
        sim_code.py
        summary.md
        fig_icp_synthetic.{pdf,png}
        environment_sweep_summary.csv
  PROGRESS.md                              (internal self-audit)
  DE-FOA-0003612-000001.pdf                (the FOA; for reference)
```

---

## Audit tasks — please work through these systematically

Write your complete report inside a single markdown code block using LaTeX notation for all math (see bottom of this document for the exact output format). For every item give PASS / FLAG / BLOCK and cite file:line or figure number.

### A. Writing consistency

**A1. Verify every numeric claim in the narrative body.** The narrative cites specific preliminary-experiment numbers. For each, trace to the source CSV/JSON and recompute.

| Claim location in proposal.tex | Claimed number | Source to check |
|---|---|---|
| §1 "approach" paragraph | 76% lift over shuffled baselines (p=0.042) for ESM2 coherence | `figures/prelim/taskA/summary.md` and `data/processed/metrics.json` |
| §1 "approach" paragraph | AUC 0.998 vs 0.700 | `figures/prelim/taskC/summary.md` and `data/pair_scores_two_env.csv` |
| §3 "Preliminary feasibility" | MAG 87.3% complete, 3.4% contamination | `figures/prelim/taskA/summary.md` |
| §3 "Preliminary feasibility" | 906 dark-matter + 906 annotated ORFs | `figures/prelim/taskA/summary.md` |
| §3 "Preliminary feasibility" | k=5 coherence 0.361 vs 0.205 (+0.156; p=0.042) | `figures/prelim/taskA/data/processed/metrics.json` |
| §3 "Preliminary feasibility" | 27 genotypes × 2–10 environments, 3 true edges, 20 confounded | `figures/prelim/taskC/sim_code.py` |
| §3 "Preliminary feasibility" | 3/3 vs 0/3 top-10 recovery; AUC 0.998 vs 0.700 | `figures/prelim/taskC/summary.md` and environment_sweep CSVs |
| §6 G1 "preliminary benchmarking" | TabPFN+ESM2 0.211 vs MelonnPan 0.271, 38/80 metabolites | `figures/prelim/taskB/summary.md` and `results.csv` |

Specifically verify:
- Is "76% lift" correct given the absolute lift 0.156 and baseline 0.205? Compute 0.156/0.205.
- Does `metrics.json` match `summary.md` exactly?
- Does the Task C environment-sweep match the claimed AUC at different environment counts?

**A2. Figure-vs-caption audit.** For each figure:
- **Fig 1 (architecture):** visually inspect the diagram vs. the caption. Does every element the caption names (ESM2 representation, TabPFN, ICP, Double ML, conformal, mechanistic triangulation via Henry) appear?
- **Fig 2 (SCM variable annotation):** the caption describes $X$, $M$, $T$, $Z$, $E$, $U$ and the edges $E \to X$, $E \to M$, $Z \to X$, $Z \to M$, $U \to X$, $U \to M$, $T \to M$. Verify all labels and arrows render.
- **Fig 3 (preliminary):** two-panel figure. (a) is the real ESM2 UMAP; (b) is the synthetic ICP. Verify both panels render and the caption numbers (0.361 vs 0.205, $p{=}0.042$, AUC 0.998 vs 0.700) match the subfigure data.
- **Fig 4 (milestones Gantt):** three stages spanning exactly 3 months each (M1–M3, M4–M6, M7–M9), three milestones M1/M2/M3 at stage boundaries. Verify the Decision Gate M2 is visually distinguished.

**A3. Prose-vs-data for "Direct precedent" paragraph.** The narrative cites 11 PI papers as "our work." Verify against the bib file:
- Each Asiaee entry: does the paper actually exist? Is the arXiv ID live and resolvable?
- Each Ma entry: same check.
- Do the paper titles match the work being claimed?

**A4. Cross-references.** Verify every `\ref{...}` resolves to a real `\label{...}` and every figure/table has exactly one referring location. Labels: `fig:arch`, `fig:scm`, `fig:prelim`, `fig:gantt`, `eq:icp`, `eq:dml`, `eq:conformal`.

**A5. Compliance with FOA format.** Verify the compiled PDF:
- Paper size 8.5 × 11 inches (FOA requirement)
- 1-inch margins on all four sides (FOA requirement)
- Body font ≥ 11 point (FOA requirement) — we use Helvetica via `[scaled=0.94]{helvet}`; is the declared 11pt size compliant?
- Narrative ≤ 5 pages (FOA hard limit; **currently 7 pages, known overflow, flag for trimming**)
- Project Summary ≤ 1 page (FOA hard limit; currently 1 page)
- Single machine-readable PDF (FOA requirement)
- Title page required; does not count toward 5-page narrative limit (confirmed in FOA p. 69)

**A6. Required FOA narrative elements.** The FOA p. 71 lists six required narrative sections with suggested proportions. Verify all six are present:
- Background / Introduction (~1 page)
- Project Objectives (~0.5 page)
- Proposed Research and Methods (~1.5 pages)
- Milestones in the Nine Months (~1 page)
- Data Sources and Models (~0.5 page)
- Decision Gate Metrics (~0.5 page)

### B. Citation and literature audit

**B1. Existence check for every .bib entry.** Web-search the title of each of the 54 entries in `bib/references.bib`. For each:
- Does the paper exist under this title?
- Are all author names correct (first AND last names)?
- Is the year, venue, volume, and page range accurate?

Entries tagged `% VERIFY` in the bib file have known-truncated co-author lists or unverified metadata; prioritize these. Known concerns:
- `wu2025flavones`, `yang2023streptomyces`, `compant2025harnessing`, `tao2023microbial`, `mallick2019predictive`, `bahram2018structure`, `li2024metaanalysis`, `getzke2023cofunctioning`, `freirezapata2024microbiome`, `baker2024nutrient`, `shaffer2022standardized`, `novak2024brachypodium`: co-author lists truncated to "X and others".
- `wang2025genomeocean`: first-author name not confirmed.
- `asiaee2025causaldiscovery` (arXiv 2512.24696), `asiaee2026causalwrap` (arXiv 2603.02015): PI confirms these are his papers but arXiv IDs use an unusual month prefix (26XX implying post-March-2026 dates); please verify IDs resolve.
- `asiaee2026conformal` (arXiv 2603.02204): PI confirms real.
- `ma2024multiomics`, `ma2024strainsignatures`: full metadata to be filled by Siyuan Ma before submission.

**B2. In-text citation audit.** For each `\citep` or `\citet` in `proposal.tex`, verify that the cited paper actually supports the claim at the point of use:
- `\citep{korenblum2020rhizosphere,fracchia2024microbial,mclaughlin2023core}` for "30–75% of rhizosphere metabolite features are microbially produced" (§1): does each paper actually provide this statistic or does the range aggregate across them?
- `\citep{peters2016invariant}` for the ICP invariance equation: verify this is the correct original source.
- `\citep{chernozhukov2018double}` for the debiased-ML estimator: verify equation matches the paper.
- `\citep{vovk2005algorithmic}` for conformal prediction: verify this is the canonical book/source.
- `\citep{asiaee2026conformal}` for the interventional conformal method: verify this Asiaee paper actually proposes the method described.

**B3. Missing citations.** Identify any important related work that should be cited but isn't:
- For causal discovery in microbiome: is there more recent work (2023–2026) we should cite?
- For genotype-to-phenotype prediction in plants: competitors we're missing?
- For foundation models on microbial data: anything besides GenomeOcean that should be acknowledged?

**B4. Novelty risk.** Has any component of the proposed pipeline (ESM2 + TabPFN + ICP) been published elsewhere first, particularly for microbiome data? Search for 2024–2026 preprints and papers that pre-empt the core claim.

### C. Methodology

**C1. ICP as applied here.** The narrative applies ICP (Eq. 1) treating (genotype, site) as the environment indicator with $|\mathcal{E}|=54$ cells. Is this valid?
- Each cell has only a few biological replicates (Bio-Scales is 318 metagenomes / 54 = ~6 per cell). Is ICP's conditional-distribution test well-powered at this $n$ per environment?
- Compositionality: ICP is applied after CLR transform. Does CLR preserve the conditional-independence structure required by ICP?
- Latent confounding: the narrative cites `asiaee2025causaldiscovery,pal2025dagdecoration` as our extensions for latent confounding; verify these methods actually apply to this setting.

**C2. Double ML as applied here.** Eq. 2 gives the orthogonalized estimator under a partially linear specification $M = \theta T + g(Z) + \varepsilon$. Is this specification reasonable when $T$ is itself a microbiome-feature coordinate that is compositionally coupled to other entries of $X$ (which are the confounders $Z$ in this formulation)?

**C3. Conformal under intervention.** Eq. 3 uses weighted split conformal with density-ratio weights $w_i$. Is this correct given that a "compositional intervention" (SynCom design) produces a test distribution that may have support mismatch with the training distribution?

**C4. Preliminary Task C.** The synthetic simulator (`taskC/sim_code.py`):
- Are the 3 "true causal edges" planted in a way that would actually favor the proposed ICP over Spearman in a non-trivial way? Or is the benchmark designed so that any invariance-aware method wins?
- Does the environment-sweep summary support or weaken the central claim?

**C5. Preliminary Task A.** On the dark-matter UMAP:
- The full-set coherence (including `other_annotated`) is NOT significant ($p=0.344$). The narrative cites only the named-function subset ($p=0.042$). Is the subsetting decision post-hoc or pre-registered?
- Is 906 + 906 genes from a single MAG a sufficient demonstration, or is this cherry-picking?

### D. Code

For each task directory under `figures/prelim/`:

**D1. Task A (`run_taskA.py`):** Verify:
- MAG was downloaded from the claimed NMDC URL
- ORF prediction / functional annotation logic matches the summary
- ESM2 embedding call uses `facebook/esm2_t33_650M_UR50D` with mean-pool over last hidden state
- UMAP parameters: n_neighbors=15, min_dist=0.1, cosine distance after 50-d PCA
- kNN coherence statistic implementation: k=5; correctly excludes `other_annotated` in the named-function cut
- Permutation test: how many permutations? Is the p=0.042 reproducible?

**D2. Task B (`run_taskB_benchmark.py`):** Verify:
- TabPFN v2 is actually called (not a surrogate) — check for `TabPFNRegressor` import and `.fit(...).predict(...)` call
- MelonnPan baseline is the real R package or a faithful reimplementation
- ESM2 features are PCA-reduced to 32 components (as stated in summary)
- Evaluation is held-out, not in-sample

**D3. Task C (`sim_code.py`):** Verify:
- 27 genotypes × 2 environments SCM
- 50 gene modules, 10 metabolite modules, 5 latent env confounders
- True edges: [(4,1), (17,6), (38,3)] planted as invariant
- 20 environment-specific confounded links
- ICP-style screen: is it actually ICP or a multivariate ridge approximation? (the summary says "multivariate screening approximation"; is that an acceptable simplification for a preliminary figure?)

### E. Experiment and proposal design

**E1. Is G1 defensible?** The Decision Gate G1 threshold was softened from ≥0.10 to ≥0.05 lift OR ≥55% win rate based on Task B results. Is this softening ethically principled or retrospective lowering of the bar?

**E2. Is the Phase II trajectory realistic?** The narrative names ORNL-CBI, JBEI, and EMSL as Phase II experimental partners. Are these institutions actually positioned to execute EcoFAB-2.0 validation, $^{15}$N isotope tracing, and field trials on DOE bioenergy common gardens? Is there evidence the PIs have relationships with any of these?

**E3. Budget reasonableness.** The proposal budgets:
- Argonne subaward: $20,000
- On-premises GPU server (Appendix 3): ~$50,000
- Total within $500K–$750K cap
- Title page still marks VUMC personnel and total as TBD

Is $20K an appropriate subaward for real intellectual contribution from C. Henry?

**E4. Teaming compliance.** Phase I requires partners from at least 2 of 3 categories:
1. DOE/NNSA National Lab or Scientific User Facility
2. Industry
3. IHE/Non-profit
VUMC satisfies (3); Argonne satisfies (1). Is the Argonne intellectual contribution (ModelSEED metabolic-model curation, triangulation) concrete enough to satisfy the FOA's "intellectual contributions" requirement, or is it service-oriented?

### F. Venue assessment

This is a committed submission to DOE Genesis Phase I Focus Area 2-C. The audit should still evaluate fit and alternatives:

**F1. Fit to the nominal target (Genesis 2-C).** Review the FOA text (p. 14–16 of `DE-FOA-0003612-000001.pdf`, specifically the 2-C objective description). Does the proposal address each bullet of 2-C?

**F2. Fit to alternative DOE Genesis focus areas.** Would the same proposal be stronger under:
- **2-B (Genotype to Phenotype):** Plant-first framing
- **2-D (Bio Design):** DBTL framing

If yes, could a secondary-focus-area designation help?

**F3. Alternative agencies.** Would this proposal fit better at:
- NSF Biological Infrastructure Directorate?
- NIH R01 (if reframed to human microbiome)?
- NIH R21 pilot?

List 2–3 alternatives with fit scores 1–10 and specific reasons.

**F4. Rank-ordered venue recommendation (conditioned on fixable issues being addressed).** Rank all considered venues assuming the 7→5 page compression, Siyuan's review, Chris Henry partnership confirmation, and title-page fill-ins are all completed. For each ranked venue: (a) fit rationale, (b) fixable issues that must be resolved for that venue specifically, (c) remaining true blockers if any. Identify true blockers that affect every venue before giving the ranking.

### G. Overall verdict

Conclude with a **GO / CONDITIONAL-GO / NO-GO** recommendation for submission to DOE Genesis Phase I 2-C by the April 28 deadline. If CONDITIONAL-GO, specify the minimum changes required.

---

## Required output format

Please write your entire audit report inside a single markdown code block so the output can be copy-pasted cleanly into downstream tools:

````
```markdown
# External Audit Report: DOE Genesis Phase I Proposal

## A. Writing consistency
### A1. Numeric claims
- 76% lift claim: PASS / FLAG / BLOCK ...
...

## B. Citation and literature
### B1. Existence check
- wu2025flavones: PASS / FLAG / BLOCK ...
...

(Continue through all sections)

## G. Overall verdict
GO / CONDITIONAL-GO / NO-GO

## Fixable issues (rank-ordered)
1. ...
2. ...

## True blockers
- ...

## Venue ranking conditioned on all fixable issues being addressed
1. DOE Genesis Phase I 2-C — fit rationale / required fixes / remaining blockers
2. ...
```
````

All math must use LaTeX notation (e.g., `$\delta = 0.05$`, `$P(M \mid X_S)$`, `$\sqrt{n}$`). Cite file:line for every finding.

Be adversarial. Verify, do not trust.
