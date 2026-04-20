# Email draft — to Siyuan Ma
# Subject: DOE Genesis Mission Phase I — full draft ready, partner question, and what we need from you (deadline April 28)

Hi Siyuan,

First — thank you. The seed version of this grant you shared was genuinely the launchpad for everything that followed. A lot of the terminology, concepts, datasets, and problems (Bio-Scales, WHONDRS, FTICR-MS, NOM, metabolite modules, GenomeOcean, OPAL, etc.) were new to me, so I spent several days reading, contemplating, and trying to understand what is actually on the data side, what the community cares about, and what a "causal microbiome" question even looks like for DOE. I also ran a handful of preliminary experiments so we have real numbers to cite, not just promises. On that base I drafted the full grant starting from your version — I kept your core framing and added a causal/identification layer plus a cross-ecosystem transfer narrative, and brought in Chris Henry (Argonne, KBase/ModelSEED) as a validation partner.

Short summary of what's in the draft:

- Full five-page project narrative, three-stage plan (Stage 1 benchmark → Stage 2 predictive layer + ICP → Stage 3 effect estimation / UQ / transfer), with a go/no-go decision gate at Month 6.
- Two preliminary experiments feeding directly into the two aims:
  (a) ESM2 neighborhood coherence for Bio-Scales dark-matter genes: +0.156 over shuffled baseline, permutation p=0.042 (supports Aim O1).
  (b) ICP-style invariance screen on a synthetic genotype×environment SCM: 3/3 true causal edges recovered in top-10 vs 0/3 for Spearman correlation, invariance AUC 0.998 vs 0.700 (supports Aim O2).
- KBase/ModelSEED triangulation as a partner-enabled validation layer through Chris Henry — this is the main structural addition beyond what you drafted.
- TabPFN v2 as the primary learner for the predictive layer, with MelonnPan / MiMeNet / elastic net / gradient boosting as fallbacks and baselines so the proposal doesn't hinge on any single tabular model.
- A compositionality treatment throughout (CLR + Bayesian zero replacement) so the reviewers don't write us off on standard microbiome objections.

## On Chris Henry (Argonne) — we need to decide this in the next 24–48 hours

There are two realistic ways to integrate Chris:

1. **Sub-award / soft award to Argonne.** We formally budget dollars to Argonne for Chris's time on KBase/ModelSEED triangulation of our top control-point calls. This gives us a committed deliverable and reads strong to reviewers, but the administrative overhead of setting up a sub-award this close to the deadline is significant: Argonne's pre-award team has to turn around a budget, SOW, institutional commitment letter, and a set of forms our side has to accept before submission.
2. **Letter of collaboration (your suggestion).** Chris writes a one-page letter saying he will help as a no-cost collaborator. Much lower overhead. This is usually enough for Phase I / seed-scale proposals, and is standard practice when a collaborator is providing in-kind expertise rather than billable effort.

Given we are 8 days from the April 28 deadline, I strongly lean option (2). I don't think a sub-award is realistic on this timeline, not because Chris wouldn't agree, but because Argonne's and Vanderbilt's pre-award offices likely need more runway than we have. Let's aim for the collaboration letter first, and put sub-award on the table only if Chris or his sponsor office specifically asks for it.

Right now the draft is written *assuming Chris is on board and there is at least a soft award*. We should trim both of those assumptions down once we know what's realistic.

## Two urgent things I need you to drive, ideally tomorrow

**(a) Get Chris Henry on the hook.** Even a one-line "yes, I'm in, I'll send a letter" counts for now. If he asks about a sub-award, we can scope that separately. I've already written him into the proposal text and into the triangulation step of Stage 3, so the easier path is him saying yes rather than us pulling that content back out.

**(b) Contact the VUMC pre-award office and the limited-submission coordinator.** DOE Genesis Mission has LOI-approved applicants and internal authorization requirements, and I don't actually know who at Vanderbilt coordinates that. We need to find out:

- Who authorizes submission of a DOE Genesis Mission application from Vanderbilt? (Typically an associate VP for research / OSP / sponsored-programs office — but I don't know who the right person is in your department.)
- Is another Vanderbilt team already submitting to this FOA? If so, is there a limited-submission competition we need to win internally, and what's that process?
- What is the internal timeline? Sponsored-programs offices usually need final materials 3–5 business days before the sponsor deadline.
- Who actually hits "submit" on grants.gov / the DOE portal — us or OSP?

I honestly don't know how this part works at VUMC. If you can figure out the right person / office tomorrow, that would be huge. The two central questions we need answers to are: (i) who can agree to let this go out, and (ii) who should submit, and how do we confirm no one else is already submitting to this FOA.

## Sections of the draft I specifically need your eyes on

- **Facilities & Other Resources (Appendix 4)** — I put in generic VUMC text. Please localize with your lab's compute, datasets, and the biostatistics / DBMI environment. This is sponsor-visible and reviewers skim it.
- **Equipment (Appendix 3)** — I added a request for a server purchase. Feel free to override with what's realistic for your setup or to scale back if it conflicts with existing infrastructure you already have.
- **Appendix 6 — Siyuan Ma Synergistic Activities (1 page)** — I only left boilerplate there. Please fill in with your grants, editorial roles, software, committee service, open-source releases, training record. Take a look at my Appendix 5 for the structure; it's six items covering research program, grants, open-source stewardship, editorial/review, national competitions, institutional affiliation.
- **The whole narrative, but especially the causal layer text** — I'm worried there's too much methods jargon up front for a DOE Biological & Environmental Research reviewer. Flag anything that reads like we're writing for a UAI/ICML audience, and please cut or simplify. My eyes are tired at this point.

## Length / trimming

Narrative body is currently 5 pages as required by the FOA. Assembled PDF (title page + 5-page narrative + biosketches + appendices + budget + references) is ~18 pages. Please start trimming and cutting wherever you see fluff, repetition, or overclaiming. I tried to stick to the FOA template/requirements/style, but another pass from you will help a lot.

## Timeline reminder

- **Sponsor deadline: Tuesday, April 28, 2026 — 8 days from today.**
- Internal (VUMC) deadline is almost certainly earlier, probably mid next week. We don't yet know what it is.
- Two blockers we need cleared tomorrow: Chris Henry commitment (option 1 vs 2), and the VUMC limited-submission / pre-award answer.

## My schedule tomorrow

- 8 am – 12 pm: meetings
- 1 pm – 4 pm: meetings
- After 4 pm I'll be deliberately blocking my calendar for this

I can respond to **text** during meetings — phone **612-986-6639**. I can partially respond to email during less-intense meetings. My calendar opens up significantly after tomorrow.

## Most urgent asks, in priority order

1. Confirm Chris Henry (partner) — today or tomorrow morning.
2. Identify the VUMC person for DOE Genesis Mission submission authorization — tomorrow morning.
3. Read the draft; start trimming; fill out Appendix 6 (your synergistic activities).
4. Localize Appendix 4 (Facilities) and Appendix 3 (Equipment) if you want to change anything.

## Repo

I'm pushing the source to a GitHub repo so we can both iterate on it (you can also pull it into Overleaf if that's easier):

https://github.com/aasiaeet/doe-grant

Send me your GitHub handle and I'll add you as a collaborator.

---

Thanks again for initiating this and trusting me with the drafting. I genuinely enjoyed the learning curve on this one. Eight days.

Best,
Amir

— Amir Asiaee
Co-PI, DOE Genesis Mission Phase I (DE-FOA-0003612, Focus Area 2-C)
Department of Biostatistics, VUMC
amir.asiaeetaheri@gmail.com — 612-986-6639
