# Session plan — metabarcoding and metagenomics hands-on (5 × 4 h)

27221 Microbiome Engineering, DTU, spring F4A (Tuesdays 13:00–17:00).
Audience: MSc Bioengineering, molecular microbiology background, little or no
coding. Every session mixes lecture and hands-on and ends with a short written
deliverable (one figure + 3–5 sentences), which counts toward the "problem sets
and data analysis" requirement for exam eligibility.

This plan builds on the decisions already taken:

- Module 1 stays on the global WWTP 16S dataset (PRJNA509305, 15 plants).
- Module 2 stays on Selten et al. (PRJNA1131994), focused on the barley-derived
  HvSC inoculum. The pangenomics module is cut and kept only as an optional
  extra.
- The standalone 4 h R intro (`Module0_R_intro/`) runs **before** Session 1. It
  is not one of the five sessions below.
- Module 2 now has three sessions instead of two. The old Session 2 tried to
  fit binning, ANI ground truth, taxonomy, read recruitment and the 16S bridge
  into 2 h. It is split into "binning into MAGs" (Session 4) and "read
  recruitment and functional annotation" (Session 5).

## Overview

| # | Session | Lecture | Hands-on | Data | Notebook |
|---|---|---|---|---|---|
| 1 | Metabarcoding: reads → ASVs → taxonomy | 60 min | 125 min | 15 WWTP 16S V4 samples, MiDAS 4 | `Module1_16S/M1_S1_reads_to_ASVs.ipynb` |
| 2 | Diversity and multivariate statistics | 50 min | 120 min | Session 1 output + plant metadata | `Module1_16S/M1_S2_ASVs_to_biology.ipynb` |
| 3 | Shotgun metagenomics and assembly | 60 min | 120 min | 1 M read pairs of Input_HvSC_B4 | `Module2_MetaG/M2_S1_reads_to_contigsDB.ipynb` |
| 4 | Binning contigs into MAGs | 45 min | 135 min | Precomputed 56-sample co-assembly (COASM56) | `Module2_MetaG/M2_S2_profile_to_MAGs.ipynb` |
| 5 | Read recruitment and functional annotation | 45 min | 135 min | COASM56 MAGs + HvSC samples by host/compartment | `Module2_MetaG/M2_S3_recruitment_function.ipynb` |

The storyline across Module 2 is one engineering question: **a culture
collection isolated from barley roots (HvSC) is put on barley and on the legume
*Lotus*. Which members establish, in which compartment, and what does that mean
for designing a legume inoculant?** Session 3 assembles the inoculum, Session 4
recovers genomes from it, Session 5 asks where those genomes end up and what
they can do.

---

## Session 1 — Metabarcoding: from reads to an ASV table

**Learning goals.** By the end, students can:
explain why a marker gene is amplified and what primers and region choice
cost; explain why DADA2 infers ASVs from an error model instead of clustering
OTUs; choose truncation lengths from quality plots and justify them; read a
read-tracking table and spot the step where a sample fails; assign taxonomy
against an ecosystem-specific reference.

| Time | Block | Content |
|---|---|---|
| 13:00–13:15 | Start | Log in (ThinLinc → JupyterLab), open the notebook, run the setup cell. TAs fix whoever is stuck. |
| 13:15–14:15 | **Lecture 1** | 16S rRNA as a marker; V4 and 515F/806R; PCR and copy-number bias; Illumina error profiles; OTUs vs ASVs; DADA2's error model; chimeras; reference databases and why MiDAS 4 for activated sludge. Introduce the dataset (Global Water Microbiome Consortium, Wu et al. 2019). |
| 14:15–14:25 | Break | |
| 14:25–16:20 | **Hands-on** | Notebook sections 0–9: input check → primer removal (pre-run, explained) → quality profiles → **decision: truncation lengths** → filter → error model → denoise → merge → sequence table → chimeras → read tracking → taxonomy with MiDAS 4 (starts running at ~16:00 and finishes during wrap-up). |
| 16:20–16:50 | Discussion | Compare truncation choices across the room: did different choices change ASV counts? Which step loses most reads, and why? |
| 16:50–17:00 | Wrap-up | Save `seqtab_nochim.rds` and `taxa.rds`. Preview Session 2. |

**Tools.** R, dada2, cutadapt (pre-run), JupyterLab + IRkernel.
**Deliverable.** The read-tracking table with 2–3 sentences: which sample would
you drop or flag, and why.

**Measured runtime (4 cores):** see `docs/test_report.md`. On 15 samples ×
~50 k pairs the whole DADA2 part finishes inside the hands-on block.

---

## Session 2 — Diversity and multivariate statistics

**Learning goals.** Students can: compute and compare alpha diversity and say
why sequencing depth matters; choose a distance (Bray–Curtis vs Jaccard) and
explain what it measures; read a PCoA/NMDS plot; test a grouping with
PERMANOVA and check the dispersion assumption; relate a continuous engineering
variable to community composition; state why a single-sample-per-plant survey
gives exploratory patterns, not tested effects.

| Time | Block | Content |
|---|---|---|
| 13:00–13:50 | **Lecture 2** | Alpha diversity (richness, Shannon, rarefaction and depth); beta diversity (Bray–Curtis, Jaccard, UniFrac idea); ordination (PCoA vs NMDS, stress); PERMANOVA and its dispersion assumption (betadisper); fitting environmental vectors (envfit); compositional data and why differential-abundance claims need care; confounding in observational surveys. |
| 13:50–14:00 | Break | |
| 14:00–16:00 | **Hands-on** | phyloseq object → depth check → alpha diversity vs **nitrification (default)** → PCoA and NMDS on Bray–Curtis → PERMANOVA + betadisper → envfit of SRT, temperature, F/M, DO → top-genera bar plot → nitrifier check (*Nitrospira*, *Nitrosomonas*) with Wilcoxon. Students who finish early repeat with another variable. |
| 16:00–16:40 | Deliverable | One figure + 3–5 sentences: what changes with the chosen engineering variable and what an operator could do with it. |
| 16:40–17:00 | Share-out | 3–4 figures on screen. |

**Tools.** phyloseq, vegan, ggplot2.
**Deliverable.** Module 1 figure + interpretation (counts for eligibility).

---

## Session 3 — Shotgun metagenomics and assembly

**Learning goals.** Students can: say what shotgun sequencing gives that
amplicons don't; explain host-DNA contamination and its effect on depth;
describe de Bruijn graph assembly and why strain variation fragments it; run
QC → assembly → contigs database; read N50, contig counts and single-copy-gene
counts and judge an assembly.

| Time | Block | Content |
|---|---|---|
| 13:00–13:15 | Terminal basics | `cd`, `ls`, variables (`$WORKDIR`), `conda activate`, running a loop. Short handout. |
| 13:15–14:15 | **Lecture 3** | Shotgun vs amplicon; library prep and depth; host DNA (Selten data: endosphere 75–94 % plant reads, rhizosphere and nodule 4–14 %, inoculum ≈ 0 %); QC; k-mers and de Bruijn graphs; MEGAHIT; assembly metrics; why ~30 conspecific *Mesorhizobium* strains in HvSC will collapse. Framing: Carrión et al. 2019 and the Selten et al. design (HvSC/LjSC/AtSC on three hosts). |
| 14:15–14:25 | Break | |
| 14:25–16:15 | **Hands-on** | Notebook sections 1–6 on 1 M pairs of Input_HvSC_B4: fastp → MEGAHIT → seqkit stats → contigs database → single-copy-gene HMMs → SCG taxonomy of the assembly ("who is in the inoculum?") → contig stats → TNF-only preview. |
| 16:15–16:45 | Discussion | Host-DNA table: which samples could you assemble, which not? How many genomes does the HMM count suggest vs ~364 strains added? |
| 16:45–17:00 | Wrap-up | Closing question: "This inoculum has ~360 strains, several per species. What will binning do?" |

**Tools.** fastp, MEGAHIT, seqkit, anvi'o 9.
**Deliverable.** Assembly stats + 3 sentences: is this assembly good enough to
recover genomes, and what limits it?

---

## Session 4 — Binning contigs into MAGs

**Learning goals.** Students can: explain how coverage across samples and
tetranucleotide frequency are combined to bin contigs; compare binners
(CONCOCT, MetaBAT2, SemiBin2) and a consensus (DAS_Tool) and say what each
trades off; judge a MAG by completion and redundancy (MIMAG thresholds);
explain why closely related strains give composite bins.

| Time | Block | Content |
|---|---|---|
| 13:00–13:45 | **Lecture 4** | Read mapping produces coverage; coverage covariance + TNF; binning algorithms; consensus binning; single-copy genes → completion/redundancy; MIMAG medium/high quality; strain heterogeneity and composite bins; why Selten et al. mapped to isolate genomes instead. |
| 13:45–13:55 | Break | |
| 13:55–16:10 | **Hands-on** | Notebook on the precomputed COASM56 (56 samples): explore the profile → list the four collections → completion/redundancy per collection → compare binners (bin size distributions) → pick one DAS_Tool bin and inspect/refine it in `anvi-refine` → summarize → SCG taxonomy of the bins → (optional) ANI of one bin against HvSC isolates of the same genus, to see a composite bin. |
| 16:10–16:45 | Deliverable | Figure (e.g. completion vs redundancy per bin, coloured by binner) + 3–5 sentences: how many usable MAGs, and what was lost. |
| 16:45–17:00 | Share-out | |

**Tools.** anvi'o 9 (`anvi-interactive`, `anvi-refine`, `anvi-estimate-genome-completeness`, `anvi-summarize`, `anvi-estimate-scg-taxonomy`).
**Deliverable.** MAG quality figure + interpretation.

---

## Session 5 — Read recruitment and functional annotation

**Learning goals.** Students can: map reads to genomes and turn the result into
coverage, detection and relative abundance; explain why detection (breadth)
matters as much as depth; annotate genes against COG/KEGG and estimate
metabolic module completeness; connect "who is where" and "who can do what"
to an inoculant-design decision.

| Time | Block | Content |
|---|---|---|
| 13:00–13:45 | **Lecture 5** | Read recruitment: Bowtie2, competitive mapping, MAPQ, coverage vs detection, normalisation (reads per genome per million reads); functional annotation: gene calling, COG, KEGG KOfams, module completeness; targeted genes for symbiosis (*nifHDK*, *nodABC*). |
| 13:45–13:55 | Break | |
| 13:55–14:45 | **Hands-on A (live)** | Map 500 k read pairs from each of four HvSC samples (Input, barley rhizosphere, *Lotus* rhizosphere, *Lotus* nodule) to a small set of MAGs with Bowtie2 → `anvi-profile` → `anvi-merge` → per-MAG coverage and detection table. |
| 14:45–15:45 | **Hands-on B (precomputed)** | Per-MAG detection and relative abundance across all 56 samples from the full COASM56 profile → heatmap in R → which MAGs are enriched in *Lotus* nodules vs barley rhizosphere? → KEGG module completeness for those MAGs (precomputed `anvi-run-kegg-kofams`) → look for nitrogen fixation (M00175) and *nod* genes. |
| 15:45–16:30 | Deliverable | Figure (detection heatmap or abundance by compartment) + 3–5 sentences: which member(s) would you put in a *Lotus* inoculant, and what evidence supports it? |
| 16:30–17:00 | Share-out + module wrap-up | Bridge back to Module 1: what would 16S amplicons on the same samples have shown? |

**Tools.** Bowtie2, samtools, anvi'o 9 (`anvi-profile`, `anvi-merge`, `anvi-summarize`, `anvi-estimate-metabolism`), R/ggplot2.
**Deliverable.** Module 2 figure + interpretation.

---

## Optional extra (not scheduled)

*Mesorhizobium* pangenome of the 31 HvSC isolates (`Module3_PanG/`), for the most
interested students. Only worth building if the *nod/nif* check splits the
strains (see handoff note).
