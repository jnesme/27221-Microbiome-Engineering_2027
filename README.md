# Hands-On Modules: Metabarcoding & Metagenomics
### 27221 Microbiome Engineering — DTU, MSc Bioengineering

**Status (Dec 2026):** R intro + 5 hands-on sessions planned and notebooks
written; tested end to end in a sandbox on real (subsampled) data where
possible. Pangenomics is cut to an optional extra.

| Document | What it is |
|---|---|
| [`docs/session_plan.md`](docs/session_plan.md) | Session-by-session plan: lecture/hands-on blocks, learning goals, data, tools |
| [`docs/go_live_checklist.md`](docs/go_live_checklist.md) | Step-by-step list to bring the sessions live (infrastructure, envs, data, notebooks, materials, TAs) |
| [`docs/test_report.md`](docs/test_report.md) | What was run, what passed, what was fixed, what could not be tested |

---

## Overview

| Slot | Session | Notebook | System |
|---|---|---|---|
| Before S1 | R intro + first phyloseq object (4 h) | `Module0_R_intro/M0_R_intro_phyloseq.ipynb` | GlobalPatterns (ships with phyloseq) |
| 1 | Metabarcoding: reads → ASVs → taxonomy | `Module1_16S/M1_S1_reads_to_ASVs.ipynb` | 15 WWTPs, 16S V4 (PRJNA509305), MiDAS 4 |
| 2 | Diversity and multivariate statistics | `Module1_16S/M1_S2_ASVs_to_biology.ipynb` | same |
| 3 | Shotgun metagenomics and assembly | `Module2_MetaG/M2_S1_reads_to_contigsDB.ipynb` | Selten et al. SynCom (PRJNA1131994), barley inoculum HvSC |
| 4 | Binning contigs into MAGs | `Module2_MetaG/M2_S2_profile_to_MAGs.ipynb` | 56-sample co-assembly (COASM56), precomputed |
| 5 | Read recruitment and functional annotation | `Module2_MetaG/M2_S3_recruitment_function.ipynb` | COASM56 MAGs × HvSC on barley vs *Lotus* |
| Extra | Pangenomics (optional) | `Module3_PanG/M3_S1_pangenomics.ipynb` | HvSC *Mesorhizobium* isolates |

Student baseline: molecular microbiology + microbial genetics/physiology (per
course prerequisites), **no assumed programming experience**. Notebooks are
heavily scaffolded — pre-written code with reasoning-required blanks
(`>> YOUR DECISION <<`), not blank cells. Every session ends with one figure +
a short interpretation (counts toward exam eligibility).

### Environment decision (resolved)

DTU HPC (Gbar/DCC) has no Singularity/Apptainer module and no RStudio
Server/Desktop available — confirmed via `module avail` on the actual
cluster. RStudio Desktop cannot be installed by students themselves either
(no root access, and compute nodes may lack outbound internet). The working
setup for **both** R- and anvi'o-based modules is therefore:

- A **single, shared, pre-built conda environment** (not installed per
  student) staged on the shared filesystem, containing R + DADA2 + phyloseq +
  vegan + tidyverse + IRkernel + JupyterLab + cutadapt (primer removal, called
  from R via `system2()`) for Module 1, and a separate
  anvi'o 9 environment (plus megahit, fastp, Bowtie2, samtools) for Module 2.
  Tested environment files with the required pins are in `envs/`.
- Students activate the relevant environment and, for Module 1, open
  JupyterLab in a browser tab inside their ThinLinc session; for Module 2,
  work from a terminal and view anvi'o's interactive interface in a browser
  tab the same way.
- *(Still open: whether to request Apptainer support from DTU HPC as a
  longer-term improvement for a nicer RStudio experience in future runs of
  the course — not blocking for this iteration.)*

### Notebook execution model

- **Module 1**: `.ipynb` notebooks, run live in JupyterLab (R kernel) via
  ThinLinc — students execute cells directly, not copy-paste. (Originally
  scoped for RStudio/`.Rmd`; converted to Jupyter/IRkernel once RStudio was
  confirmed unavailable on the HPC — see Environment decision above.)
- **Module 2**: notebooks are structured reference documents (`.ipynb`
  with bash cells, plus matching `.md`) — students copy commands into a
  terminal session, since anvi'o is CLI-driven. The anvi'o interactive
  interface is viewed through a browser tab inside the ThinLinc session.


### Source files and notebooks

The `.ipynb` files are generated from a plain-text twin, so edit the twin and
rebuild:

- Module 0/1: edit the `.Rmd`, then `python3 tools/rmd2nb.py Module1_16S/M1_S1_reads_to_ASVs.Rmd`
- Module 2: edit the `.md`, then `python3 tools/md2nb.py Module2_MetaG/M2_S2_profile_to_MAGs.md`

### Staging scripts (instructor side)

| Script | Stages |
|---|---|
| `Module2_MetaG/stage_session1_demo.sh` | 1 M read pairs of Input_HvSC_B4 + host-DNA table, for Session 3 |
| `Module2_MetaG/stage_sessions2_3.sh` | COASM56 databases, overview view, per-bin databases, isolate lists, summaries, MAGs and reads for Sessions 4–5 |
| `Module2_MetaG/submit_*.sh`, `session2_prep/`, `coassembly56/` | the HPC jobs that built COASM56, host depletion and binning |

---

## Module 1 — Metabarcoding: Wastewater Treatment Plant Microbiomes

### Dataset
- **Source**: raw 16S rRNA V4 amplicon data from the **Global Water Microbiome Consortium** survey (NCBI SRA, BioProject **PRJNA509305**), the same raw dataset underlying the MiDAS 4 database (Dueholm et al. 2022, *Nat Commun*).
- **Curated subset**: instructor pre-selects ~12–20 samples spanning a few countries and/or process configurations (e.g. conventional activated sludge vs. other configurations), staged on the shared HPC filesystem ahead of class, together with a metadata table (country, plant type/process, and any available performance parameters).
- **Metadata**: sample metadata is in Supplementary Table 1 of Wu et al. 2019 (*Nat Microbiol*), freely downloadable. Real process/environmental variables confirmed available include Continent, Influent BOD, Sludge Age, mean annual air temperature, MLSS, DO, F/M ratio, and nutrient removal efficiencies — good candidate "engineering variables" for Session 2. *(You're finalizing the exact sample subset and column names directly from the file.)*
- **Reference taxonomy**: **MiDAS 4** (attribution: Aalborg University / Center for Microbial Communities), used at the DADA2 taxonomy-assignment step — gives genus/species-level resolution that generic universal databases don't achieve well for WWTP bacteria.
- **Why this dataset**: real, globally-sourced, well-documented, metadata-rich, and directly on-topic for a biotechnology/engineering audience — students can ask "does the community track with how the plant is run?" with real data.


Analysis caveat for students: one sample per plant, with continent, climate,
process and operation varying together — results are exploratory patterns,
not tested effects (said explicitly in the Session 2 notebook).

## Module 2 — Genome-Resolved Metagenomics: Plant-Root Synthetic Community

- **Dataset**: Selten et al. (bioRxiv [10.1101/2024.08.22.609090](https://www.biorxiv.org/content/10.1101/2024.08.22.609090), preprint), NCBI SRA **PRJNA1131994**. Three culture collections from barley (HvSC, 364 genomes), *Lotus* (LjSC, 152) and *Arabidopsis* (AtSC, 447) roots, reconstituted on all three hosts; inoculum, rhizosphere, endosphere and nodule samples. Isolate genomes are public (5 BioProjects, `session2_prep/isolate_genomes_combined.tsv`).
- **Storyline**: which members of a barley-derived inoculum establish on the legume *Lotus*, in which compartment, and which could fix nitrogen — i.e. what would go into a *Lotus* inoculant?
- **Why binning is hard here**: many conspecific strains (31 *Mesorhizobium*, 36 *Polaromonas* in HvSC) collapse into composite bins; Selten et al. mapped reads to isolate genomes instead. Session 4 makes this the teaching point (binner comparison in `session2_prep/binning/bin_comparison/SUMMARY.md`).
- **Host DNA**: endosphere samples are 75–94 % plant reads; rhizosphere and nodule 4–14 %; inocula ≈ 0 % (`coassembly56/depletion_summary.tsv`). Used in Session 3.
- **Bridge**: matched 16S amplicons (PRJNA1191388) — discussion question at the end of Session 5.
