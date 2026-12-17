# Go-live checklist — 5 hands-on sessions + R intro

Ordered so that each step only depends on the ones above it. "Owner" is a
suggestion: **I** = instructor (Joseph), **TA** = teaching assistant.
Time estimates are working time, not waiting time for jobs.

Everything marked **[tested]** was run in a sandbox on 2026-12-17; see
`docs/test_report.md` for what that does and doesn't cover.

---

## Phase 1 — Infrastructure (start now; DTU HPC support may take days)

- [ ] **1.1 Shared course folder.** Create one folder on the shared filesystem,
  e.g. `/work3/<project>/27221`, with sub-folders `envs/`, `databases/`,
  `module1/`, `module2/`. This path becomes `course_dir` / `COURSE_DIR` in every
  notebook (one line each). Owner: I. 15 min.
- [ ] **1.2 Permissions.** Students need read + traverse on every parent
  directory, not just the course folder. Check with
  `namei -l /work3/<project>/27221/envs/module1/bin/R`. If `/work3/<project>` is
  a group directory, ask HPC support (support@cc.dtu.dk) to add `o+x` or to put
  the course in a group students belong to. Mention you're setting up a shared
  read-only Miniforge install for teaching. Owner: I. 30 min + support time.
- [ ] **1.3 Student accounts and ThinLinc.** Confirm every enrolled student
  (and TA) has a DTU HPC account and can open a ThinLinc session. Get the
  enrolment list early; late registrations are the usual Week-1 problem.
  Owner: I. 
- [ ] **1.4 Compute per student.** DADA2 and MEGAHIT are set to 4 threads per
  student. 20 students × 4 threads = 80 cores at the same time. Ask HPC support
  whether ThinLinc login nodes can take that, or whether students should start
  an interactive job (`linuxsh` / `bsub -Is`) for the hands-on. **This is the
  biggest unknown for Sessions 1 and 3.** Owner: I.
- [ ] **1.5 Browser → localhost inside ThinLinc.** anvi'o serves its interface on
  `localhost:8080`. Check that Firefox inside ThinLinc reaches it when anvi'o
  runs (a) on the login node and (b) on a compute node (then it needs
  `--ip-address 0.0.0.0` and the node name in the URL). Owner: I. 20 min.

## Phase 2 — Software environments

- [ ] **2.1 Miniforge base.** One shared Miniforge3 under `$COURSE_DIR/miniforge3`
  (not Anaconda; DTU licensing). Owner: I. 15 min.
- [ ] **2.2 Module 1 env** from `envs/module1.yml` **[tested]**. Build on a node
  with internet (Bioconductor data package download). The `tbb=2020.2` pin is
  required: without it `library(dada2)` fails. Register the Jupyter kernel
  system-wide (command in the yml header). Owner: I. 30 min.
- [ ] **2.3 anvi'o 9 env** from `envs/anvio-9.yml` **[tested]**. The
  `diamond=2.1.10` pin is required: with DIAMOND 2.2 `anvi-run-scg-taxonomy`
  fails. **Check your existing `anvio-9` env on the HPC:** run
  `diamond --version`; if it's 2.2.x, downgrade before class. Owner: I. 30 min.
- [ ] **2.4 Databases** into `$COURSE_DIR/databases/`:
  `anvi-setup-scg-taxonomy` (offline, done by the yml steps),
  `anvi-setup-ncbi-cogs --cog-data-dir $COURSE_DIR/databases/cogs`,
  `anvi-setup-kegg-data --kegg-data-dir $COURSE_DIR/databases/kegg`.
  The last two need internet (NCBI FTP, KEGG snapshot) — **not tested**.
  Owner: I. 1 h + download time.
- [ ] **2.5 Test as somebody else.** A TA logs in with their own account and runs
  `conda activate $COURSE_DIR/envs/module1 && R -e 'library(dada2); library(phyloseq)'`
  and `conda activate $COURSE_DIR/envs/anvio-9 && anvi-self-test --suite mini`.
  Owner: TA. 30 min.

## Phase 3 — Data staging

### Module 0 (R intro)
- [ ] **3.1** Nothing to stage: GlobalPatterns ships with phyloseq **[tested]**.

### Module 1 (Sessions 1–2)
- [ ] **3.2 Reads.** Copy the 15 runs (`M1_download_manifest.tsv`) to
  `$COURSE_DIR/module1/raw_reads/`. The notebook now accepts both `_1/_2` and
  `_R1/_R2` file names **[tested]**. Owner: I. 10 min.
- [ ] **3.3 Metadata.** Copy `Module1_16S/M1_sample_metadata.csv` to
  `$COURSE_DIR/module1/sample_metadata.csv`. Owner: I. 2 min.
- [ ] **3.4 MiDAS 4.** Put the DADA2-formatted MiDAS 4 file at
  `$COURSE_DIR/module1/reference/MiDAS4.fasta.gz` (or change `midas_ref_path`).
  Check the genus names in it: the notebook matches *Nitrospira* with
  `str_detect`, so a `g__` prefix is fine. **Not tested with the real MiDAS file**
  (download host blocked in the sandbox); time one `assignTaxonomy` run on the
  HPC — if it takes > 10 min with 4 threads, precompute `taxa.rds` and drop it in
  students' output folders. Owner: I. 30 min.

### Module 2 (Sessions 3–5)
- [ ] **3.5 Session 3 (assembly) reads + host-DNA table.** Run
  `COURSE_DIR=... bash Module2_MetaG/stage_session1_demo.sh` (now subsamples
  1 M pairs of `SRR29710019`, Input_HvSC_B4, and copies
  `coassembly56/depletion_summary.tsv`). **[tested]**: assembly to contigs DB in
  15 min on 4 contended cores, 3,036 contigs, N50 1.8 kb, 90 Bacteria_71 hits.
  Owner: I. 10 min.
- [ ] **3.6** *(merged into 3.5)*
- [ ] **3.7 Completion/redundancy of the four collections.** Re-run
  `anvi-estimate-genome-completeness` on COASM56 now that the env is fixed
  (it was the known gap in `bin_comparison/SUMMARY.md`), and check how many
  DAS_Tool bins pass MIMAG medium quality. If very few, adjust Session 4's
  framing before class. Owner: I. 30 min.
- [ ] **3.8 KOfam annotation** of the COASM56 contigs database
  (`anvi-run-kegg-kofams`, needs 2.4). It was switched off in
  `config_coasm56.json`. Session 5 part B2 needs it. Run it on the original DB
  **before** 3.9 copies it. Owner: I. Job: several hours.
- [ ] **3.9 Run `Module2_MetaG/stage_sessions2_3.sh`** with
  `COURSE_DIR=... KEGG_DIR=$COURSE_DIR/databases/kegg`. It copies the databases,
  builds the sample overview, the ≥ 5 kb overview view, one small database per
  consensus bin (`anvi-split`), per-genus isolate genome lists, the consensus
  summary, the MAG FASTAs and subsampled reads for Session 5 part A, and makes
  everything read-only. **[tested]** on a 5-sample mini co-assembly.
  Owner: I. Job: a few hours.
- [ ] **3.10 Check the *nod/nif* hypothesis** (from the September handoff) on
  the KOfam-annotated COASM56: are *nifHDK* / *nodABC* in any DAS_Tool bin, and
  is that bin detected in *Lotus* nodules? Session 5's deliverable depends on
  there being an answer. If symbiosis genes are unbinned (plasmid/island), keep
  that as the teaching point (the notebook already asks about it). Owner: I. 1 h.

## Phase 4 — Notebooks (this PR)

- [ ] **4.1 Review and merge this PR.** It rewrites Module 1 Session 2
  (PERMANOVA, betadisper, envfit), fixes Module 1 Session 1, updates Module 2
  Session 1 to the HvSC inoculum, rewrites Module 2 Session 2 around binning
  and adds Module 2 Session 3 (read recruitment + function). Owner: I. 1–2 h.
- [ ] **4.2 Set `course_dir` / `COURSE_DIR`** in the 7 notebooks (one line each).
  Edit the `.Rmd`/`.md` and rebuild the `.ipynb` with `tools/rmd2nb.py` /
  `tools/md2nb.py`, or edit both. Owner: I. 15 min.
- [ ] **4.3 Full dress rehearsal on the HPC**: a TA runs every notebook top to
  bottom from a student account, in the order of the sessions, timing each
  block. Fix what breaks, especially the Module 2 Sessions 2–3 commands that
  could not be tested here with the real COASM56 data (see test report).
  Owner: TA. 1 day.
- [ ] **4.4 Answer key.** Keep an executed copy of each notebook (with the TA's
  decisions and outputs) for TAs only. Owner: TA. Comes out of 4.3.

## Phase 5 — Teaching materials

- [ ] **5.1 Five lectures** (45–60 min each; outlines are in
  `docs/session_plan.md`). Reuse: Session 4's binner comparison table
  (`bin_comparison/SUMMARY.md`) as a slide; the host-DNA table; Carrión et al.
  2019 for framing. Owner: I. ~1 day each.
- [ ] **5.2 Login handout** (1 page): ThinLinc login, open a terminal,
  `source $COURSE_DIR/miniforge3/bin/activate`, `conda activate ...`,
  `jupyter lab`, where the notebooks are. Needed for the R intro session.
  Owner: I/TA. 1 h.
- [ ] **5.3 Terminal basics** sheet for Session 3 (the notebook has a 5-command
  table; a printed sheet helps). Owner: TA. 30 min.
- [ ] **5.4 Copying notebooks to students.** Decide how each student gets their
  own copy (e.g. a one-line `cp -r $COURSE_DIR/notebooks ~/27221` on the login
  handout). Students must never edit the shared copy. Owner: I.
- [ ] **5.5 Deliverable submission.** Pick the channel (DTU Learn assignment per
  module is simplest), with the deadline and what counts for exam eligibility.
  Owner: I. 30 min.
- [ ] **5.6 Readings.** One paper per module for the discussion part of the
  course (e.g. Dueholm et al. 2022 for MiDAS; Selten et al. 2024 preprint for
  Module 2 — flag that it is not peer reviewed). Owner: I.

## Phase 6 — TA preparation

- [ ] **6.1 TA briefing** (1 h, the week before Session 1): the storyline, the
  decision points and good/bad answers, known slow steps (DADA2 `learnErrors`,
  MEGAHIT ~10 min), port clashes for anvi'o (`-P 8081`, `8082`...), and the
  "TNF tree looks like a blob — that's expected" note for Session 3.
- [ ] **6.2 Failure playbook** (half page): no metadata match → check file
  names; `library(dada2)` fails → env not activated / wrong kernel; anvi'o "port
  in use" → change `-P`; "database is locked" → student opened a shared DB
  without `--read-only`; disk quota exceeded in `$HOME` → clean
  `~/module2_output/session1/assembly/*/intermediate_contigs`.
- [ ] **6.3 Fallback outputs.** Pre-computed outputs of each live step
  (`seqtab_nochim.rds`, `taxa.rds`, the Session 3 contigs DB) in
  `$COURSE_DIR/fallback/`, so a student whose run fails can continue.

## Phase 7 — The week before and the day of

- [ ] **7.1** Re-run the R intro and Module 1 Session 1 setup cells from a
  student account (catches permission or env changes by HPC maintenance).
- [ ] **7.2** On the day: TAs in the room 15 min early; first 15 min of every
  session reserved for logins.
- [ ] **7.3** After each session: note what overran, and adjust the next one.
