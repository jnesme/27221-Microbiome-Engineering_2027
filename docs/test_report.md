# Test report — notebooks run end to end (2026-12-17)

## How it was tested

- **Where:** a cloud sandbox (4 CPU cores, 15 GB RAM), not the DTU HPC. No
  ThinLinc, no shared filesystem, no other users. Several commands were
  running at the same time, so the timings below are pessimistic for one
  student with 4 dedicated cores.
- **Software:** conda environments built in the sandbox, then repaired
  package by package as problems appeared; the fixes are the pins in
  `envs/module1.yml` and `envs/anvio-9.yml`, and both files were checked to
  solve to the same pinned versions (`--dry-run`). Versions (R 4.4.3, dada2 1.34.0, phyloseq 1.50.0, vegan 2.7-5;
  anvi'o 9 "eunice", MEGAHIT 1.2.9, Bowtie2 2.5.5, DIAMOND 2.1.10, CONCOCT
  1.1.0, MetaBAT2 2.12.1, DAS_Tool 1.1.7, fastANI 1.34).
- **Data:** real reads, downloaded from the NCBI SRA open-data mirror.
  - Module 1: all 15 WWTP runs of `M1_download_manifest.tsv`, full depth.
  - Module 2: SRR29710019 (Input_HvSC_B4), SRR29710021 (Input_HvSC_B2),
    SRR29710349 (Hv_HvSC_RZ_high_B1), SRR29710316 (Lj_HvSC_RZ_high_B1),
    SRR29710320 (Lj_HvSC_NOD_low_B1), subsampled with seqtk.
- **Method:** R notebooks were executed cell by cell with `nbclient` (the same
  engine as JupyterLab), with only `course_dir`/`output_dir` and the two
  truncation-length decisions filled in. The Module 2 copy-paste notebooks
  were turned into one bash script per notebook (every code cell, in order),
  with only the config lines changed and interactive servers replaced by
  anvi'o's `--dry-run` (which loads all data and stops before opening the
  browser).
- **The real COASM56 databases (56 samples, ~515 Mbp) are on the HPC and were
  not available.** Sessions 4–5 were tested on a stand-in built the same way:
  co-assembly of 2 × 500 k read pairs, all 5 samples mapped, profiled, merged,
  binned with CONCOCT + MetaBAT2 + DAS_Tool, then staged with
  `stage_sessions2_3.sh`.

## Results

| Notebook | Session | Result | Runtime |
|---|---|---|---|
| `Module0_R_intro/M0_R_intro_phyloseq.ipynb` | R intro | **Pass**, no errors (unchanged from the December draft) | 40 s |
| `Module1_16S/M1_S1_reads_to_ASVs.ipynb` (original) | 1 | Ran, after file renaming by hand | 19 min |
| `Module1_16S/M1_S1_reads_to_ASVs.ipynb` (this PR) | 1 | **Pass**, no errors. 15 samples, 6,739 ASVs after chimera removal, 72–85 % of reads kept per sample | 10 min |
| `Module1_16S/M1_S2_ASVs_to_biology.ipynb` (original) | 2 | **Fail**: default `grouping_variable = "process_type"` does not exist; alpha, ordination colours, bar plot and Wilcoxon all fail | — |
| `Module1_16S/M1_S2_ASVs_to_biology.ipynb` (this PR) | 2 | **Pass**, no errors | 1 min |
| `Module2_MetaG/M2_S1_reads_to_contigsDB.ipynb` (original paths, 1 M pairs SRR29710019) | 3 | Pass except COG annotation (no COG database) | 15 min |
| `Module2_MetaG/M2_S1_reads_to_contigsDB.ipynb` (this PR) | 3 | **Pass** (staged with the new `stage_session1_demo.sh`), except the optional COG step (no COG database here). Host-DNA table, SCG taxonomy (*Polaromonas*, Burkholderiaceae, Pseudomonadaceae) and `--dry-run` of both anvi'o servers OK | 12.5 min, of which MEGAHIT 10.5 |
| `Module2_MetaG/stage_sessions2_3.sh` | 4–5 prep | **Pass** on the stand-in (after 3 fixes, below) | 1.5 min |
| `Module2_MetaG/M2_S2_profile_to_MAGs.ipynb` (this PR) | 4 | **Pass** on the stand-in, except the SEMIBIN2 loop iteration (SemiBin2 not run on the stand-in; it exists in the real COASM56) | 30 s |
| `Module2_MetaG/M2_S3_recruitment_function.ipynb` (this PR) | 5 | Part A (MAG reference, Bowtie2, profile, merge, summary) and B1 (heatmap in R) **pass**. B2 (KEGG metabolism, *nod/nif* search) **not testable**: no KEGG data | 1 min (100 k pairs) |
| `Module3_PanG/M3_S1_pangenomics.ipynb` | extra | Not tested (optional, out of scope) | — |

Science sanity checks on the outputs:

- **Module 1, Session 2:** with the default `nitrification`, PERMANOVA
  R² = 0.08, p ≈ 0.2 (not significant), betadisper not significant; `envfit`
  shows annual temperature as the strongest variable (r² = 0.73, p = 0.001)
  and F/M ratio second (r² = 0.42, p = 0.04). That is a good teaching outcome
  — "your variable isn't the main driver, temperature is" — but **taxonomy was
  assigned with DADA2's 100-sequence test reference, not MiDAS 4**, so the
  genus-level results (and the *Nitrospira* test) still need checking with
  the real reference.
- **Module 2, Session 3 (assembly):** 1 M pairs of the barley inoculum give
  3,036 contigs ≥ 1 kb (5.4 Mbp, N50 1.8 kb, longest 15.7 kb), 90 Bacteria_71
  hits and an estimate of **1** genome, from an inoculum of 364 strains. SCG
  taxonomy finds Pseudomonadaceae and Burkholderiaceae. Fits the lesson ("why
  so few?"). The earlier sample (SRR29710017) gave 388 contigs and 9 hits.
- **Module 2, Session 4 (binning, stand-in):** even on 1 M pairs, the single
  DAS_Tool bin is a *Polaromonas* MAG with 95.8 % completion and **25 %
  redundancy** — a composite of conspecific strains, exactly the point the
  session makes (HvSC has 36 *Polaromonas* strains).
- **Mapping rates to the stand-in assembly** fall from 21 % (inoculum) to 6 %
  (barley rhizosphere), 2 % (*Lotus* rhizosphere) and 0.05 % (*Lotus* nodule,
  plant DNA not removed): a usable discussion point for Session 5 part A.

## What broke, and what was fixed

### Environment (would break any fresh build today)

1. **dada2 does not load with current TBB.** `library(dada2)` →
   `undefined symbol: _ZTIN3tbb4taskE`. Fixed by pinning `tbb=2020.2` and
   `r-rcppparallel<5.1.10` in `envs/module1.yml`.
2. **anvi'o SCG taxonomy fails with DIAMOND 2.2.** `anvi-run-scg-taxonomy` →
   "list index out of range" (anvi'o 9 reads DIAMOND's banner line as a hit).
   Fixed by pinning `diamond=2.1.10`. **Check the existing HPC env.**
3. **CONCOCT fails with setuptools ≥ 81** (`No module named 'pkg_resources'`).
   Instructor-side only. Fixed by pinning `setuptools<81` — added to
   `envs/anvio-9.yml`.
4. **anvi'o's MetaBAT2 driver fails** (`KeyError: 'MINI_...\n'`). Already worked
   around on the HPC by running MetaBAT2 directly
   (`submit_binning_metabat2_direct.sh`); same workaround used here.
5. **GenomeInfoDbData** (a dada2 dependency) downloads its data from
   bioconductor.org when installed. Build the env on a node with internet.

### Module 1 notebooks

- Session 1: placeholder paths replaced by one `course_dir`; file pattern now
  accepts `_1/_2` (SRA/ENA names) as well as `_R1/_R2`; explicit metadata
  check with `setdiff()` moved to right after loading; `multithread = TRUE`
  (all cores of a shared node) replaced by `n_threads <- 4`;
  `learnErrors(..., nbases = 2e7)` cuts error learning from 12.4 to 2.4 min
  with essentially the same result (6,739 vs 6,703 ASVs); overlap check on the
  truncation lengths; taxonomy moved to the end of Session 1 (saves
  `taxa.rds`) so Session 2 has time for statistics; read-tracking table saved.
- Session 2: rewritten for "diversity and multivariate statistics": default
  `nitrification`; group sizes printed before choosing; depth check and
  rarefaction; Shannon test (Wilcoxon or Kruskal–Wallis); PCoA and NMDS on
  Bray–Curtis, PCoA on Jaccard; PERMANOVA (`adonis2`), `betadisper`, `envfit`
  with arrows on the NMDS; genus test uses all genera (not only the top 15),
  `str_detect` for MiDAS names, explicit formula, and a clear error if the
  genus isn't found; explicit caveat that one-sample-per-plant results are
  exploratory.
- `.Rmd` and `.ipynb` had drifted apart (the Rmd lacked cutadapt). The `.Rmd`
  is now the source and the `.ipynb` is generated by `tools/rmd2nb.py`.

### Module 2 notebooks and scripts

- Session 3 (`M2_S1`): demo sample switched to SRR29710019 (HvSC inoculum,
  1 M pairs), as agreed in September; `stage_session1_demo.sh` now subsamples
  it; `THREADS=4` passed to fastp and MEGAHIT (MEGAHIT otherwise uses every
  core); host-DNA table exercise added while MEGAHIT runs; SCG taxonomy step
  added; COG step points to a shared COG directory; anvi'o servers use
  `--server-only -P` with a note on port clashes; terminal-basics table.
- Session 4 (`M2_S2`): rewritten around binning (old ANI-first version
  promised a ground truth that composite bins can't deliver). Uses
  `--read-only` on the shared databases (20 students opening one SQLite file
  for writing would lock it). Fixed during testing: completeness columns are
  `% completion` / `% redundancy`; fastANI writes `fastANI_ani.txt` with
  fractions, not percentages.
- Session 5 (`M2_S3`, new): fixed during testing: `anvi-search-functions -l`
  needs `--search-terms` in anvi'o 9 (replaced by `anvi-db-info`);
  `anvi-estimate-metabolism --matrix-format` only works in multi-genome mode
  (now default output + `awk` on `metabolism_modules.txt`);
  `anvi-search-functions` must not get `-p` (it means pan DB).
- `stage_sessions2_3.sh` (new): fixed during testing: a `[ ] && printf` inside a
  `while` loop killed the script under `set -e`; `bins_summary.txt` uses
  `percent_completion`; inoculum samples have no host/compartment in the
  metadata (now "none"/"Input").

## What could not be tested here, and why

| Not tested | Why | What to do |
|---|---|---|
| MiDAS 4 taxonomy | midasfieldguide.org not reachable from the sandbox; a 100-sequence stand-in was used | Time `assignTaxonomy` with MiDAS 4 on the HPC; check *Nitrospira* naming (checklist 3.4) |
| COG and KEGG annotation, `anvi-estimate-metabolism`, *nod/nif* search | NCBI FTP and the KEGG snapshot host not reachable | Run `anvi-setup-ncbi-cogs` / `anvi-setup-kegg-data` and KOfams on HPC, then run Session 5 B2 (checklist 2.4, 3.8, 3.10) |
| Sessions 4–5 on the real COASM56 (56 samples, 35 DAS_Tool bins, SemiBin2 collection) | Databases live on the HPC | Run `stage_sessions2_3.sh` there; TA dress rehearsal (checklist 3.9, 4.3) |
| ANI against real isolate genomes | NCBI/ENA genome downloads not reachable; two stand-in "isolates" (bins renamed) were used to test the commands | Isolate contigs DBs already built by `stage_isolate_genomes.py` on the HPC |
| anvi'o interactive interfaces in a browser | No display; tested with `--dry-run`, which loads the data but opens nothing | Check in ThinLinc, incl. 20 students on different ports (checklist 1.5) |
| ThinLinc, JupyterLab in a browser, shared-folder permissions, 20 concurrent users | Not available in a sandbox | Checklist phase 1 and 4.3 |
| Run time with the full Session 5 part A (8 real MAGs × 500 k pairs) | Stand-in had 2 small MAGs and 100 k pairs (1 min) | Expect ~15–20 min (contigs DB of ~40 Mbp is the slow part); precompute `MAGS-contigs.db` if it's too slow |
| Pangenomics extra | Optional, outside this request | — |
