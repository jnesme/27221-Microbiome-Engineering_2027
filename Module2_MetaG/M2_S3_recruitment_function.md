# Module 2 — Session 3: Read recruitment and functional annotation
### 27221 Microbiome Engineering — Genome-resolved metagenomics of a plant-root synthetic community (SynCom)

**How to use this document:** reference material — copy each command into your
terminal (via ThinLinc), run it, and read the output before moving on.
`>> YOUR DECISION <<` marks a judgment call.

---

## 0. The engineering question

The barley inoculum (HvSC) was put on barley (*Hordeum vulgare*, `Hv`) and on
the legume *Lotus japonicus* (`Lj`). On *Lotus*, some bacteria may enter root
nodules and fix nitrogen. Today you answer:

> **Which members of a barley-derived inoculum establish on *Lotus*, in which
> compartment, and which of them could fix nitrogen? Which would you put in a
> *Lotus* inoculant?**

You need two kinds of evidence:

1. **Where is each genome?** — by mapping reads from each sample to the
   genomes (*read recruitment*), and measuring coverage and detection.
2. **What can each genome do?** — by annotating its genes against reference
   function databases (KEGG, COG) and checking metabolic pathways.

Part A: you do read recruitment yourself, on a small scale. Part B: you use the
full-scale, precomputed version for all 56 samples, then add function.

---

## 1. Setup

```bash
conda activate anvio-9

# --- SESSION CONFIG: your instructor sets COURSE_DIR once ---
export COURSE_DIR=/path/to/shared/27221
export M3=$COURSE_DIR/module2/session3
export WORKDIR=~/module2_output/session3
export THREADS=4
mkdir -p $WORKDIR
cd $WORKDIR
```

```bash
ls -lh $M3/reads_500k/     # 500,000 read pairs from each of four HvSC samples
ls -lh $M3/mags/           # a handful of MAGs from last session, one FASTA per MAG
cat $M3/reads_500k/samples.tsv
```

**Question:** Which four samples are these (host, compartment)? What do you
expect to find in each?

---

## Part A — Read recruitment by hand

### A1. Build one reference from the MAGs

We map against all MAGs at once (*competitive mapping*): each read goes to the
genome it matches best, instead of being counted by every genome it resembles.

```bash
mkdir -p $WORKDIR/ref
# Concatenate the MAGs; anvi-script-reformat-fasta gives contigs simple names
# and writes a table saying which contig came from which MAG.
for f in $M3/mags/*.fa; do
  MAG=$(basename $f .fa)
  anvi-script-reformat-fasta $f -o $WORKDIR/ref/$MAG.fa --simplify-names --prefix $MAG \
    --report-file $WORKDIR/ref/$MAG.names.txt -l 1000
done
cat $WORKDIR/ref/*.fa > $WORKDIR/ref/MAGS.fa
grep -c ">" $WORKDIR/ref/MAGS.fa

# The MAG each contig belongs to (we'll need this as a "collection" later)
for f in $WORKDIR/ref/*.names.txt; do
  MAG=$(basename $f .names.txt)
  cut -f1 $f | awk -v m=$MAG '{print $1"\t"m}'
done > $WORKDIR/ref/contig2mag.tsv
head -3 $WORKDIR/ref/contig2mag.tsv
```

```bash
# A contigs database for the MAGs (gene calling + single-copy genes)
anvi-gen-contigs-database -f $WORKDIR/ref/MAGS.fa -o $WORKDIR/MAGS-contigs.db -n "Selected MAGs" -T $THREADS
anvi-run-hmms -c $WORKDIR/MAGS-contigs.db -T $THREADS
```

### A2. Map reads with Bowtie2

```bash
bowtie2-build --threads $THREADS $WORKDIR/ref/MAGS.fa $WORKDIR/ref/MAGS > /dev/null

mkdir -p $WORKDIR/mapping
for R1 in $M3/reads_500k/*_1.fastq.gz; do
  S=$(basename $R1 _1.fastq.gz)
  bowtie2 -x $WORKDIR/ref/MAGS -1 $R1 -2 ${R1%_1.fastq.gz}_2.fastq.gz \
    -p $THREADS --no-unal 2> $WORKDIR/mapping/$S.bowtie2.log \
    | samtools sort -@ 2 -o $WORKDIR/mapping/$S.bam -
  samtools index $WORKDIR/mapping/$S.bam
  echo "$S: $(tail -1 $WORKDIR/mapping/$S.bowtie2.log)"
done
```

**Question:** What fraction of reads mapped in each sample (the "overall
alignment rate")? Why is it far below 100 % — what are the other reads?
Which sample has the lowest rate, and why might that be (think host DNA and
community members not among these MAGs)?

### A3. Turn mappings into coverage and detection

```bash
mkdir -p $WORKDIR/profiles
for BAM in $WORKDIR/mapping/*.bam; do
  S=$(basename $BAM .bam)
  anvi-profile -c $WORKDIR/MAGS-contigs.db -i $BAM -S $S \
    -o $WORKDIR/profiles/$S -T $THREADS --skip-SNV-profiling
done

anvi-merge $WORKDIR/profiles/*/PROFILE.db -c $WORKDIR/MAGS-contigs.db -o $WORKDIR/MERGED

anvi-import-collection $WORKDIR/ref/contig2mag.tsv -c $WORKDIR/MAGS-contigs.db \
  -p $WORKDIR/MERGED/PROFILE.db -C MAGS --contigs-mode

anvi-summarize -c $WORKDIR/MAGS-contigs.db -p $WORKDIR/MERGED/PROFILE.db -C MAGS \
  -o $WORKDIR/SUMMARY_A
```

```bash
cd $WORKDIR/SUMMARY_A/bins_across_samples
cat mean_coverage.txt     # average depth of each MAG in each sample
cat detection.txt         # fraction of each MAG's bases covered by >= 1 read
cat abundance.txt         # MAG coverage relative to the sample's mean coverage
cd $WORKDIR
```

Two measures, two questions:
- **Coverage** (depth) says *how much* of a genome there is.
- **Detection** (breadth) says *whether the genome is really there*. A genome
  with coverage 0.5 but detection 0.05 is not present: a few reads from
  something else stuck to a conserved region. A common rule is to call a
  genome present when detection ≥ 0.25–0.5.

**`>> YOUR DECISION <<`** Choose a detection threshold for "present". Using
it, which MAGs are present in which of the four samples?

---

## Part B — The full picture, and function

### B1. Detection and abundance across all 56 samples

Your instructor ran exactly the steps of Part A for all 56 samples against the
whole co-assembly, and summarised the 35 consensus MAGs from last session.

```bash
ls $M3/SUMMARY_DASTOOL/bins_across_samples/
cp $M3/SUMMARY_DASTOOL/bins_across_samples/{detection,mean_coverage_Q2Q3,abundance}.txt $WORKDIR/
cp $M3/sample_overview.tsv $WORKDIR/
```

Plot it in R (we switch to the Module 1 environment for this, so the plot
looks like your Module 1 figures):

```bash
conda activate module1
Rscript $COURSE_DIR/module2/scripts/plot_detection_heatmap.R \
  $WORKDIR/detection.txt $WORKDIR/sample_overview.tsv $WORKDIR/detection_heatmap.png 0.5
conda activate anvio-9
```

Open `detection_heatmap.png` (file browser in ThinLinc).

**Questions:**
- Which MAGs are detected in the barley inoculum (`Input_HvSC`) **and** in
  *Lotus* nodules (`Lj_HvSC_NOD`)?
- Which MAGs are present in the inoculum but missing from all plant samples?
- Is the picture the same on barley (`Hv_HvSC_RZ`) and on *Lotus*
  (`Lj_HvSC_RZ`)?

### B2. What can they do? Functional annotation

Each gene in the co-assembly was annotated against **KEGG** (KOfam HMMs) and
**COG**. With KEGG annotations anvi'o can check, per MAG, how complete each
metabolic pathway ("module") is.

```bash
# Which annotation sources are in the contigs database?
anvi-db-info $M3/COASM56-contigs.db | grep -A10 "FUNCTIONAL ANNOTATION SOURCES"
```

```bash
# Metabolic module completeness for every consensus MAG (precomputed KOfams)
anvi-estimate-metabolism -c $M3/COASM56-contigs.db -p $M3/COASM56-PROFILE.db \
  -C DASTOOL_CONSENSUS --kegg-data-dir $COURSE_DIR/databases/kegg \
  -O $WORKDIR/metabolism
ls $WORKDIR/metabolism*
head -3 $WORKDIR/metabolism_modules.txt
```

```bash
# Nitrogen fixation (KEGG module M00175): completeness per MAG.
# A MAG that is not listed has none of the module's genes.
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; print "MAG\tmodule\tstepwise_completeness"; next}
  $h["kegg_module"]=="M00175"{print $h["bin_name"]"\t"$h["kegg_module"]"\t"$h["stepwise_module_completeness"]}' \
  $WORKDIR/metabolism_modules.txt
```

```bash
# Nodulation and nitrogenase genes by name, across the whole co-assembly
anvi-search-functions -c $M3/COASM56-contigs.db \
  --search-terms "nodA,nodB,nodC,nifH,nifD,nifK" --annotation-sources KOfam \
  --full-report $WORKDIR/nod_nif_hits.txt
cut -f1-6 $WORKDIR/nod_nif_hits.txt | head -30
```

**Questions:**
- Which MAGs have a complete (or nearly complete) nitrogen fixation module?
- Do you find *nod* genes? On which contigs, and in which MAGs (look up the
  contig names in `$M3/contig2bin_DASTOOL.tsv`)? If a *nod* hit sits on a
  contig that is **not** in any MAG, what could that mean? (Hint: symbiosis
  genes often sit on plasmids or genomic islands, which bin badly.)
- Compare with B1: are the N-fixing MAGs the ones that are found in nodules?

---

## 2. Produce your deliverable

**Choose ONE figure**, for example the detection heatmap with the MAGs you
would select marked, or a bar plot of one MAG's abundance across compartments.

**Write your interpretation (3–5 sentences):** which member(s) of the barley
inoculum would you put into a *Lotus* inoculant? Give the evidence for
*presence* (detection in nodules/rhizosphere, with your threshold) and for
*function* (nitrogen fixation, nodulation genes), and one reason why your
choice could be wrong (for example composite MAGs from last session, or
genes not binned).

---

## Wrap-up discussion

- Read recruitment to MAGs only sees genomes you managed to bin. What fraction
  of reads in each sample did not map? What would you do to find out who they
  belong to?
- Selten et al. mapped reads to the isolate genomes instead of MAGs. When is
  that better, and when is it impossible?
- **Bridge to Module 1:** the same samples were also sequenced with 16S
  amplicons. Which of today's conclusions could amplicons have given you, and
  which not?
