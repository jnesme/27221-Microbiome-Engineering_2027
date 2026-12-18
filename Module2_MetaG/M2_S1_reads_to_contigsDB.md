# Module 2 — Session 1: From raw reads to a contigs database
### 27221 Microbiome Engineering — Genome-resolved metagenomics of a plant-root synthetic community (SynCom)

**How to use this document:** this is a reference, not a live notebook — copy each
command into your terminal session (opened via ThinLinc), run it, and read the
output before moving on. Where a choice is marked `>> YOUR DECISION <<`, note
your reasoning; there's no single correct answer.

---

## 0. Context

A **synthetic community (SynCom)** is a defined, reconstituted set of cultured
microbial isolates inoculated onto a host — here, plant roots. Because the
identity of every member is known in advance, SynCom metagenomes are an
unusually good teaching system for genome-resolved metagenomics: you can check
whether what you *recover* computationally matches what was actually put in.

As a real-world illustration of why this matters for engineering: Carrión et
al. (2019, *Science*) showed that a two-strain SynCom (a *Flavobacterium* and
a *Chitinophaga* isolate) could reproduce the disease-suppressive effect of
the full sugar beet root microbiome against a fungal pathogen — and that
metagenome data was what pinned this protective function down to specific
genes in these two species. Genome-resolved metagenomics is what let them
move from "the community protects the plant" to "these two organisms, and
these specific genes, protect the plant."

Today's dataset is more complex than that (Selten et al., bioRxiv 2024,
PRJNA1131994). Three culture collections were isolated from the roots of
barley (HvSC, 364 strains), *Lotus* (LjSC) and *Arabidopsis* (AtSC), and put
back onto sterile plants of all three species. Each inoculum, and the
rhizosphere (`RZ`), endosphere (`ES`) and nodule (`NOD`) samples, were shotgun
sequenced. Today you assemble a sample of the **barley inoculum itself**
(`Input_HvSC_B4`), subsampled to 1 million read pairs so it finishes in class.

### Five terminal commands you need today

| Command | What it does |
|---|---|
| `cd DIR` / `ls -lh DIR` | go into a folder / list what's in it |
| `export NAME=value` then `$NAME` | store a value (a path, a sample name) and reuse it |
| `conda activate ENV` | switch on the course software |
| `for X in ...; do ...; done` | repeat a command for several files |
| `Ctrl+C` | stop the running command |

Copy one block at a time. If a block prints an error, stop and ask a TA before
running the next one: every step uses the previous step's output.

---

## 1. Setup

```bash
# Activate the shared conda environment (ask your instructor for the exact name if different)
conda activate anvio-9

# --- SESSION CONFIG: your instructor sets COURSE_DIR once ---
export COURSE_DIR=/path/to/shared/27221
export RAW_READS_DIR=$COURSE_DIR/module2/session1/raw_reads_subsampled   # small, live-processing subset
export SAMPLE=SRR29710019   # Input_HvSC_B4: the barley inoculum itself, no plant DNA, 1 M read pairs
export WORKDIR=~/module2_output/session1
export THREADS=4            # many students share one machine: never use more than this
mkdir -p $WORKDIR
cd $WORKDIR
```

```bash
# Sanity check: what do we have?
ls -lh $RAW_READS_DIR
```

**Question:** How many samples/read files do you have, and roughly how large
are they? (This subset has been deliberately subsampled down from the full
dataset so that assembly finishes within the session — the full dataset is
what you'll explore in Session 2, already pre-assembled.)

---

## 2. Quality control

```bash
mkdir -p $WORKDIR/qc
for R1 in $RAW_READS_DIR/*_R1.fastq.gz; do
  SAMPLE=$(basename $R1 _R1.fastq.gz)
  R2=$RAW_READS_DIR/${SAMPLE}_R2.fastq.gz
  fastp \
    -i $R1 -I $R2 \
    -o $WORKDIR/qc/${SAMPLE}_R1.trimmed.fastq.gz \
    -O $WORKDIR/qc/${SAMPLE}_R2.trimmed.fastq.gz \
    --json $WORKDIR/qc/${SAMPLE}.fastp.json \
    --html $WORKDIR/qc/${SAMPLE}.fastp.html \
    -w $THREADS
done
```

**Question:** Open one of the `.fastp.html` reports (via the ThinLinc file
browser or a local browser pointed at the shared filesystem). What fraction of
reads/bases were removed? Does anything look unusual (adapter content,
duplication level)?

---

## 3. Assembly

```bash
# Example for a single sample — repeat, or loop, for each sample in your subset
mkdir -p $WORKDIR/assembly   # megahit needs the parent dir to already exist
megahit \
  -1 $WORKDIR/qc/${SAMPLE}_R1.trimmed.fastq.gz \
  -2 $WORKDIR/qc/${SAMPLE}_R2.trimmed.fastq.gz \
  -o $WORKDIR/assembly/$SAMPLE \
  --min-contig-len 1000 \
  -t $THREADS
```

This takes 8–15 minutes. While it runs, look at the host-DNA table below.

```bash
# How much of each kind of sample was plant DNA? (from the instructor's host-depletion run)
head -1 $COURSE_DIR/module2/session1/depletion_summary.tsv
grep -E "Input|_RZ_|_NOD_|_ES_" $COURSE_DIR/module2/session1/depletion_summary.tsv | sort -t$'\t' -k6,6g | awk -F'\t' '{print $2"\t"$6"% plant\t"$7" pairs left"}' | head -60
```

**Question:** Which compartment (`Input`, `RZ`, `NOD`, `ES`) is mostly plant
DNA? An endosphere sample sequenced to 10 million pairs keeps how many
bacterial read pairs? Would you try to assemble it?

**`>> YOUR DECISION <<`** — `--min-contig-len` sets the shortest contig
megahit will report. We've suggested 1000 bp as a reasonable default for
genome-resolved metagenomics (very short contigs rarely bin well and mostly
add noise). Would you expect a much smaller value (e.g. 300) to help or hurt
downstream binning, and why?

```bash
# Basic assembly stats
seqkit stats $WORKDIR/assembly/$SAMPLE/final.contigs.fa
```

**Question:** How many contigs did you get, what's the N50, and what's the
longest contig? Compare notes with a classmate who assembled a different
sample — is assembly quality consistent across samples?

---

## 4. Build a contigs database

The **contigs database** is anvi'o's central data structure: it stores contig
sequences plus every piece of downstream annotation (genes, functions,
taxonomy, HMM hits) in one place.

```bash
# anvi'o requires simple contig deflines — reformat first
anvi-script-reformat-fasta \
  $WORKDIR/assembly/$SAMPLE/final.contigs.fa \
  -o $WORKDIR/assembly/$SAMPLE/contigs-fixed.fa \
  -l 1000 --simplify-names --report-file $WORKDIR/assembly/$SAMPLE/rename-report.txt

anvi-gen-contigs-database \
  -f $WORKDIR/assembly/$SAMPLE/contigs-fixed.fa \
  -o $WORKDIR/${SAMPLE}-CONTIGS.db \
  -n "SynCom sample $SAMPLE"
```

---

## 5. Annotate: single-copy core genes, and gene calls

```bash
# HMM search for bacterial/archaeal single-copy core genes — the backbone of
# later completion/redundancy estimates for any bins you recover
anvi-run-hmms -c $WORKDIR/${SAMPLE}-CONTIGS.db --num-threads $THREADS
```

```bash
# Who is in the inoculum? Match ribosomal proteins against the GTDB reference
anvi-run-scg-taxonomy -c $WORKDIR/${SAMPLE}-CONTIGS.db --num-threads $THREADS
anvi-estimate-scg-taxonomy -c $WORKDIR/${SAMPLE}-CONTIGS.db --metagenome-mode \
  -o $WORKDIR/${SAMPLE}-scg-taxonomy.txt
cat $WORKDIR/${SAMPLE}-scg-taxonomy.txt
```

```bash
# Optional, if time allows: functional annotation
anvi-run-ncbi-cogs -c $WORKDIR/${SAMPLE}-CONTIGS.db --num-threads $THREADS \
  --cog-data-dir $COURSE_DIR/databases/cogs
```

```bash
# Quick summary of what's in the contigs database so far
anvi-display-contigs-stats $WORKDIR/${SAMPLE}-CONTIGS.db --server-only -P 8080
```

`anvi-display-contigs-stats` starts a small local web server — open
`http://localhost:8080` in a browser tab inside your ThinLinc session, and
press `Ctrl+C` in the terminal when you're done. (Two students on the same
machine can't both use port 8080: if you get "port in use", try 8081, 8082...)

**Question:** The `Bacteria_71` set has 71 genes that almost every bacterial
genome carries once. How many hits did anvi'o find, and how many genomes does
it estimate are in your assembly? The barley inoculum contains **364
strains**. Why is the estimate so far off? Think about read depth per strain
(1 million read pairs shared by hundreds of genomes) and about what happens in
the assembly graph when 31 closely related *Mesorhizobium* strains differ by a
few percent of their sequence. Look at the N50 too: are these contigs long
enough to hold whole genes and operons?

---

## 6. A first look at binning (preview)

Everything so far has been about *one* sample, with no information about how
abundant each contig is *relative to the others* — and abundance across
samples is the main signal real binning uses to group contigs into genomes.
You don't have that yet; it's what the full, multi-sample profile in Session 2
provides.

But `anvi-interactive` doesn't strictly need coverage data to draw you a tree.
Without it, anvi'o falls back to clustering contigs by **tetranucleotide
frequency (TNF)** alone — the idea that different genomes tend to have
subtly different 4-mer usage biases, even before you know anything about
their abundance. It's a much weaker signal than coverage, but it's already
there in the sequence itself, so let's look at it.

```bash
# A "blank" profile: no read mapping/coverage, just enough structure for
# anvi-interactive to organize your contigs by TNF similarity
anvi-profile \
  -c $WORKDIR/${SAMPLE}-CONTIGS.db \
  --blank-profile \
  -S $SAMPLE \
  -o $WORKDIR/${SAMPLE}-PROFILE
```

```bash
anvi-interactive \
  -c $WORKDIR/${SAMPLE}-CONTIGS.db \
  -p $WORKDIR/${SAMPLE}-PROFILE/PROFILE.db \
  --title "SynCom $SAMPLE - TNF preview" \
  --server-only -P 8080
```

This opens the same interactive interface you'll use for real binning in
Session 2 — a browser tab (via ThinLinc) with your contigs arranged in a tree,
plus a right-click "create a new bin" workflow. Nothing you select here is
biologically meaningful yet (no coverage signal means no real evidence two
contigs belong to the same genome), but the *interface* is identical.

**Question:** Look at the tree. Do you see anything that looks like tight,
well-separated clusters, or is it mostly a diffuse spread? Given what TNF can
and can't tell you, is that what you'd expect? What specific piece of
information, once you have the full multi-sample profile in Session 2, will
let you upgrade "this looks vaguely clustered" into "this is very likely one
genome"?

---

## Wrap-up discussion

- You've now built one small contigs database from one (or a few) subsampled
  sample(s), and gotten your first (coverage-free) look at anvi'o's binning
  interface. In Session 2 you'll work with a full-scale, pre-built, merged
  profile spanning the whole SynCom experiment — too large to assemble live —
  and the same interface will actually mean something.
- What was the practical bottleneck today: read volume, assembly time, or
  something else? That's exactly why the full dataset is precomputed for next
  session.
- Keep your `${SAMPLE}-CONTIGS.db` and `${SAMPLE}-PROFILE/` — you'll compare
  what a small-scale, single sample (and its TNF-only tree) can tell you
  against the full, coverage-informed profile in Session 2.
- **Closing question, for next time:** this inoculum has ~360 strains, often
  several per species. What do you expect binning to do with them?

**Deliverable (short):** your assembly stats (contigs, N50, longest contig,
single-copy gene hits) and 3 sentences: is this assembly good enough to
recover genomes, and what limits it?
