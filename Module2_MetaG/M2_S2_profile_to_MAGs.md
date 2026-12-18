# Module 2 — Session 2: Binning contigs into genomes (MAGs)
### 27221 Microbiome Engineering — Genome-resolved metagenomics of a plant-root synthetic community (SynCom)

**How to use this document:** reference material — copy each command into your
terminal (via ThinLinc), run it, and read the output before moving on. anvi'o's
interactive views open in a browser tab inside the same ThinLinc session.
`>> YOUR DECISION <<` marks a judgment call.

---

## 0. What's different today

Last session you assembled one small sample. Its contigs had no information
about *how abundant* they are across samples, so the tetranucleotide-only tree
was a blur.

Today you work with a **precomputed co-assembly of 56 samples** from the same
experiment (inocula, rhizosphere, endosphere and nodule samples of barley,
*Lotus* and *Arabidopsis*). Reads from every sample were mapped back onto the
contigs, so each contig now has a **coverage profile across 56 samples**.
Contigs from the same genome rise and fall together across samples. That,
plus sequence composition, is what binning uses to group contigs into
**metagenome-assembled genomes (MAGs)**.

Your instructor already ran three binning programs and a consensus on this
assembly. Today you will judge their output the way you'd judge any MAG:
completion, redundancy, size, and whether it makes biological sense.

**The question to keep in mind:** the barley inoculum alone (HvSC) contains
364 strains from 64 genera, including 31 *Mesorhizobium* and 36 *Polaromonas*
strains. How many genomes can binning possibly recover from that?

**Shared databases are read-only.** Everybody opens the same files at the same
time, so always add `--read-only` to `anvi-interactive` and `anvi-refine` on
the shared databases, and write your own outputs to `$WORKDIR`.

---

## 1. Setup

```bash
conda activate anvio-9

# --- SESSION CONFIG: your instructor sets COURSE_DIR once ---
export COURSE_DIR=/path/to/shared/27221
export M2=$COURSE_DIR/module2/session2
export CONTIGS_DB=$M2/COASM56-contigs.db
export PROFILE_DB=$M2/COASM56-PROFILE.db          # merged, 56 samples, read-only
export WORKDIR=~/module2_output/session2
export THREADS=4
mkdir -p $WORKDIR
cd $WORKDIR
```

```bash
# Sanity check: what is in the two databases?
anvi-db-info $CONTIGS_DB | head -40
anvi-db-info $PROFILE_DB | head -40
```

**Question:** How many contigs, genes and samples does the merged profile
cover? Compare with your single-sample database from Session 1.

---

## 2. Read recruitment gives you coverage

Every one of the 56 samples was mapped against the co-assembly with Bowtie2,
and `anvi-profile` recorded, for every contig and sample, the **mean coverage**
(how many reads cover each base, on average) and the **detection** (what
fraction of the contig's bases are covered by at least one read). You'll do
this mapping yourself, on a small scale, in Session 3. Today we use it.

```bash
# The samples in the merged profile, and how many reads each mapped
cat $M2/sample_overview.tsv
```

**Question:** Which samples have the fewest mapped reads? Look at the
compartment column: which compartment loses most reads to plant DNA (you saw
this in Session 1's host-DNA table)?

---

## 3. A first look: composition + coverage

The full assembly has ~160,000 splits — too many to draw for 20 people at
once. Your instructor made a reduced view of all contigs ≥ 5 kb, clustered by
tetranucleotide frequency **and** coverage across the 56 samples, with the
consensus bins as an extra layer. It opens in "manual mode", so each of you
gets a private copy.

```bash
cp -r $M2/overview_ge5kb $WORKDIR/
anvi-interactive --manual-mode \
  -d $WORKDIR/overview_ge5kb/view_data.tsv \
  -t $WORKDIR/overview_ge5kb/tree.newick \
  -A $WORKDIR/overview_ge5kb/additional_layers.tsv \
  -p $WORKDIR/overview_ge5kb/manual-profile.db \
  --title "COASM56, contigs >= 5 kb" \
  --server-only -P 8080
```

Open `http://localhost:8080` in the browser inside ThinLinc. Stop the server
with `Ctrl+C` in the terminal when you're done.

**Question:** Compare this with the TNF-only blur from Session 1. Do you now
see coherent blocks — groups of contigs with the same coverage pattern across
samples? Roughly how many? How does that compare with the ~364 strains in the
barley inoculum alone?

---

## 4. Three binners and a consensus

Four collections of bins are stored in the profile database:

| Collection | Program | How it decides |
|---|---|---|
| `CONCOCT` | CONCOCT | Gaussian mixture on coverage + composition; puts *every* contig in a bin |
| `METABAT2` | MetaBAT2 | Graph clustering on coverage + composition; leaves out what it isn't sure about, and never reports bins under 200 kb |
| `SEMIBIN2` | SemiBin2 | Deep-learning embedding trained on the data itself |
| `DASTOOL_CONSENSUS` | DAS_Tool | Takes the best non-overlapping bins from the three above, scored by single-copy genes |

```bash
anvi-show-collections-and-bins -p $PROFILE_DB
```

Completion and redundancy come from **single-copy core genes** (SCGs): genes
almost every bacterial genome carries exactly once. If a bin carries 90 % of
them, it's ~90 % complete; if many are present twice, it probably mixes two
genomes (high redundancy). A widely used rule (MIMAG) calls a MAG
**high quality** at > 90 % completion and < 5 % redundancy, and **medium
quality** at ≥ 50 % completion and < 10 % redundancy.

```bash
# Completion/redundancy for every bin of every collection (read-only, ~1 min each)
for C in CONCOCT METABAT2 SEMIBIN2 DASTOOL_CONSENSUS; do
  anvi-estimate-genome-completeness -c $CONTIGS_DB -p $PROFILE_DB -C $C \
    -o $WORKDIR/completeness_$C.txt
done
```

```bash
# Count bins per MIMAG class in each collection
for C in CONCOCT METABAT2 SEMIBIN2 DASTOOL_CONSENSUS; do
  awk -F'\t' -v C=$C 'NR==1{for(i=1;i<=NF;i++){if($i=="% completion")c=i; if($i=="% redundancy")r=i}; next}
    {n++; if($c>90 && $r<5) hq++; else if($c>=50 && $r<10) mq++}
    END{printf "%-18s bins=%4d  high-quality=%3d  medium-quality=%3d\n", C, n, hq, mq}' \
    $WORKDIR/completeness_$C.txt
done
```

Your instructor also measured how much of the assembly each collection keeps:

| Collection | Bins | % of assembly in bins | Median bin size | Bins < 50 kb |
|---|---|---|---|---|
| CONCOCT | 139 | 99.96 % | 3.25 Mbp | 19 |
| METABAT2 | 136 | 56.9 % | 990 kb | 0 |
| SEMIBIN2 | 517 | 67.9 % | 8.7 kb | 339 |
| DASTOOL_CONSENSUS | 35 | 35.6 % | 4.95 Mbp | 0 |

**`>> YOUR DECISION <<`** Which collection would you carry forward for the
rest of the module, and why? There is a trade-off between *how much* of the
community you keep and *how clean* each genome is. Write one sentence.

---

## 5. Inspect one MAG closely

Pick one bin from `DASTOOL_CONSENSUS`. Good candidates are bins with high
completion but some redundancy, or with an unusually large size (> 7 Mbp).

```bash
# columns: bin name, domain, confidence, % completion, % redundancy, num_splits, total length
tail -n +2 $WORKDIR/completeness_DASTOOL_CONSENSUS.txt | sort -t$'\t' -k4,4gr | head -40
```

```bash
export BIN=PUT_BIN_NAME_HERE    # >> YOUR DECISION << the bin name from the first column above
```

```bash
# Open just this bin, read-only, on the shared database
anvi-refine -c $CONTIGS_DB -p $PROFILE_DB -C DASTOOL_CONSENSUS -b $BIN \
  --read-only --server-only -P 8081
```

Open `http://localhost:8081`. Each spoke is a split of the bin; the rings are
the 56 samples.

**Questions:**
- In which samples is this genome abundant? Use the sample names: inoculum
  (`Input`), rhizosphere (`RZ`), endosphere (`ES`), nodule (`NOD`), and which
  host (`Hv` barley, `Lj` *Lotus*, `At` *Arabidopsis*).
- Do all splits follow the same coverage pattern, or do you see a group of
  splits that behaves differently? What would that mean?
- If you wanted to remove those splits and save the result, you'd need your
  own copy of the bin. Your instructor split every consensus bin into its own
  small database, so you can do that:

```bash
cp -r $M2/split_bins/$BIN $WORKDIR/
anvi-estimate-genome-completeness -c $WORKDIR/$BIN/CONTIGS.db
anvi-interactive -c $WORKDIR/$BIN/CONTIGS.db -p $WORKDIR/$BIN/PROFILE.db --server-only -P 8082
```

In the interface, select the splits you want to keep as a bin, store it in a
collection named `refined` (Bins panel → "Store bin collection"), then:

```bash
anvi-estimate-genome-completeness -c $WORKDIR/$BIN/CONTIGS.db -p $WORKDIR/$BIN/PROFILE.db -C refined
```

**Question:** Did completion and redundancy change after your refinement?
Did you gain cleanliness at the cost of completeness?

---

## 6. Who is it? Taxonomy from single-copy genes

```bash
# Taxonomy of every consensus bin (uses ribosomal proteins matched against GTDB)
anvi-estimate-scg-taxonomy -c $CONTIGS_DB -p $PROFILE_DB -C DASTOOL_CONSENSUS \
  -o $WORKDIR/scg_taxonomy_DASTOOL.txt -T $THREADS
cut -f1,4- $WORKDIR/scg_taxonomy_DASTOOL.txt
```

**Question:** Which genus does your bin belong to? How many of the 35 bins
reach genus level, and how many reach species level? The barley inoculum
contains 31 *Mesorhizobium* strains: how many *Mesorhizobium* bins did the
consensus recover?

---

## 7. *(Optional)* Ground truth: does the bin match a strain that went in?

Because this is a synthetic community, the genomes of all inoculated strains
are known. Your instructor prepared contigs databases for the isolates of the
most common genera in `$M2/isolates/<Genus>/`, with an `external-genomes.txt`
for each.

```bash
export GENUS=Mesorhizobium   # >> the genus of your bin, from section 6
cp $M2/isolates/$GENUS/external-genomes.txt $WORKDIR/ext_$GENUS.txt
# Add your bin as one more "genome"
printf "MY_%s\t%s\n" $BIN $WORKDIR/$BIN/CONTIGS.db >> $WORKDIR/ext_$GENUS.txt

anvi-compute-genome-similarity -e $WORKDIR/ext_$GENUS.txt \
  --program fastANI -o $WORKDIR/ani_$GENUS -T $THREADS
```

```bash
# ANI of your bin against every isolate, as a fraction (0.95 = 95 %, the usual
# species boundary; 0 = too different to compare)
awk -F'\t' 'NR==1{for(i=2;i<=NF;i++)n[i]=$i; next} /^MY_/{for(i=2;i<=NF;i++) if(n[i]!~/^MY_/) print n[i]"\t"$i}' \
  $WORKDIR/ani_$GENUS/fastANI_ani.txt | sort -k2,2gr | head -10
```

**Question:** Does your bin match one isolate clearly (one ANI ≥ 99 %), or
several isolates almost equally? If several, what does that tell you about
what the bin really is — one strain, or a mixture of closely related strains
that the assembler and binner could not separate?

---

## 8. Produce your deliverable

**Choose ONE figure**, for example:
- a scatter of completion vs redundancy for the four collections (export the
  four `completeness_*.txt` files and plot them in R, as in Module 1);
- a screenshot of your refined bin with the samples where it is abundant;
- the ANI result for your bin against the isolates.

**Write your interpretation (3–5 sentences):** how many usable MAGs can be
recovered from this community, what was lost, and why. Use the numbers from
sections 4–7.

---

## Wrap-up discussion

- Three programs, three very different answers from the same data. What does
  that say about how much to trust a single binner?
- Selten et al. did not bin; they mapped reads to the genomes of the strains
  they had put in. Why? What can you do when you *don't* have those genomes
  (a natural soil, a gut)?
- Next session: we use the MAGs to ask **where** each genome ends up (barley
  vs *Lotus*, rhizosphere vs nodule) and **what it can do**.
