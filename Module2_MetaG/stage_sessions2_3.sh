#!/bin/bash
# Stage everything students need for Module 2 Sessions 2 (binning) and 3 (read
# recruitment + function) into the shared, read-only course folder.
#
# Run once, as the instructor, after the COASM56 co-assembly, profiling and
# binning (session2_prep/, session2_prep/binning/) have finished. Safe to
# re-run: every step skips its output if it already exists.
#
# On DTU HPC submit it as a job (it needs ~8 cores, ~16 GB, a few hours for
# anvi-split, anvi-summarize and KOfam annotation), e.g.
#   bsub -q hpc -n 8 -R "span[hosts=1] rusage[mem=2GB]" -W 12:00 -o stage_%J.out bash stage_sessions2_3.sh
#
# Everything is configurable through environment variables, so the same script
# was tested end to end on a small subsampled dataset (see docs/test_report.md).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ---- inputs (defaults = Joseph's HPC layout) --------------------------------
PREP=${PREP:-$HERE/session2_prep}
CONTIGS_DB=${CONTIGS_DB:-$PREP/03_CONTIGS-coasm56/COASM56-contigs.db}
PROFILE_DB=${PROFILE_DB:-$PREP/06_MERGED-coasm56/COASM56/PROFILE.db}
OVERVIEW_DIR=${OVERVIEW_DIR:-$PREP/binning}            # tnf_cov_*_ge5kb.* from export_tnf_cov_matrix.py
ISOLATE_DBS=${ISOLATE_DBS:-$PREP/isolate_genomes/contigs_dbs}   # <accession>.db, from stage_isolate_genomes.py
ISOLATE_TABLE=${ISOLATE_TABLE:-$PREP/isolate_genomes_combined.tsv}
METADATA=${METADATA:-$HERE/M2_sample_metadata_ALL.tsv}
RAW_READS=${RAW_READS:-$HERE/raw_reads}                 # <run>_1.fastq.gz / <run>_2.fastq.gz
COLLECTION=${COLLECTION:-DASTOOL_CONSENSUS}
# Session 3 part A: four HvSC samples (inoculum, barley RZ, Lotus RZ, Lotus nodule)
S3_SAMPLES=${S3_SAMPLES:-"SRR29710019 SRR29710349 SRR29710316 SRR29710320"}
S3_READS=${S3_READS:-500000}                            # read pairs per sample
S3_N_MAGS=${S3_N_MAGS:-8}                               # MAGs given to students for part A
GENERA=${GENERA:-"Mesorhizobium Rhizobium Pseudomonas Polaromonas Variovorax Arthrobacter"}
KEGG_DIR=${KEGG_DIR:-}                                  # set to a KEGG data dir to run KOfams; empty = skip
THREADS=${THREADS:-8}

# ---- output ------------------------------------------------------------------
COURSE_DIR=${COURSE_DIR:?set COURSE_DIR to the shared course folder, e.g. /work3/<project>/27221}
S2=$COURSE_DIR/module2/session2
S3=$COURSE_DIR/module2/session3
mkdir -p "$S2" "$S3" "$COURSE_DIR/module2/scripts"

log() { echo "[$(date +%T)] $*"; }

# ---- 0. functional annotation BEFORE copying (writes into the contigs DB) ---
if [ -n "$KEGG_DIR" ]; then
  if ! anvi-db-info "$CONTIGS_DB" 2>/dev/null | grep -q KOfam; then
    log "KOfam annotation of $CONTIGS_DB"
    anvi-run-kegg-kofams -c "$CONTIGS_DB" --kegg-data-dir "$KEGG_DIR" -T "$THREADS"
  fi
else
  log "KEGG_DIR not set: skipping KOfam annotation (Session 3 part B2 needs it)"
fi

# ---- 1. shared databases (read-only copies) ---------------------------------
if [ ! -f "$S2/COASM56-contigs.db" ]; then
  log "copying databases"
  cp "$CONTIGS_DB" "$S2/COASM56-contigs.db"
  cp "$PROFILE_DB" "$S2/COASM56-PROFILE.db"
  AUX="$(dirname "$PROFILE_DB")/AUXILIARY-DATA.db"
  [ -f "$AUX" ] && cp "$AUX" "$S2/AUXILIARY-DATA.db"
fi
ln -sfn ../session2/COASM56-contigs.db "$S3/COASM56-contigs.db"
ln -sfn ../session2/COASM56-PROFILE.db "$S3/COASM56-PROFILE.db"
[ -f "$S2/AUXILIARY-DATA.db" ] && ln -sfn ../session2/AUXILIARY-DATA.db "$S3/AUXILIARY-DATA.db"

# ---- 2. sample overview: run, alias, host, inoculum, compartment, reads mapped
if [ ! -f "$S2/sample_overview.tsv" ]; then
  log "sample overview"
  anvi-export-misc-data -p "$S2/COASM56-PROFILE.db" -t layers -o "$S2/.layers.tsv" >/dev/null
  python3 - "$METADATA" "$S2/.layers.tsv" "$S2/sample_overview.tsv" <<'PY'
import csv, sys
meta = {r['run_accession']: r for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')}
layers = list(csv.DictReader(open(sys.argv[2]), delimiter='\t'))
key = 'layers' if layers and 'layers' in layers[0] else list(layers[0].keys())[0]
with open(sys.argv[3], 'w') as out:
    out.write('sample\talias\thost\tinoculum\tcompartment\ttotal_reads_mapped\n')
    for r in layers:
        s = r[key]; m = meta.get(s, {})
        alias = m.get('sample_alias', s)
        host = m.get('host') or ('none' if 'Input' in alias else 'NA')
        comp = m.get('compartment') or ('Input' if 'Input' in alias else 'NA')
        out.write('\t'.join([s, alias, host, m.get('inoculum') or 'NA', comp,
                             r.get('total_reads_mapped', 'NA')]) + '\n')
PY
  rm -f "$S2/.layers.tsv"
  cp "$S2/sample_overview.tsv" "$S3/sample_overview.tsv"
fi

# ---- 3. reduced overview view (contigs >= 5 kb, TNF + coverage) -------------
if [ ! -d "$S2/overview_ge5kb" ] && [ -f "$OVERVIEW_DIR/tnf_cov_view_data_ge5kb.tsv" ]; then
  log "overview view"
  mkdir -p "$S2/overview_ge5kb"
  cp "$OVERVIEW_DIR/tnf_cov_view_data_ge5kb.tsv"         "$S2/overview_ge5kb/view_data.tsv"
  cp "$OVERVIEW_DIR/tnf_cov_tree_ge5kb.newick"           "$S2/overview_ge5kb/tree.newick"
  cp "$OVERVIEW_DIR/tnf_cov_additional_layers_ge5kb.tsv" "$S2/overview_ge5kb/additional_layers.tsv"
elif [ ! -d "$S2/overview_ge5kb" ]; then
  log "WARNING: $OVERVIEW_DIR/tnf_cov_*_ge5kb.* not found - Session 2 section 3 will have no overview"
fi

# ---- 4. one small database per consensus bin (for refinement) --------------
if [ ! -d "$S2/split_bins" ]; then
  log "anvi-split $COLLECTION"
  anvi-split -c "$S2/COASM56-contigs.db" -p "$S2/COASM56-PROFILE.db" -C "$COLLECTION" \
    -o "$S2/split_bins" --skip-variability-tables
fi

# ---- 5. isolate genomes per genus, as external genomes ----------------------
if [ -d "$ISOLATE_DBS" ]; then
  for G in $GENERA; do
    [ -f "$S2/isolates/$G/external-genomes.txt" ] && continue
    mkdir -p "$S2/isolates/$G"
    printf "name\tcontigs_db_path\n" > "$S2/isolates/$G/external-genomes.txt"
    awk -F'\t' -v g="$G" '$3=="HvSC" && index($5, g)==1 {print $1}' "$ISOLATE_TABLE" | while read -r ACC; do
      DB=$(ls "$ISOLATE_DBS"/"$ACC"*.db 2>/dev/null | head -1 || true)
      if [ -n "$DB" ]; then
        printf "%s\t%s\n" "$(echo "$ACC" | tr -c 'A-Za-z0-9_\n' '_')" "$DB" >> "$S2/isolates/$G/external-genomes.txt"
      fi
    done
    log "isolates $G: $(($(wc -l < "$S2/isolates/$G/external-genomes.txt") - 1)) genomes"
  done
else
  log "WARNING: $ISOLATE_DBS not found - Session 2 section 7 (ANI ground truth) unavailable"
fi

# ---- 6. Session 3: full summary of the consensus bins ----------------------
if [ ! -d "$S3/SUMMARY_DASTOOL" ]; then
  log "anvi-summarize $COLLECTION"
  anvi-summarize -c "$S2/COASM56-contigs.db" -p "$S2/COASM56-PROFILE.db" -C "$COLLECTION" \
    -o "$S3/SUMMARY_DASTOOL"
fi
[ -f "$S3/contig2bin_DASTOOL.tsv" ] || \
  anvi-export-collection -p "$S2/COASM56-PROFILE.db" -C "$COLLECTION" -O "$S3/contig2bin_DASTOOL" --include-unbinned
[ -f "$S3/contig2bin_DASTOOL.txt" ] && mv "$S3/contig2bin_DASTOOL.txt" "$S3/contig2bin_DASTOOL.tsv"

# ---- 7. Session 3 part A: a few MAG FASTAs + subsampled reads --------------
if [ ! -d "$S3/mags" ]; then
  log "selecting $S3_N_MAGS MAGs for part A (highest completion - redundancy)"
  mkdir -p "$S3/mags"
  BS="$S3/SUMMARY_DASTOOL/bins_summary.txt"
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="percent_completion")c=i; if($i=="percent_redundancy")r=i}; next}
              {print $1"\t"($c-$r)}' "$BS" | sort -k2,2gr | head -"$S3_N_MAGS" | cut -f1 | while read -r B; do
    cp "$S3/SUMMARY_DASTOOL/bin_by_bin/$B/$B-contigs.fa" "$S3/mags/$B.fa"
  done
fi
if [ ! -d "$S3/reads_500k" ]; then
  log "subsampling $S3_READS read pairs from: $S3_SAMPLES"
  mkdir -p "$S3/reads_500k"
  printf "sample\talias\n" > "$S3/reads_500k/samples.tsv"
  for S in $S3_SAMPLES; do
    for R in 1 2; do
      seqtk sample -s 27221 "$RAW_READS/${S}_$R.fastq.gz" "$S3_READS" | gzip > "$S3/reads_500k/${S}_$R.fastq.gz"
    done
    printf "%s\t%s\n" "$S" "$(awk -F'\t' -v s="$S" '$1==s{print $3}' "$METADATA")" >> "$S3/reads_500k/samples.tsv"
  done
fi

cp "$HERE/scripts/plot_detection_heatmap.R" "$COURSE_DIR/module2/scripts/"

# ---- 8. make it all read-only for students ---------------------------------
chmod -R a+rX,go-w "$COURSE_DIR/module2"
log "done. Check traversal permissions with: namei -l $S2/COASM56-PROFILE.db"
