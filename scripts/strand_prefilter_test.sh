#!/usr/bin/env bash
# Test a strand filter applied BEFORE variants are split into SNPs (vcfallelicprimitives).
# It changes nothing: it only reports what the filter would drop.
# usage: bash strand_prefilter_test.sh OUTLIERS.tsv [CHUNK_DIR] [CONTROL_REGION]
#   OUTLIERS.tsv   tab-delimited, chromosome in column 1 and position in column 2
#   CHUNK_DIR      folder of indexed pre-split chunk files (default nDNA)
OUT=$1; DIR=${2:-nDNA}; CTRL=${3:-NC_035787.1:1000000-1100000}
SB='(INFO/SAF+INFO/SAR)>=20 && (INFO/SAF/(INFO/SAF+INFO/SAR)<0.2 || INFO/SAR/(INFO/SAF+INFO/SAR)<0.2)'
SNPY='INFO/TYPE!="ins" && INFO/TYPE!="del"'
POOL='(SUM(INFO/SAF)+SUM(INFO/SAR))>=20 && (SUM(INFO/SAF)/(SUM(INFO/SAF)+SUM(INFO/SAR))<0.2 || SUM(INFO/SAR)/(SUM(INFO/SAF)+SUM(INFO/SAR))<0.2)'
T=$(mktemp -d)
awk 'BEGIN{OFS="\t"} $2+0>0 {s=$2-60; if(s<1)s=1; print $1,s,$2}' "$OUT" | sort -k1,1 -k2,2n > $T/out.regions
: > $T/all.bed; : > $T/fa.bed; : > $T/fp.bed; : > $T/c.all; : > $T/c.fa; : > $T/c.fp
for f in "$DIR"/*.bcf; do
  # outlier regions
  if bcftools view -R $T/out.regions -O b -o $T/sub.bcf "$f" 2>/dev/null; then
    bcftools query -f '%CHROM\t%POS0\t%END\n' $T/sub.bcf >> $T/all.bed
    bcftools norm -m -any -O b -o $T/split.bcf $T/sub.bcf 2>/dev/null
    bcftools query -i "($SB) && $SNPY" -f '%CHROM\t%POS0\t%END\n' $T/split.bcf >> $T/fa.bed
    bcftools query -i "$POOL" -f '%CHROM\t%POS0\t%END\n' $T/sub.bcf >> $T/fp.bed
  fi
  # control region
  if bcftools view -r $CTRL -O b -o $T/c.bcf "$f" 2>/dev/null; then
    bcftools query -f '%CHROM\t%POS\n' $T/c.bcf >> $T/c.all
    bcftools norm -m -any -O b -o $T/csplit.bcf $T/c.bcf 2>/dev/null
    bcftools query -i "($SB) && $SNPY" -f '%CHROM\t%POS\n' $T/csplit.bcf >> $T/c.fa
    bcftools query -i "$POOL" -f '%CHROM\t%POS\n' $T/c.bcf >> $T/c.fp
  fi
done
echo "== outliers: is the pre-split record that holds each one dropped?"
awk 'BEGIN{OFS="\t"}
  FILENAME==ARGV[1]{na[$1]++; as[$1,na[$1]]=$2; ae[$1,na[$1]]=$3; next}
  FILENAME==ARGV[2]{nf[$1]++; fs[$1,nf[$1]]=$2; fe[$1,nf[$1]]=$3; next}
  FILENAME==ARGV[3]{np[$1]++; ps[$1,np[$1]]=$2; pe[$1,np[$1]]=$3; next}
  $2+0>0 {c=$1; p=$2; inr=0; fa=0; fp=0
    for(i=1;i<=na[c];i++) if(p>as[c,i] && p<=ae[c,i]) inr=1
    for(i=1;i<=nf[c];i++) if(p>fs[c,i] && p<=fe[c,i]) fa=1
    for(i=1;i<=np[c];i++) if(p>ps[c,i] && p<=pe[c,i]) fp=1
    n++; R+=inr; A+=fa; P+=fp; E+=(fa||fp)
    print c,p,(inr?"found":"NOT_FOUND"),(fa?"allele_fail":"-"),(fp?"pooled_fail":"-"),((fa||fp)?"DROP":"keep")}
  END{print "outliers "n"; record found "R"; dropped by per-allele test "A"; by pooled test "P"; by either "E > "/dev/stderr"}' \
  $T/all.bed $T/fa.bed $T/fp.bed "$OUT" > strand_prefilter_outliers.tsv
echo "   per-outlier table: strand_prefilter_outliers.tsv"
echo "== control region $CTRL (pre-split records)"
tot=$(sort -u $T/c.all | wc -l); a=$(sort -u $T/c.fa | wc -l); p=$(sort -u $T/c.fp | wc -l); e=$(cat $T/c.fa $T/c.fp | sort -u | wc -l)
echo "records $tot; dropped by per-allele test $a; by pooled test $p; by either $e"
rm -r $T
