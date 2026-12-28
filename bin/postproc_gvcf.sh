#!/usr/bin/env bash
# One SG's interval gVCFs -> its single-sample, reblocked gVCF, <sg>.g.vcf.gz and .tbi, in the working directory.
#   1. More than one interval gVCF is merged with gatk MergeVcfs, in the order given (genomic order).
#   2. cpg-flow's postprocessing (genotype.py, postprocess_gvcf), without its re-index: a contig check, INFO/DP
#      dropped, ReblockGVCF, records outside the no-alt regions dropped, INFO/DS dropped, and the sample renamed to
#      the SG. Before the rename, weak calls are optionally set to no-call (see NO_CALL below): not in cpg-flow, and
#      off when <min QD> and <min AB> are both 0.
#   3. The GATK version goes to gatk_version.txt and FREEMIX (freemix.sh) to contamination.txt, for the analysis
#      meta.
#   usage: postproc_gvcf.sh <sg_id> <ref.fasta> <noalt.bed> <selfSM> <GQ bands, comma-separated> <heap GB> \
#              <min QD> <min AB> <gvcf>...
set -euo pipefail

if [[ $# -lt 9 ]]; then
    echo 'usage: postproc_gvcf.sh <sg_id> <ref.fasta> <noalt.bed> <selfSM> <GQ bands> <heap GB> <min QD> <min AB> <gvcf>...' >&2
    exit 1
fi
SG_ID=$1
REF=$2
NOALT_BED=$3
SELFSM=$4
IFS=, read -ra GQ_BANDS <<< "$5"
HEAP_GB=$6
MIN_QD=$7
MIN_AB=$8
shift 8

# recorded first, so a bad .selfSM or image fails before the long steps
gatk --version | sed -n 's/^.*(GATK) v//p' > gatk_version.txt
if [[ ! -s gatk_version.txt ]]; then
    echo 'postproc_gvcf.sh: no GATK version in gatk --version' >&2
    exit 1
fi
freemix.sh "${SELFSM}" > contamination.txt

if [[ $# -gt 1 ]]; then
    gatk --java-options "-Xms${HEAP_GB}g -Xmx${HEAP_GB}g" \
        MergeVcfs \
        $(printf -- '-I %s ' "$@") \
        -O merged.g.vcf.gz
    GVCF=merged.g.vcf.gz
else
    GVCF=$1
fi

GVCF_NODP=${SG_ID}-nodp.g.vcf.gz
REBLOCKED=${SG_ID}-reblocked.g.vcf.gz
OUTPUT=${SG_ID}.g.vcf.gz

# From here on, cpg-flow's postprocessing, with its temporary files in the working directory, less its first step:
# re-indexing the gVCF "to make sure the index is not corrupted". The index beside it was written by the tool that
# wrote the gVCF, HaplotypeCaller or MergeVcfs, so it's fresh; and with one interval, the staged .tbi is a symlink to
# the GENOTYPE_INTERVAL task's output, which re-indexing would rewrite through it.

EXPECTED_CONTIGS="$(printf 'chr%s ' {1..22})chrX"
FAIL_FILE=contig_check_failures.txt
rm -f $FAIL_FILE
tabix --list-chroms $GVCF > actual_contigs.txt
for contig in $EXPECTED_CONTIGS; do
    if ! grep -qw "$contig" actual_contigs.txt; then
        echo "ERROR: gVCF missing expected contig $contig for ${SG_ID}" | tee -a $FAIL_FILE
    fi
done
if [ -f $FAIL_FILE ]; then
    echo "FAIL: contig check failed for ${SG_ID}"
    exit 1
fi

# Remove INFO/DP field, which contradicts the FORMAT/DP, in the way that
# it has _all_ reads, not just variant-calling-usable reads. If we keep INFO/DP,
# ReblockGVCF would prioritize it over FORMAT/DP and change FORMAT/DP to INFO/DP
# in the resulting merged blocks. It would pick the highest INFO/DP when merging
# multiple blocks, so a variant in a small homopolymer region (surrounded by
# long DP=0 areas), that attracted piles of low-MQ reads with INFO/DP=1000
# will translate into a long GQ<20 block with the same FORMAT/DP=1000,
# which is wrong, because most of this block has no reads.
bcftools view $GVCF \
| bcftools annotate -x INFO/DP \
| bcftools view -Oz -o $GVCF_NODP
tabix -p vcf $GVCF_NODP

gatk --java-options "-Xms${HEAP_GB}g -Xmx${HEAP_GB}g" \
ReblockGVCF \
--reference ${REF} \
-V $GVCF_NODP \
-do-qual-approx \
--floor-blocks $(printf -- '-GQB %s ' "${GQ_BANDS[@]}") \
-O $REBLOCKED \
--create-output-variant-index true

# Optionally, set weak variant calls to no-call (./.): QD (QUALapprox / VarDP) under MIN_QD, or a ref/alt het with
# under MIN_AB of its reads supporting an ALT. A threshold of 0 matches nothing. Only GT changes: the record stays, so
# the gVCF has no gap, and so do its PL, AD, GQ and QUALapprox. A tool that genotypes from PL would call it again.
# See docs/GVCF-COMPARISON-HG001.md.
NO_CALL="GT=\"alt\" && (INFO/QUALapprox < ${MIN_QD} * INFO/VarDP \
|| (GT=\"RA\" && SUM(FMT/AD) - FMT/AD[0:0] < ${MIN_AB} * SUM(FMT/AD)))"
no_call_weak() {
    # +0 so 0 and 0.0 both count as off
    if awk -v qd="${MIN_QD}" -v ab="${MIN_AB}" 'BEGIN { exit !(qd + 0 == 0 && ab + 0 == 0) }'; then
        cat
    else
        bcftools +setGT - -- -t q -n . -i "${NO_CALL}"
    fi
}

EXISTING_SN=$(bcftools query -l $GVCF)

bcftools view $REBLOCKED -T ${NOALT_BED} \
| no_call_weak \
| bcftools annotate -x INFO/DS \
| bcftools reheader -s <(echo "$EXISTING_SN ${SG_ID}") \
| bcftools view -Oz -o ${OUTPUT}

tabix -p vcf ${OUTPUT}
