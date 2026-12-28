# HG001 gVCF comparison: cpg-flow (DRAGMAP, DRAGEN mode) vs nf-align + nf-haplotypecaller (BWA-MEM3)

2026-12-28

This is the BWA-MEM3 benchmark that [ADR 0001](adr/0001-plain-haplotypecaller-with-contamination.md) asks for. The earlier [HG002 comparison](GVCF-COMPARISON.md) changed only the genotyping; here the alignment changed too.

## Summary

- **Recall is almost unchanged, but unfiltered precision is clearly lower.** SNP F1 is 0.9892 vs 0.9941 for the original, and indel F1 is 0.9594 vs 0.9730.
- **The new gVCF has 4.0 times as many SNP false positives** (42,292 vs 10,683) and 2.0 times as many indel false positives (23,436 vs 11,479). In easy regions, SNP false positives rise from 688 to 8,517.
- An optional filter, QD<3 or allele balance<0.20, removes 62% of the new SNP false positives for 0.16% of true SNPs. It is in the pipeline, off by default.
- Over half of the new SNP false positives have under 25% of reads supporting the variant. Simple hard filters remove most of them, but also remove 10% of true SNPs in difficult regions.
- The new gVCF has no records in 51.6 Mb that the original covers. This is exactly the configured exclusion list, as for HG002.
- The cause is not isolated: the aligner, reference, GATK version, DRAGEN mode and downsampling limit all changed together.

## What was compared

| | Original | New |
|---|---|---|
| gVCF | `gs://cpg-validation-main/gvcf/CPG255190.g.vcf.gz` | `gs://cpg-validation-test/gvcf/CPG276386.g.vcf.gz` |
| Aligner | DRAGMAP (`dragen-os` 0.2020.08.19) | BWA-MEM3 0.15.0 |
| Reference | hg38, DRAGEN-masked | hg38, unmasked |
| GATK | 4.2.6.1 | 4.6.2.0 |
| DRAGEN mode | on, without DRAGstr calibration | off |
| Contamination filter | 0 | 8.4e-7 (negligible) |
| Max reads per alignment start | 50 (the GATK default) | 20 |
| Reblocking GQ bands | 20, 30, 40 | 13, 20, 30, 40 |
| Centromere/telomere exclusions | not applied | applied |

Both are HG001 (NA12878). The settings come from the gVCF and CRAM headers. The mask covers only alt and HLA contigs, so the primary chromosomes have the same sequence in both references.

The CRAMs are closely matched, though not identical in read count. The reason for the 0.4% difference was not investigated.

| Picard metric | Original | New |
|---|---|---|
| Reads | 1,567.8 M | 1,574.5 M |
| Aligned reads | 99.81% | 99.66% |
| Mean coverage | 47.8 | 48.2 |
| Bases excluded for low MAPQ | 6.1% | 5.5% |

## Accuracy against the HG001 truth (hap.py)

GIAB v4.2.1, chr1-22, confident regions, vcfeval engine, no filtering.

| Type | Pipeline | Recall | Precision | F1 | False negatives | False positives |
|---|---|---|---|---|---|---|
| SNP | Original | 0.9915 | 0.9967 | 0.9941 | 27,640 | 10,683 |
| SNP | New | 0.9913 | 0.9871 | 0.9892 | 28,358 | 42,292 |
| Indel | Original | 0.9697 | 0.9762 | 0.9730 | 14,723 | 11,479 |
| Indel | New | 0.9663 | 0.9525 | 0.9594 | 16,364 | 23,436 |

By region (the regions overlap, so rows do not sum to the totals):

| Region | Type | False negatives, original | False negatives, new | False positives, original | False positives, new |
|---|---|---|---|---|---|
| Easy | SNP | 926 | 1,061 | 688 | **8,517** |
| Easy | Indel | 101 | 137 | 53 | **384** |
| Difficult | SNP | 26,714 | 27,297 | 9,995 | **33,775** |
| Difficult | Indel | 14,623 | 16,225 | 11,437 | **23,097** |
| Non-unique | SNP | 4,761 | 4,878 | 2,050 | 2,861 |
| MHC | SNP | 1,146 | 850 | 136 | 471 |
| RefSeq CDS | SNP | 277 | 273 | 154 | **727** |
| RefSeq CDS | Indel | 8 | 9 | 9 | 25 |

- **Most missed variants are missed by both:** 22,478 SNPs and 12,778 indels.
- **The MHC is the one region with better recall:** SNP recall rises from 0.9440 to 0.9585.
- **Coding SNP false positives rise 4.7 times,** with no meaningful change in recall.

### What the extra false positives look like

SNP false positives with under 25% of reads supporting the variant:

| Region | Original | New |
|---|---|---|
| Easy | 66 of 688 (10%) | 4,377 of 8,517 (51%) |
| Difficult | 871 of 9,995 (9%) | 21,106 of 33,775 (62%) |

Among all GQ>=20 SNPs found only by the new pipeline, 98-99% are hets. In easy regions, 43% of them are A>C/T>G changes, against 8% of SNPs found by both. That pattern suggests systematic sequencing error, as in HG002. In difficult regions the substitution pattern is ordinary, but 28% of the new-only calls have depth above 80, against 3% of shared calls. That suggests mismapped or collapsed-repeat reads.

### Compared with HG002

| New vs original | HG002 (same DRAGMAP alignment) | HG001 (BWA-MEM3 vs DRAGMAP) |
|---|---|---|
| SNP false positives | 1.7 times | 4.0 times |
| Indel false positives | 1.8 times | 2.0 times |

The larger SNP increase could come from the aligner or reference, but this is a different sample at higher depth (about 43 vs 24 over reference blocks), so the comparison does not prove it.

## Agreement between the two gVCFs

Same position, alleles and genotype, chr1-22 and X, outside the excluded regions. chrY is left out because HG001 is female.

| | SNPs | Indels |
|---|---|---|
| All calls | 94.5% | 88.4% |
| GQ>=20 | 93.9% | 86.7% |

| All calls | Same | Genotype differs | Original only | New only |
|---|---|---|---|---|
| SNP | 3,755,128 | 13,277 | 26,337 | 180,986 |
| Indel | 813,693 | 14,585 | 29,838 | 62,622 |

The disagreement is mostly extra calls in the new gVCF. For GQ>=20, each gVCF was filtered separately, so a call can count as one-sided because its GQ fell below 20 in the other. GQ scales differ between the pipelines, so this row is not a cleaner version of the first.

Alleles were matched exactly after left-alignment, so some indels written differently may count as disagreements.

## Coverage and missing regions

Mean depth over the shared regions is almost identical: 42.9 original, 42.7 new.

The new gVCF has no records, including reference blocks, across 51,603,759 bp. All of it is in `calling_exclusions`, and there are no other gaps in the calling regions. The original has 29,673 GQ>=20 calls there. The new pipeline misses 42 HG001 truth variants there, in the confident regions.

Share of bases at GQ>=20, chr1-22, where both have records:

| Region | Original | New | Bases lost | Bases gained |
|---|---|---|---|---|
| Easy | 99.78% | 99.79% | 357,870 | 612,455 |
| Difficult | 92.97% | 92.11% | 5,680,309 | 1,112,160 |
| Non-unique | 34.6% | 29.8% | 1,899,834 | 82,507 |
| MHC | 97.39% | 97.49% | 8,952 | 14,181 |
| RefSeq CDS | 98.63% | 98.54% | 34,397 | 6,839 |

The CDS loss is small overall. Which genes it falls in was not checked.

## Effect of filtering

### Hard filters on the new calls

As a rough stand-in for VQSR, these are the same filters used for HG002: QD<2, SOR>3, MQ<40, MQRankSum<-12.5, ReadPosRankSum<-8.

| New calls | False positives removed | True positives removed |
|---|---|---|
| SNP, easy | 87% | 0.2% |
| SNP, difficult | 71% | 10.3% |
| Indel, easy | 74% | 0.2% |
| Indel, difficult | 43% | 1.3% |

Overall this takes new SNP false positives from 42,292 to about 11,000, close to the original's unfiltered count, but SNP recall falls from 0.9913 to 0.9718. Indel false positives fall to about 13,300.

This is not a VQSR result. The SNP thresholds were also used for indels, and calls whose annotations could not be matched after hap.py's normalisation (mostly indels) were counted as kept.

### QUAL>=30

This approximates GenotypeGVCFs' default calling threshold for one sample:

| Type | Pipeline | Recall | Precision | F1 | False positives |
|---|---|---|---|---|---|
| SNP | Original | 0.9846 | 0.9988 | 0.9917 | 3,977 |
| SNP | New | 0.9909 | 0.9899 | 0.9904 | 32,847 |
| Indel | Original | 0.9634 | 0.9815 | 0.9723 | 8,853 |
| Indel | New | 0.9656 | 0.9708 | 0.9682 | 14,123 |

QUAL is on a different scale in each pipeline. The same cutoff costs the original more recall and leaves the new one with most of its SNP false positives.

### A better filter: QD<3 or AB<0.20

About 20 filters were scored on the new calls. AB is the fraction of a ref/alt het's reads that support the ALT. A selection:

| New calls, filter | SNP recall | SNP false positives | SNP F1 | Indel recall | Indel false positives | Indel F1 |
|---|---|---|---|---|---|---|
| None | 0.9913 | 42,292 | 0.9892 | 0.9663 | 23,436 | 0.9594 |
| QUAL<30 | 0.9909 | 32,847 | 0.9904 | 0.9656 | 14,123 | 0.9682 |
| QD<2 | 0.9908 | 25,546 | 0.9915 | 0.9659 | 14,525 | 0.9680 |
| AB<0.20 | 0.9897 | 21,652 | 0.9915 | 0.9649 | 14,629 | 0.9673 |
| AB<0.25 | 0.9885 | 16,807 | 0.9917 | 0.9633 | 13,101 | 0.9680 |
| SOR>3 | 0.9869 | 25,792 | 0.9895 | 0.9613 | 22,245 | 0.9579 |
| MQ<40 | 0.9742 | 30,437 | 0.9823 | 0.9619 | 22,762 | 0.9577 |
| QD<2 or AB<0.20 | 0.9897 | 16,999 | 0.9922 | 0.9648 | 13,510 | 0.9684 |
| **QD<3 or AB<0.20** | **0.9897** | **15,974** | **0.9924** | **0.9645** | **12,314** | **0.9695** |
| QD<4 or AB<0.20 | 0.9895 | 14,863 | 0.9925 | 0.9639 | 11,644 | 0.9698 |
| *Original, unfiltered* | *0.9915* | *10,683* | *0.9941* | *0.9697* | *11,479* | *0.9730* |

- **QD<3 or AB<0.20 removes 62% of SNP and 47% of indel false positives.** It loses 5,212 true SNPs (0.16%) and 868 true indels (0.2%). QD<4 scores marginally higher, but loses more true calls.
- **It does not close the gap to the original.**
- **MQ and SOR are not worth using here.** MQ<40 alone loses 55,619 true SNPs, and SOR>3 loses 14,238.
- **The thresholds were chosen and scored on this one sample,** so the gains may be optimistic. Check them on HG002 or another GIAB sample.
- **An AB cutoff also removes real low-fraction variants,** such as mosaics and some calls in duplicated sequence.
- **QD<3 must not be applied to the original gVCFs,** whose QD is on another scale (below).

The pipeline can apply this in `bin/postproc_gvcf.sh`, with `--nocall_min_qd 3 --nocall_min_ab 0.2`. Both are 0 (off) by default. Failing calls are set to `./.`, and everything else in the record is kept, so there are no gaps. **It only affects tools that read `GT`:** the `PL`s are unchanged, so GATK's `GenotypeGVCFs` would call them again. How nf-combine treats these no-calls has not been tested.

### Mixing old and new gVCFs is still a risk

In easy regions, 52% of the original's true SNPs have QD<2, against almost none of the new ones. As for HG002, one VQSR model or fixed cutoff would not treat both types alike.

## Recommendations

1. **Do not treat ADR 0001's validation as passed yet.** Recall holds up, but the SNP false positive increase needs either a fix or evidence that cohort filtering removes it.
2. **Isolate the cause.** Genotype the new HG001 CRAM with `--dragen-mode`, and genotype the original DRAGMAP CRAM with the new pipeline. Together these separate the genotyping change from the alignment and reference change.
3. **Benchmark after joint calling and VQSR.** Watch SNP recall in difficult regions, where the hard filters were costly.
4. **Validate the QD/AB no-call filter on a second GIAB sample** before turning it on, and check that it survives nf-combine.
5. **Avoid mixing the two gVCF types in one VQSR run** until tested.
6. **Confirm the 51.6 Mb exclusion is intended.**

## Reproducing this

hap.py v0.3.15 was run per chromosome with `--engine=vcfeval --leftshift --preprocess-truth`, and the counts were summed. It used the HG001 truth set, `refgenome_sdf` and `GRCh38_regions` stratifications in `gs://cpg-validation-test`. Before that, `<NON_REF>` was removed, only called ALT genotypes were kept, and variants were left-aligned with `bcftools norm`. The scripts and full output are not in this repo.
