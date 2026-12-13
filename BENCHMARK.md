# Evapipe validation

## 0.5.1 full libraries

We scanned 96,621,936 paired fragments from 12 local fragmented-amplicon libraries with IPD-IMGT/HLA 3.66.0 coding and genomic references. Each library contributes eight individual loci and one combined DRB3/4/5 group. For each group, we compare the unordered set of reported representative alleles at the resolution supplied for each reference allele. Extra or missing calls fail the comparison. An alternative alone earns no credit. This comparison does not test copy number.

The libraries contained 1,818,662 to 11,851,030 pairs each. With up to three libraries processed concurrently on the local workstation, per-library times ranged from 20.6 to 92.4 seconds (median 81.1). These internal timings include FASTQ scanning, calling and writing per-fragment assignments. They exclude index construction and final replacement of existing files.

| Reference | Archived results | 0.5.1 |
|---|---:|---:|
| Four cell lines, Nanopore | 36/36 | 36/36 |
| Four human samples, loci with PCR-SBT | 20/20 | 20/20 |
| Same four samples, remaining loci with EvaHLA comparators | 15/16 | 15/16 |
| One sample with an unspecified reference method | 7/9 | 7/9 |
| Three additional samples with external typing records | 21/27 | 26/27 |
| **Total** | **99/108** | **104/108** |

At two fields the total rose from 103/108 to 105/108. All 99 previously matching groups retained agreement at the supplied resolution. The archived results combine prior 0.4.3 calls for the first nine libraries with the supplied calls for the last three. Using 0.4.3 build 1 to rescore the same stored fragment data from those last three yields 22/27, so four of the five gains are new relative to that baseline.

These libraries informed development. The table measures agreement with available records, including computational comparators. It cannot establish clinical accuracy or predict performance on an unseen cohort. The four disagreements involve one unresolved DPA1 third field, two comparisons with an unspecified reference method, and one DRB5 comparison involving a partial reference. A separate quality-filtered count on the same reads favors the reported DRB5 allele across the shared coding sequence. Independent typing would be needed to resolve the discrepancy.

## What changed

Two global fits could agree on a wrong allele when the diagnostic bases occupy only a small part of the amplicon. The new local comparison revisits alternatives across first-field boundaries and counts each paired fragment once after testing its origin against the partner allele and homologous loci. At DRB substitutions with no assignable coding votes, shared genomic flanks on the same fragment can establish origin independently of the substitution. A supported rare allele can remain the representative when phasing is inconclusive. The alternatives and status columns remain important in those cases.

## Regression controls

- Six additional full replicate libraries from two cell lines matched at 54/54 two-field and 51/51 three-field groups. Three reference groups lacked a third field. Matched subsets of about 3,900 fragment pairs per library matched at 46/54 and 45/51, respectively. Sparse evidence still limits detection.
- Five simulated multi-exon DRB scenarios and one reciprocal control passed. For a fixed DRB3 partner, votes for `03:01:01` versus `03:26` were 210 to 1. Swapping the diagnostic sequence changed the votes to 23 to 188 and reversed the call. A linkage exception retained its call and received a warning.
- Sixteen exon 2 simulations with two seeds, four read lengths (50, 75, 100 and 150 bases), and both target alleles yielded the expected two-field DRB3 pair. Multiple references can share that exon.
- A DRB1-only control yielded no accessory call. Adding two minor fragments to 2,000 major DRB3 fragments did not produce a second call. Both alleles survived in a balanced mixture with 0.3% substitution errors. These controls do not establish a detection limit.
- Six additional allele contrasts in both directions used 5,000 pairs per allele, 125-base reads, 165–325 base inserts and 0.2% substitution errors. An early coding-only revision missed two rare DRB1 alleles. After the ranking correction, coding-only and genomic modes both matched 12/12, as did 0.4.3 build 1. These controls check for regression in either direction.

## 0.6.0 joint search regression

All 12 full libraries were rescanned with the same reference. No unordered genotype changed from 0.5.1. Agreement remained 104/108 at the supplied resolution and 105/108 at two fields. Per-library runtime was 19.9 to 94.4 seconds. All 83 two-allele rows matched the ordered exclusive fragment counts in their evidence files. The installed build reproduced the replicate, downsampled, weak-support and exon control genotypes, with one change in ordering only. Both reference modes passed all 12 reciprocal simulations. Randomized tests compared the native search with exhaustive scoring in both input orders across 80 synthetic matrices with missing windows.

## 0.7.0 four-field development controls

Five pairs of IPD-IMGT/HLA 3.66.0 genomic records (A, B, C, DQB1 and DRB1) were selected for an isolated substitution between two fourth-field subtypes of one coding allele. Each pair was simulated in three configurations, first subtype only, second subtype only and both together. Each input allele contributed 3,000 paired 125-base reads drawn from 170–300 bp fragments with 0.1% random substitution errors. The initial requirement for a locus-unique diagnostic word left the B and DRB1 cases unresolved. A separate shared locus anchor on the same fragment recovered these cases. The full reference run matched 15/15 expected unordered calls. These are development controls selected for a resolvable difference. They do not estimate performance on a population sample, compound variants or alleles missing from the reference.

The tests also cover allele mixtures below the second-copy threshold, incomplete references, missing or low-quality coverage, phase ties, a partially resolvable pair, and an off-locus shared variant without an anchor. Reported fourth fields depend on the initial coding calls. Independent genomic truth is needed to validate four-field accuracy on real libraries.

## 0.8.0 regression and four-field evidence

Both modes processed all 96,621,936 read pairs across the 12 full libraries using the same 3.66.0 reference. We compared the unordered set of reported coding representatives for each of the 11 loci separately, including each accessory DRB locus. For the genomic calls we independently removed the fourth field and collapsed duplicate coding names. We also checked the original coding columns. The 0.6.0 results are a regression baseline. They cannot establish the accuracy of the fourth field.

| Check | Agreement with 0.6.0 |
|---|---:|
| Default three-field output | 132/132 |
| Four-field output projected to coding names | 132/132 |
| Coding columns preserved by the genomic model | 132/132 |
| Additional regression cases per mode, covering six full replicates, six subsets, three DRB controls and 16 exon-only simulations | 229/229 |

The 132 rows include 116 reports and 16 matching no-calls. None of the 12 full libraries triggered the single-exon DRB branch. All 116 reported loci passed the intron check. Of these, 4 had fully extended representatives, 12 had a partial extension, 96 had competing genomic genotypes and 4 lacked a testable genomic contrast. All 16 extensions were conditional on ambiguous coding calls. Two genomic splits led to more than two accessory DRB representatives. The software flags these cases for review and retains the evidence.

For independent checks of expected sequence states, all 15 simulated genomic genotypes described above matched at four fields. In both modes all 16 exon-only DRB3 controls matched the expected pair at two fields. Every exon-only simulation requested at four fields produced an intron warning and retained the shorter calls. The 12 reciprocal allele challenges also matched the expected coding names. These controls test specific contrasts rather than population accuracy.

## 0.9.0 resolution-aware review

Both modes independently processed the same 12 full libraries and wrote per-fragment assignments. The 96,621,936 assignment rows matched across modes. Each mode agreed with the 0.6.0 baseline in 132/132 locus rows (116 reports and 16 no-calls), including both direct coding columns and projected genomic calls. Both modes tested 363 local coding combinations across the panel. With up to eight simultaneous library jobs on the workstation, median in-program elapsed time was 111 s for three fields and 222 s for four fields. Ranges were 26–150 and 68–321 s. These timings include assignment output. The experiment did not isolate the effect of native code on speed.

- All 116 reports passed intron controls. Two had complete genomic extensions, 14 partial, 93 unresolved, four without a reference contrast and three with conflicting local constraints. All extensions had ambiguous coding parents. The four fully extended calls from 0.8.0 reverted to coding names. Two other calls became fully extended. No independent four-field truth is available for these libraries.
- Each mode matched all 132 additional coding rows from six full cell-line replicates and six downsampled replicates. The prior 19 exon-only simulations were excluded because this version no longer provides a dedicated single-exon caller.
- The 12 reciprocal coding challenges and 15 simulated four-field genotypes matched their expected sequences. Four further simulations used two coding groups with two subtypes each, independent intronic substitutions, 12,000 single-end 150-base reads per group and 0.5% opposite-subtype reads. All four combinations matched. This test does not establish a contamination threshold.

The genomic model can leave many indistinguishable pairs when the differences lack usable locus-specific flanks or span different fragments. Incomplete references, assay boundaries and amplification bias can also change the eligible evidence. No-call and ambiguity rates should be reported alongside concordance.

## 0.10.0 linked markers and genomic context

Evapipe processed 12 libraries independently in both modes with IPD-IMGT/HLA 3.66.0. The decompressed assignments matched for all 96,621,936 read pairs. Both coding outputs and the projected genomic calls agreed with 0.6.0 across 132 locus rows, including 16 matching no-calls. Agreement with the original external records remained 104/108 groups at their supplied resolution, including 36/36 Nanopore and 20/20 PCR-SBT groups. This cohort shows no measured gain in three-field accuracy. The graph adds a constraint on replacements when fragment signatures and marker phase disagree.

Per-library elapsed time including assignment output was 26.8–149.6 s (median 112.9 s) for three fields and 80.8–385.2 s (median 274.7 s) for four fields. Up to ten library jobs ran concurrently with other validation work on the same machine. Load differed between runs, so these timings are descriptive.

Both modes reviewed 363 coding combinations and built 94 coding phase blocks. All 116 reported loci passed intron controls. The genomic pass used 619 diagnostic contrasts longer than 81 bases across 45 locus rows. It built 276 coherent genomic blocks across 82 rows. After the minor support filter, local genotype and phase constraints changed the leading pair in 20 rows.

| Genomic outcome | 0.9.0 | 0.10.0 |
|---|---:|---:|
| Complete extension | 2 | 2 |
| Partial extension | 14 | 16 |
| Unresolved | 93 | 91 |
| No contrast | 4 | 4 |
| Conflicting constraints | 3 | 3 |

The two additional partial extensions were at HLA-A. All 18 extended rows are conditional on ambiguous coding representatives. The total retained pair count fell from 35,178 to 19,033. It decreased in 22 rows and increased in five. Filtering weak states can restore a plausible reference when both copies share a common sequence and rare observations would otherwise favor a competing subtype. A smaller candidate set alone does not establish correctness. Independent genomic truth is unavailable for these libraries.

- Each mode reproduced 132/132 additional coding rows from six full replicates and six downsampled libraries. All 12 reciprocal allele challenges matched the expected coding calls.
- A simulation used eight genes and the three coding groups with the largest catalogue counts per gene, choosing the longest unambiguous genomic sequence in each group. The two major types supplied 6,000 and 2,000 pairs, then exchanged abundances. A third type supplied 40 pairs. Both mixtures used paired 150-base reads, 180–340 base fragments and a 0.2% substitution probability. All 16 three-field calls matched the two major types. These mixtures do not define a detection limit.
- The 15 simulated genomic genotypes and the four opposite-subtype noise controls described above matched their expected fourth fields. Separate unit tests cover contradictory phase cycles, missing intermediate markers, shifted 101–149 base probes and low-frequency states on anchored short markers.
