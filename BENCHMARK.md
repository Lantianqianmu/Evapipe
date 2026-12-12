# Evapipe 0.5.1 validation

## Full libraries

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
