# Evapipe 0.6.0

Evapipe types HLA genes from single-end or paired-end FASTQ reads from fragmented genomic DNA amplicons. The default panel is A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, and DRB5. Calls have up to three-field resolution. Each run reports the genotype, fragment counts, and diagnostic evidence.

## Requirements and installation

The Conda package targets Linux x86-64 and requires Python 3.11 or later. Conda resolves Python, zlib, and the C++ runtime. Building from a checkout requires Python 3.11 or later, Make, a C++17 compiler, and the zlib development headers and library. The default index download needs HTTPS access. A local FASTA can be used offline.

Install from the local Conda channel, substituting the absolute path to the repository's `dist` directory.

```bash
conda create -n evapipe --override-channels \
  -c file:///absolute/path/to/dist -c conda-forge evapipe=0.6.0
conda activate evapipe
evapipe --version
```

To update an existing environment, use `conda install -n evapipe` with the same channels and version. Evapipe is distributed under the [MIT license](LICENSE). The reference and FASTQ inputs are obtained separately.

## Build and edit the source

Run these commands from the repository root. `make` builds the three native components and `make test` also runs the tests. The Python entry point runs directly from the checkout.

```bash
make
make test
./evapipe --version
```

| Component | Source | Edit and rebuild |
|---|---|---|
| CLI, FASTQ lane orchestration, and output publication | [evapipe](evapipe), [bin/evapipe_output.py](bin/evapipe_output.py) | Edit the script or module and run `./evapipe`. |
| Reference indexing and provenance | [bin/evapipe-index](bin/evapipe-index), [bin/evapipe_reference.py](bin/evapipe_reference.py), [data/cds_junctions.tsv](data/cds_junctions.tsv) | Edit the script, module, or boundary data and rerun `./evapipe index`. |
| Marker indexing, fragment assignment, and counting | [src/markers.cpp](src/markers.cpp) | `make bin/evapipe-kmers` |
| Candidate scoring and reporting | [bin/evapipe-fit](bin/evapipe-fit) | Edit the script and rerun `./evapipe genotype`. |
| Native allele-pair scoring | [src/pairfit.cpp](src/pairfit.cpp) | `make bin/evapipe-pairfit.so` |
| Fragment confirmation | [bin/fragment_fit.py](bin/fragment_fit.py), [src/confirm.cpp](src/confirm.cpp) | Edit the Python model directly and run `make bin/evapipe-confirm` after changing the C++ code. |
| Exon haplotype recovery | [bin/exon_fit.py](bin/exon_fit.py) | Edit the module and rerun `./evapipe genotype`. |
| Local and Conda builds | [Makefile](Makefile), [recipe/recipe.yaml](recipe/recipe.yaml), [recipe/build.sh](recipe/build.sh) | Build from the checkout or create a new package with the command below. |

The Conda package contains the Python scripts and modules, the boundary data, and the compiled native components. Use the checkout to edit the C++ sources and rebuild. The package build compiles the same C++ sources as Make.

```bash
rattler-build build -r recipe -c conda-forge --output-dir ../evapipe-build
```

## Build a reference index

Run `index` without a FASTA to resolve the latest official IPD-IMGT/HLA release and download the nucleotide FASTA and genomic archive from the same commit. Evapipe retains both files and the release metadata in the index directory. To use a specific release or a local reference, supply its FASTA explicitly.

```bash
evapipe index -o ipd-index
evapipe index hla_nuc.fasta --genomic hla_gen.fasta.zip -o local-index
evapipe index hla_nuc.fasta --imgt-version 3.66.0 -o coding-index
evapipe index hla_nuc.fasta.gz --decoy additional.fa -o index-with-decoys
```

Keep all records from the official nucleotide FASTA, including genes outside the reporting panel, so similar sequences can compete during assignment. Multiple FASTA or FASTA.gz files can be combined if they contain the same kind of sequence. Each allele record must include an IMGT allele name, such as `A*01:01:01:01`. Repeat `--decoy` to add additional nucleotide FASTAs for competing homologous sequences. For local files, use `--imgt-version` if you know their release. The index manifest records the input names, SHA-256 checksums, available loci, boundary treatment, and the IMGT release and commit when available.

Where the sequence matches an annotated template, Evapipe uses coding exon boundaries to exclude 25-mers spanning splice junctions. The boundary table was generated from IPD-IMGT/HLA 3.66.0 CDS and exon annotations and checked against the reference FASTA. Other sequences use contiguous windows. For fragmented genomic DNA, use the matching full genomic FASTA, FASTA.gz or official `hla_gen.fasta.zip` with `--genomic` to enable additional DRB phasing. The primary allele profiles still come from the nucleotide FASTA. Older format-4 indexes work in coding-only mode. Rebuild them with the genomic supplement to enable the new phase checks. [IPD-IMGT/HLA Database](https://www.ebi.ac.uk/ipd/imgt/hla/)

## Genotype FASTQ reads

```bash
evapipe genotype --fq sample_R1.fq.gz sample_R2.fq.gz \
  --index ipd-index --sample S1 -o S1
evapipe genotype -1 lane1_R1.fq.gz lane2_R1.fq.gz \
  -2 lane1_R2.fq.gz lane2_R2.fq.gz \
  -i ipd-index --genes DRB1,DRB3,DRB4,DRB5 -t 2 -o S1-drb
```

`--fq` accepts one single-end file or one pair of mate files. Use `-1` and `-2` for multiple lanes, with corresponding mate files in the same order. Omit `-2` for single-end lanes. Files may be plain or gzipped four-line FASTQ. The output directory is created if needed. Use distinct `--sample` values to write separate samples into one directory. Rerunning with the same output filenames replaces those results. The `-t` option limits how many lanes scan in parallel. Specify `--genes` for a single-gene or partial-panel index. All indexed loci remain eligible to compete during assignment.

## Output reference

All TSVs have a header, tab-separated fields and one-based allele labels. One fragment means one single-end read or one read pair. Each pair counts once even if both mates overlap. With multiple lanes, counts are pooled across lanes. Use the header names when parsing output.

### Index files

Keep the index directory together and pass its path to `genotype -i`. Files inside this directory describe the reference and can be reused across samples.

| File | Contents |
|---|---|
| `manifest.json` | Index format, marker length and stride, gene list, reference inputs and hashes, and per-gene layout. Check this first when comparing runs. |
| `markers.tsv` | Canonical marker sequence, panel gene, numeric marker ID and locus membership bitmask. A marker may occur in several profiles. |
| `profiles.tsv.gz` | Per-gene window headers and allele profiles. Each vector gives indexed marker IDs in window order. A zero means the reference has no usable marker at that window. |
| `catalog.tsv` | Representative allele name and number of reference records. This is a reference count, not a population frequency. |
| `phase.tsv` | Marker IDs and their zero-based window positions for assessing co-occurrence on one fragment. |
| `flanks.tsv`, `genomic.tsv` | Optional genomic supplement mapping encoded genomic markers to IDs and DRB profiles to flank IDs. |
| Downloaded references | Automatic indexing keeps the downloaded nucleotide FASTA, release metadata and, when requested by the indexer, the genomic archive. Local FASTAs may remain outside the index. |

The internal index tables have no ordinary TSV column header. Rebuild the index from the reference files to change it.

### Genotype files

| With `--sample S1` | Without `--sample` | Contents |
|---|---|---|
| `S1_evapipe_calls.tsv` | `evapipe_calls.tsv` | One row per requested locus, with up to two representative alleles, fit score, assigned fragments, covered blocks, phased window pairs, minor support fraction, status flags, and alternatives. |
| `S1_metrics.json` | `metrics.json` | Input and assigned fragment counts, reference fingerprint and IMGT version, software version, and wall-clock timings. |
| `S1_fragment_evidence.tsv` | `fragment_evidence.tsv` | Competitive fragment votes for candidate differences and counts of fragments with variant evidence that could not be assigned. Rows with `FINAL` in the fixed partner column show the final checks, including candidates later withdrawn for weak support. |
| `S1_alignments.tsv.gz` | `alignments.tsv.gz` | One row per fragment with read ID, locus assignment, status, weighted marker votes, and the margin over the runner-up. This table contains locus assignments. |

Use `--calls-only` to omit the compressed assignment table. The calls, evidence and metrics files are still written. Rerunning with this option also removes the previous assignment file with the same output prefix.

### evapipe_calls.tsv

Start with `status`, the representative alleles and their alternatives. Then inspect coverage and support for the proposed pair. The allele order is local to the row. It does not identify parental origin or phase across genes.

| Column | Meaning |
|---|---|
| `sample` | Value of `--sample`, or the first R1 filename up to its first period. A derived name appears in the table even when filenames have no prefix. |
| `gene` | Requested HLA locus. There is one row per requested gene, including loci without a call. |
| `allele_1`, `allele_2` | Representative IMGT names, up to three fields. A blank second field means only one distinct allele was reported. Homozygosity, allele dropout and copy number cannot be distinguished from this field alone. Both fields are blank for a no-call. |
| `score` | Percentage of weighted marker support explained by the selected profile or pair. For exon recovery it is the percentage of assignable exon fragments explained. Blank for a no-call. A score of 99 does not imply a 99% probability of correctness. |
| `assigned_fragments` | Fragments assigned to this gene during initial locus competition. Includes fragments shared by both alleles. Later confirmation can also use initially ambiguous fragments, so this is not a denominator for the exclusive counts. |
| `covered_blocks` | Number of distinct exon and 25-base position bins with eligible marker depth of at least two. This describes breadth across indexed regions, not mean base depth. |
| `phase_pairs` | Number of selected pairs of informative windows co-observed on fragments, capped at 16. Counts window pairs, not reads or phased chromosomes. |
| `minor_fraction` | Weaker support divided by combined support for a two-allele call, from 0 to 0.5. Uses final competitive counts when available, otherwise fitted marker support or recovered exon support. Blank without a pair. |
| `status` | `PASS` or semicolon-separated flags described below. Multiple flags can apply to one row. |
| `alternatives_1`, `alternatives_2` | Comma-separated lists for the corresponding allele slot, including its representative where available. Additional names indicate unresolved choices for that slot. Do not count them as extra alleles. |
| `exon_compatible_fragments` | Total assignable fragments used by single-exon recovery. Blank for standard fits. Some of these fragments can fit either haplotype. |
| `unique_reads_1`, `unique_reads_2` | Exclusive fragment counts for the two reported representatives in column order. Empty when there is no measurable pairwise contrast. A measured zero is written as `0`. |

For example, exclusive counts of 120 and 80 mean 200 fragments discriminate the pair. The smaller count contributes 40% of that subset. The reported `minor_fraction` can differ because the competitive count can accept a majority of conflicting markers.

### Status flags

| Flag | How to interpret it |
|---|---|
| `PASS` | No reporting flag was raised. Review the experiment's quality controls separately. |
| `NO_CALL`, `ABSENT_OR_UNRESOLVED` | No reportable allele for a standard or accessory DRB locus, respectively. Lack of a call alone cannot establish absence. |
| `AMBIGUOUS_TYPE`, `UNPHASED_LOCAL_VARIANT` | Multiple compatible names remain, or a local difference cannot be assigned confidently to one chromosome. Inspect the alternatives and evidence. |
| `REFERENCE_ONLY` | A representative was available without informative variable windows. Interpret its resolution cautiously. |
| `FRAGMENT_REFINED`, `JOINT_PAIR_REVISED` | Fragment review changed the initial allele set, or joint review revised simultaneous proposed replacements. |
| `GENOMIC_PHASE_SUPPORT`, `EXON_HAPLOTYPE_SUPPORT` | A DRB comparison had decisive genomic flank support, or the reported call came from single-exon recovery. |
| `LOW_LOCUS_FRAGMENT_SUPPORT`, `LOW_SECOND_FRAGMENT_SUPPORT`, `LOW_EXON_FRAGMENT_SUPPORT` | Insufficient evidence for the locus, a proposed second copy, or an accessory call after exon recovery. Check which alleles remain in the row. |
| `ACCESSORY_ABSENT_OR_UNRESOLVED`, `EXCESS_ACCESSORY_LOCUS_SUPPORT`, `UNRESOLVED_ACCESSORY_MIXTURE` | The initial accessory model found no supported call, detected evidence at more than two loci, or could not resolve competing loci. |
| `UNEXPECTED_LINKAGE_<gene>`, `EXPECTED_LINKAGE_UNOBSERVED_<gene>`, `UNEXPECTED_LINKAGE_COPY_COUNT_<gene>` | Observed locus, missing expected locus or copy count differs from the DRB1 expectation. Linkage flags alone do not suppress calls. |

### fragment_evidence.tsv

This is an audit trail of candidate comparisons. It may contain rejected candidates, repeated tests with different partners, or only the header when no comparison was possible.

| Column | Meaning |
|---|---|
| `gene` | Locus under review. |
| `allele_a`, `allele_b` | Candidates being compared, in vote order. Their order can differ from the calls table. A single exon-recovery call may have an empty second candidate. |
| `fixed_partner` | Conditioning allele or comparison mode, detailed below. |
| `fragments_a`, `fragments_b` | Counts supporting candidates A and B under that row's comparison rule. |
| `uninformative` | Fragments considered for the contrast that could not give a vote. For exon recovery, the remaining assignable fragments after subtracting reported support. This excludes unrelated fragments elsewhere in the library. |

A blank partner compares the candidates directly. A named partner tests two replacements while holding the other allele constant. A dot denotes no named partner in a flank-based comparison. `GENOMIC/` marks genomic anchors. `JOINT/` and `JOINT_GENOMIC/` mark paired reassessment. `FINAL` tests a proposed pair before weak-copy filtering. `UNIQUE` counts exclusive support for a reported standard pair. `EXON_<number>` reports exon recovery. The same fragment can enter several comparisons, so never sum rows to estimate depth.

### alignments.tsv.gz

This compressed TSV records one initial assignment per fragment in lane order. It contains no base coordinates or CIGAR strings. Inspect the first rows with `gzip -dc S1_alignments.tsv.gz | head`.

| Column | Meaning |
|---|---|
| `read_id` | FASTQ fragment identifier shared by the mates. |
| `locus` | Winning panel locus, or `.` for an unassigned fragment. |
| `status` | `ASSIGNED` for a requested locus, `OTHER_LOCUS` for an unrequested panel locus, `DECOY` for an off-panel winner, `NO_MARKER` for no indexed hits, or `AMBIGUOUS` for insufficient separation or signal. |
| `score` | Best weighted marker vote total for this fragment. This raw value uses a different scale from the genotype score. |
| `margin` | Best minus second-best vote total. Among fragments with hits, a margin below 0.49 or a best score below 1 yields `AMBIGUOUS`. |

### metrics.json

| Key | Meaning |
|---|---|
| `sample`, `genes`, `version` | Sample label, requested gene list and Evapipe version. |
| `pairs` | All input fragments, including ambiguous and decoy fragments. For single-end input this counts reads. |
| `matched`, `assigned.<gene>` | Number assigned to any panel locus and its per-locus breakdown. Includes `OTHER_LOCUS`. Per-gene keys such as `assigned.A` are literal JSON keys. |
| `reference` | Array of input reference records with filenames, SHA-256 checksums, decoy indicators and available provenance. |
| `imgt_version`, `imgt_commit`, `genomic` | Reference release (`unknown` if unavailable), optional source commit and optional genomic reference metadata. |
| `scan_seconds`, `total_seconds` | Elapsed seconds through lane scanning and through genotype fitting and staged assignment output, respectively. Total includes scanning and excludes indexing and final replacement of existing files. |

### Reading allele support

The last two columns, `unique_reads_1` and `unique_reads_2`, follow the order of `allele_1` and `allele_2`. A paired-end fragment counts once, even when both mates support it. For a standard pair the fragment needs at least two matching markers, at least one distinguishing marker in jointly typed sequence, no diagnostic marker for the opposite allele, and a stronger match than any competing called locus or decoy. The `UNIQUE` evidence row records these counts. The `FINAL` comparison and `minor_fraction` permit a majority of conflicting markers, so they can differ. Exon recovery counts fragments compatible with only one of the two selected exon haplotypes. Empty fields indicate no measurable two-allele contrast, including single-type calls. A measured zero is reported as 0.

These are relative to the reported pair. They do not measure uniqueness across the entire reference database, deduplicate PCR products or resolve all subtypes. Check the corresponding candidate comparisons in the evidence table when evaluating a specific substitution.

## Genotyping method

1. **Fragment assignment.** Evapipe reads both mates together and scans for canonical 25-mers. Windows break at bases with quality below Q15. Each marker counts once per fragment, and markers shared by multiple loci have lower weight. Competing loci and decoys can prevent a fragment from being assigned.
2. **Candidate fitting.** The fitter normalizes support across covered blocks to limit the impact of uneven amplification. Non-overlapping polymorphic windows co-observed on a fragment contribute phase evidence. The native scorer fits allele pairs using linear marker support and a second fit with square-root weighting to surface lower-abundance candidates. Both fits maximize a symmetric score over unordered pairs of distinct observable profiles, including pairing a profile with itself. For equal markers the contribution is 5 times their shared vote. Different typed markers contribute 4.35 times the sum of their votes. When one is unknown, only the observed vote contributes, scaled by 4.96 or 4.35 in the sensitive fit. The sum of the two log-transformed reference record counts supplies a prior. The search skips a profile only if its upper bound cannot win, allowing the best partner to vary independently at every site and using the maximum partner prior. The optimum applies to this marker score. The fragment confirmation stage uses a limited neighborhood.
3. **Competitive fragment confirmation.** Candidate comparisons use sequence covered by both reference alleles. When testing a replacement against a fixed partner, shared flanking markers establish fragment origin independently of the tested variant. Other called HLA alleles and decoys supply competing flank evidence with the candidate-difference markers masked. The discriminating markers then supply a single vote per eligible fragment. The fitter challenges recurrent nearby subtypes and rare nearby subtypes with strongly enriched alternate markers even when the two initial fits agree. It also tests recurrent local substitutions across first-field boundaries and revisits candidates that lost their markers during locus assignment. When both members change to new alleles, the fitter rechecks the four original and proposed combinations. Each change must pass with its proposed partner. Among pairs meeting the support gate it prefers more confirmed changes and then the larger minimum evidence margin. A replacement needs at least five votes, a twofold advantage, and a lower 95% Wilson bound above one half. If the local variant is observed and its fragments tie with the fixed partner or a competing locus, the call can carry `UNPHASED_LOCAL_VARIANT`. The tied alleles are retained in `alternatives_1` or `alternatives_2`. Evapipe retains the original representative when all differentiating windows favor it by the same decision rule and a single window accounts for at least 8% of the tied fragments. Otherwise it orders unresolved candidates by reference record count, reference coverage, then allele name. This ordering does not establish phase. PCR duplicates can still contribute separate fragments.
4. **Genomic phasing.** For a DRB comparison with only tied coding fragments, the supplementary index can identify the chromosome of origin using genomic sequence carried by the same pair. The scanner samples canonical 25-mers by sequence hash, excludes the primary index words and keeps each flank once per fragment. An anchor must occur in both candidate groups and be absent from the fixed partner and other indexed DRB genes. Only coding differences vote for an allele. The evidence table labels this second count with `GENOMIC/` and the partner name, or `GENOMIC/.` for a single reported type. It reuses the original fragments, so the two counts must be read separately. `GENOMIC_PHASE_SUPPORT` indicates a decisive genomic comparison. Other variants can still remain ambiguous.
5. **Support gates.** A newly proposed second allele from the sensitive fit requires at least five distinguishable fragments and an 8% share of those fragments. A local replacement for a copy that fails the final support gate must also clear the 8% threshold. The final pair check withdraws a minor allele with fewer than five supporting fragments or below 3% of support and records `LOW_SECOND_FRAGMENT_SUPPORT`. Weak signal can reflect low template, allele dropout, contamination, or amplification bias.
6. **Accessory DRB and exon recovery.** DRB3, DRB4, and DRB5 share up to two reported allele slots, including two alleles from a single locus when supported. Sequence support determines the calls. Similar strong evidence across all three accessory loci can trigger an unresolved mixture flag. With validated exon boundaries and DRB coverage concentrated in one exon, exon recovery searches for reference haplotypes compatible with all observed fragment markers. A fragment contributes when its compatible haplotypes belong to one locus and competing indexed loci cannot explain it. The `EXON_HAPLOTYPE_SUPPORT` flag and `exon_compatible_fragments` column identify recovered calls, whose score is the percentage of assignable fragments explained by the selected haplotypes. DRB1 linkage adds context to the final accessory calls, including exon recoveries. Flags indicate an unexpected locus (`UNEXPECTED_LINKAGE_<gene>`), an expected locus without a call (`EXPECTED_LINKAGE_UNOBSERVED_<gene>`), or more reported accessory alleles than the two called DRB1 families predict (`UNEXPECTED_LINKAGE_COPY_COUNT_<gene>`).

The method targets reference-based coding-region typing for amplicon data. Novel alleles, four-field noncoding differences, and copy-number changes require independent validation. Example results and evaluation details are available in [BENCHMARK.md](BENCHMARK.md).
