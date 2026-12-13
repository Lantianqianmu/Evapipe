# Evapipe 0.10.0

Evapipe types HLA genes from single-end or paired-end FASTQ reads from fragmented genomic DNA amplicons. The default panel is A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, and DRB5. Calls default to three fields. Use `--fields 4` for experimental genomic refinement. Each run reports the genotype, fragment counts, and diagnostic evidence.

## Requirements and installation

The Conda package targets Linux x86-64 and requires Python 3.11 or later. Conda resolves Python, zlib, and the C++ runtime. Building from a checkout requires Python 3.11 or later, Make, a C++17 compiler, and the zlib development headers and library. The default index download needs HTTPS access. A local FASTA can be used offline.

The Git checkout contains source and the Conda recipe. Build from source below or install from a local Conda channel containing the built package. Substitute the absolute path to your channel for the example `dist` path.

```bash
conda create -n evapipe --override-channels \
  -c file:///absolute/path/to/dist -c conda-forge evapipe=0.10.0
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
| Shared haplotype graph | [bin/phase_graph.py](bin/phase_graph.py) | Edit the module and rerun genotyping. |
| Ambiguous coding pairs | [bin/combination_fit.py](bin/combination_fit.py) | Edit the module and rerun `./evapipe genotype`. |
| Common final review | [bin/final_review.py](bin/final_review.py), [src/confirm.cpp](src/confirm.cpp) | Rebuild the native confirmation tool after editing C++. |
| Genomic flanks and intron controls | [bin/genomic_index.py](bin/genomic_index.py), [data/introns.tsv](data/introns.tsv) | Rebuild the index after editing the module or coordinates. |
| Genomic subtype resolution | [bin/four_field.py](bin/four_field.py), [src/genomic.hpp](src/genomic.hpp), [src/markers.cpp](src/markers.cpp) | Edit the model directly. Run `make bin/evapipe-kmers` after changing the C++ scanner. |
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

Where the sequence matches an annotated template, Evapipe uses coding exon boundaries to exclude 25-mers spanning splice junctions. The boundary table was generated from IPD-IMGT/HLA 3.66.0 CDS and exon annotations and checked against the reference FASTA. Other sequences use contiguous windows. For fragmented genomic DNA, use the matching full genomic FASTA, FASTA.gz or official `hla_gen.fasta.zip` with `--genomic` to enable genomic phasing across all 11 genes. The primary allele profiles still come from the nucleotide FASTA. Older format-4 indexes work in coding-only mode. Rebuild them with the genomic supplement to enable the new phase checks. [IPD-IMGT/HLA Database](https://www.ebi.ac.uk/ipd/imgt/hla/)

The bundled intron intervals derive from the intron features of IPD-IMGT/HLA 3.66.0. Use `python3 utils/derive_introns.py /path/to/release > custom.tsv` to regenerate the table from matching `hla_gen.fasta.zip` and `hla.dat.zip` archives. Supply `index --introns custom.tsv` with `--genomic` to replace them. The header is `allele`, `sha256`, `introns_1based_inclusive` (tab-separated). Use the SHA-256 of the uppercase genomic sequence without whitespace and comma-separated intervals such as `374-503,774-1014`. The indexer uses the first matching template per gene in genomic FASTA order, verifies the exact allele name and sequence hash, samples non-overlapping intronic 25-mers and screens them against the supplied genomic reference. A probe matching multiple genes is excluded. These controls sample selected regions and can miss divergent sequences.

## Genotype FASTQ reads

```bash
evapipe genotype --fq sample_R1.fq.gz sample_R2.fq.gz \
  --index ipd-index --sample S1 -o S1
evapipe genotype -1 lane1_R1.fq.gz lane2_R1.fq.gz \
  -2 lane1_R2.fq.gz lane2_R2.fq.gz \
  -i ipd-index --genes DRB1,DRB3,DRB4,DRB5 -t 2 -o S1-drb
```

`--fq` accepts one single-end file or one pair of mate files. Use `-1` and `-2` for multiple lanes, with corresponding mate files in the same order. Omit `-2` for single-end lanes. Files may be plain or gzipped four-line FASTQ. The output directory is created if needed. Use distinct `--sample` values to write separate samples into one directory. Rerunning with the same output filenames replaces those results. The `-t` option limits how many lanes scan in parallel. Specify `--genes` for a single-gene or partial-panel index. All indexed loci remain eligible to compete during assignment.

### Optional fourth field

The default is `--fields 3`. Add `--fields 4` to test genomic differences within each selected coding group. The [official HLA nomenclature](https://hla.alleles.org/pages/nomenclature/naming_alleles/) uses a fourth field to distinguish noncoding variants. The assay must cover informative noncoding sequence for this mode to help.

```bash
evapipe index hla_nuc.fasta --genomic hla_gen.fasta.zip -o ipd-index
evapipe genotype --fq S1_R1.fq.gz S1_R2.fq.gz -i ipd-index \
  -s S1 -o S1-four --fields 4
```

A standard automatically downloaded index already includes the genomic archive. Older indexes work when the original genomic file is still in the index directory and matches the recorded SHA-256 checksum. Legacy genomic indexes with a verified archive are supplemented in temporary storage on each run. Rebuild once to reuse the new tables. A checksum mismatch is an error.

**Intron check.** For each called locus, Evapipe requires at least five input fragments with intron controls pointing to that locus alone and at least two distinct controls with five or more Q15 marker observations each. Both mates can contribute observations to a control. Without a genomic reference, sufficient verified controls or observed intron signal, Evapipe prints a warning, logs the reason and caps that locus at three fields. Other loci remain eligible. Passing this check establishes sampled intronic signal only. The fragments must also discriminate between genomic genotypes.

See [Why fourth-field calls remain ambiguous in fragmented amplicons (中文)](limitations/README.md) for a breakdown of the 16 partial and 91 unresolved calls in the 0.10.0 benchmark.

**Interpretation.** Four-field refinement is experimental and conditional on the coding representatives. It preserves both coding calls in `coding_allele_1` and `coding_allele_2` and writes the most specific supported representatives to `allele_1` and `allele_2`. It can split one coding representative into two different fourth-field alleles. A three-field allele can remain beside a four-field allele. The existing score, alternatives, minor fraction, fragment evidence and exclusive support columns still describe the coding fit. In particular, empty coding support counts are expected when a single coding type splits into two genomic subtypes.

**Resolution and cost.** Both modes use coding markers and genomic flanks for coding phase. Three-field mode skips intron control counting, genomic subtype selection and the extra FASTQ pass. Four-field mode only scans again if a called gene passes the control check and has a diagnostic contrast among genomic candidates. Neither mode assumes that one observed exon describes the amplicon. The specialized single-exon pathway and its calls column were removed in 0.9.0.

**Genomic evidence.** Evapipe uses reciprocal 25-base seeds for isolated substitutions and clustered changes in a five-base core. It screens 51-base contexts and tries 81, 101, 121 and 149 bases in order, keeping the first locus-specific window of at least 81 bases. The longer windows can shift the variant towards either end to include a distinguishing flank. Each window must fit in one read. A C++ scanner screens exact forward and reverse matches across the genomic reference. It matches both mates at Q20, deduplicates each probe per fragment and rejects opposing observations at one site. Preference goes to the longest eligible window with at least ten hits, with a depth-based fallback. Shared 25-base probes require an independent locus-specific anchor on the same fragment.

**Linked markers.** A fragment covering two variable markers supplies an edge between them. The two leading state pairs must differ at both ends. The smaller count must reach five fragments and 8% of the two leading counts combined. Other states may contribute at most 3% of that sum. Overlapping edges can connect distant variants through an intermediate marker. Evapipe discards a whole block when its edges disagree and never infers phase across disconnected blocks. The coding and genomic models build separate graphs using these same rules.

**Local genotype likelihood.** Each unshared long contrast with at least 20 observations can constrain candidate pairs. The model compares a 0.5% error rate with a two-copy minor fraction fitted between 12% and 50%. It caps effective depth at 100 to limit PCR influence and requires a likelihood ratio of 100. Single-state constraints require at most 2% minor signal. Two-state constraints require five minor observations and an 8% share. A third state above 3% of the two leading counts prevents a constraint. These are heuristic parameters. A candidate lacking sequence at a tested site stays eligible. All combinations of genomic subtypes within the chosen coding groups enter the search before filtering.

The model evaluates all combinations across the two coding groups. For one coding group it tests single subtypes and unordered subtype pairs, requiring at least five exclusive fragments per subtype and a minor fraction of at least 8% for a split. At a marker with at least 100 qualifying observations, states below 2% are excluded from fragment scoring. Shared short markers count only fragments carrying a locus anchor. Opposing states on a fragment contribute to neither count. The local dosage model still sees the original counts for unshared long markers. Strong allele imbalance can therefore reduce sensitivity. The raw leader maximizes the union of compatible fragments. Evapipe then selects the best pair satisfying local dosage and genomic phase. Two candidates assigned to the same side of a heterozygous block cannot explain both copies. A reference matching opposite sides at different markers in the same block is also incompatible. To eliminate a rival, the leading genotype must have at least five fragments incompatible with the rival, a twofold vote advantage and a lower 95% Wilson bound above one half. The fourth field is reported only where all retained genotypes agree and multiple reference records support testing the distinction. A one-group split requires a unique retained pair.

**Limits.** The method targets substitutions. Indels, larger clusters, repeated sequence, missing coverage, incomplete records and long-range phase can leave a call unresolved. A fourth field cannot repair an incorrect coding parent. This mode requires extra temporary storage and a second read pass when informative contrasts exist. No population frequency or automatic `:01` suffix is used to resolve ties.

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
| `flanks.tsv`, `genomic.tsv` | Optional genomic supplement mapping encoded genomic markers to IDs and coding groups across the panel to flank IDs. |
| `introns.tsv` | Verified intron control sequences, locus, marker ID and membership mask, distinct from the input annotation table. |
| `four-field.reference` | Copy of the locally supplied genomic reference for subtype resolution. Automatically downloaded indexes use the original archive. |
| Downloaded references | Automatic indexing keeps the downloaded nucleotide FASTA, release metadata and, when requested by the indexer, the genomic archive. Local FASTAs may remain outside the index. |

The internal index tables have no ordinary TSV column header. Rebuild the index from the reference files to change it.

### Genotype files

| With `--sample S1` | Without `--sample` | Contents |
|---|---|---|
| `S1_evapipe_calls.tsv` | `evapipe_calls.tsv` | One row per requested locus, with up to two representative alleles, fit score, assigned fragments, covered blocks, phased window pairs, minor support fraction, status flags, and alternatives. |
| `S1_metrics.json` | `metrics.json` | Input and assigned fragment counts, reference fingerprint and IMGT version, software version, and wall-clock timings. |
| `S1_fragment_evidence.tsv` | `fragment_evidence.tsv` | Competitive fragment votes for candidate differences and counts of fragments with variant evidence that could not be assigned. Rows with `FINAL` show retained pair checks. |
| `S1_marker_evidence.tsv` | `marker_evidence.tsv` | Fragment-level marker combinations and intron controls across indexed loci. |
| `S1_four_field.tsv` | `four_field.tsv` | Optional genomic refinement evidence with `--fields 4`. |
| `S1_alignments.tsv.gz` | `alignments.tsv.gz` | One row per fragment with read ID, locus assignment, status, weighted marker votes, and the margin over the runner-up. This table contains locus assignments. |

Use `--calls-only` to omit the compressed assignment table. The calls, evidence and metrics files are still written. Rerunning with this option also removes the previous assignment file with the same output prefix.

### evapipe_calls.tsv

Start with `status`, the representative alleles and their alternatives. Then inspect coverage and support for the proposed pair. The allele order is local to the row. It does not identify parental origin or phase across genes.

| Column | Meaning |
|---|---|
| `sample` | Value of `--sample`, or the first R1 filename up to its first period. A derived name appears in the table even when filenames have no prefix. |
| `gene` | Requested HLA locus. There is one row per requested gene, including loci without a call. |
| `allele_1`, `allele_2` | Representative IMGT names, up to the requested field count. A blank second field means only one distinct allele was reported. Homozygosity, allele dropout and copy number cannot be distinguished from this field alone. Both fields are blank for a no-call. |
| `coding_allele_1`, `coding_allele_2` | With `--fields 4`, the coding calls before refinement. Use these columns to interpret support and alternatives. |
| `score` | Percentage of weighted marker support explained by the selected profile or pair. Blank for a no-call. A score of 99 does not imply a 99% probability of correctness. |
| `assigned_fragments` | Fragments assigned to this gene during initial locus competition. Includes fragments shared by both alleles. Later confirmation can also use initially ambiguous fragments, so this is not a denominator for the exclusive counts. |
| `covered_blocks` | Number of distinct exon and 25-base position bins with eligible marker depth of at least two. This describes breadth across indexed regions, not mean base depth. |
| `phase_pairs` | Number of selected pairs of informative windows co-observed on fragments, capped at 16. Counts window pairs, not reads or phased chromosomes. |
| `minor_fraction` | Weaker support divided by combined support for a two-allele call, from 0 to 0.5. Uses final competitive counts when available, otherwise fitted marker support. Blank without a pair. |
| `status` | `PASS` or semicolon-separated flags described below. Multiple flags can apply to one row. |
| `alternatives_1`, `alternatives_2` | Comma-separated lists for the corresponding allele slot, including its representative where available. Additional names indicate unresolved choices for that slot. Do not count them as extra alleles. |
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
| `GENOMIC_PHASE_SUPPORT`, `COMBINATION_REVISED` | Genomic flanks supported a coding change, or joint fragment combinations improved the selected genotype and passed replacement checks. |
| `LOW_LOCUS_FRAGMENT_SUPPORT`, `LOW_SECOND_FRAGMENT_SUPPORT` | Insufficient evidence for a locus or a second allele. |
| `WEAK_MARKER_COMBINATION` | Fewer than five explained fragments, at least as many discordant as explained fragments, or fewer than five gained with a second allele. The call remains flagged. |
| `ACCESSORY_ABSENT_OR_UNRESOLVED`, `EXCESS_ACCESSORY_LOCUS_SUPPORT`, `UNRESOLVED_ACCESSORY_MIXTURE` | The initial accessory model found no supported call, detected evidence at more than two loci, or could not resolve competing loci. |
| `EXCESS_ACCESSORY_ALLELE_COUNT` | More than two accessory representatives after genomic splitting. Check phase, possible mixtures and locus specificity. The software retains all reported representatives. |
| `UNEXPECTED_LINKAGE_<gene>`, `EXPECTED_LINKAGE_UNOBSERVED_<gene>`, `UNEXPECTED_LINKAGE_COPY_COUNT_<gene>` | Observed locus, missing expected locus or copy count differs from the DRB1 expectation. Linkage flags alone do not suppress calls. |

### fragment_evidence.tsv

This is an audit trail of candidate comparisons. It may contain rejected candidates, repeated tests with different partners, or only the header when no comparison was possible.

| Column | Meaning |
|---|---|
| `gene` | Locus under review. |
| `allele_a`, `allele_b` | Candidates being compared, in vote order. Their order can differ from the calls table. |
| `fixed_partner` | Conditioning allele or comparison mode, detailed below. |
| `fragments_a`, `fragments_b` | Counts supporting candidates A and B under that row's comparison rule. |
| `uninformative` | Fragments that did not provide a decisive vote in this comparison. |

A blank partner compares the candidates directly. A named partner tests two replacements while holding the other allele constant. A dot denotes no named partner in a flank-based comparison. `GENOMIC/` marks genomic anchors. `JOINT/` and `JOINT_GENOMIC/` mark paired reassessment. `WITHDRAWN` records a failed pair. `FINAL` checks a retained pair after all candidate changes. `UNIQUE` counts exclusive support for a reported standard pair. `COMBINATION` compares a candidate pair using whole signatures with shared and discordant fragments combined in the last column. `RECHECK/` tests a proposed replacement with its proposed partner. The same fragment can enter several comparisons, so never sum rows to estimate depth.

### marker_evidence.tsv

The table covers the internal scoring panel, which can include unrequested competitors. A blank call has no selected profile to test. Use the calls table for the requested genes.

| Column | Meaning |
|---|---|
| `gene`, `source`, `allele_1`, `allele_2` | Locus, evidence model (`standard` for all genes) and final coding representatives. |
| `assigned_exons` | Exon labels with at least one indexed window reaching five assigned marker counts. Competition between homologs can obscure signal. This column cannot diagnose amplification failure. |
| `exclusive_1`, `exclusive_2`, `shared` | Fragments whose observed coding marker combination fits only one selected profile or either profile. This check uses different criteria from `unique_reads_1/2`. |
| `discordant` | Standard mode counts winning but incomplete matches. |
| `explained_fraction` | Sum of exclusive and shared counts divided by that sum plus discordant counts. Blank if the denominator is zero. |
| `gain_over_single` | Additional explained fragments over the better reported single profile. |
| `intron_fragments` | Input fragments with intron controls pointing only to this locus. This does not establish allele identity. |
| `covered_intron_markers`, `indexed_intron_markers` | Control markers with at least five observations and total indexed control markers. Three-field runs skip these measurements, so zero or blank values in this mode do not establish intron absence. |

### alignments.tsv.gz

This compressed TSV records one initial assignment per fragment in lane order. It contains no base coordinates or CIGAR strings. Inspect the first rows with `gzip -dc S1_alignments.tsv.gz | head`.

| Column | Meaning |
|---|---|
| `read_id` | FASTQ fragment identifier shared by the mates. |
| `locus` | Winning panel locus, or `.` for an unassigned fragment. |
| `status` | `ASSIGNED` for a requested locus, `OTHER_LOCUS` for an unrequested panel locus, `DECOY` for an off-panel winner, `NO_MARKER` for no indexed hits, or `AMBIGUOUS` for insufficient separation or signal. |
| `score` | Best weighted marker vote total for this fragment. This raw value uses a different scale from the genotype score. |
| `margin` | Best minus second-best vote total. Among fragments with hits, a margin below 0.49 or a best score below 1 yields `AMBIGUOUS`. |

### four_field.tsv

Only `--fields 4` produces this table, including in `--calls-only` mode. Each row describes one gene with an initial coding call. A default run with the same prefix removes a stale fourth-field table.

| Column | Meaning |
|---|---|
| `gene`, `coding_allele_1`, `coding_allele_2` | Locus and original representatives before genomic refinement. |
| `genomic_records` | Matching records loaded across the coding groups. This can be zero if no locus passed the intron check. |
| `intron_fragments`, `covered_intron_markers`, `indexed_intron_markers` | Same control counts as in the marker evidence table. |
| `dosage_sites`, `long_sites` | Local likelihood constraints and diagnostic contrasts with a selected long window. Overlapping windows can be correlated. |
| `extended_sites` | Subset of `long_sites` using 101, 121 or 149 bases. |
| `phase_blocks`, `phase_conflicts` | Consistent genomic blocks used for comparison and contradictory blocks discarded. |
| `candidate_pairs` | Genotypes before filtering, including single-type hypotheses. |
| `tested_pairs` | Genotypes eligible after minor support, dosage and phase filtering. |
| `reselected` | 1 if constraints changed the leader after the minor support filter, 0 if unchanged, blank if no eligible pair. A new leader can still be unresolved. |
| `retained_pairs` | Number that the best-scoring genotype could not exclude, including the leader. Zero means no eligible pair remained or no comparison was possible. |
| `informative_fragments` | Fragments with a discriminating genomic site and compatible observed markers. |
| `best_explained` | Number of these fragments compatible with at least one member of the best genotype. A high count alone cannot resolve a tie. |
| `retained_alleles` | Union of genomic allele names in the retained genotypes. The comma-separated list does not imply that every combination is compatible. |
| `result` | `RESOLVED` for a fully extended call, `PARTIAL` for one extended slot, `UNRESOLVED` for inconclusive votes, `NO_COVERAGE` for no usable variant observations, or `NO_CONTRAST` if the genomic candidates cannot be compared. |

`DOSAGE_CONFLICT` means no pair survived the joint constraints. The coding call is retained. The intron check can also return `NO_GENOMIC_REFERENCE`, `NO_INTRON_CONTROLS` or `LOW_INTRON_SUPPORT` before genotype comparisons. The calls table prefixes these result codes with `FOUR_FIELD_`. An additional `FOUR_FIELD_CONDITIONAL` highlights a fourth-field result when the original coding fit carried `AMBIGUOUS_TYPE`. Check the coding alternatives before using the longer name.

### metrics.json

| Key | Meaning |
|---|---|
| `sample`, `genes`, `version` | Sample label, requested gene list and Evapipe version. |
| `coding_phase` | Per-gene counts of coherent coding marker blocks (`blocks`) and discarded blocks (`conflicts`) during ambiguous pair review. |
| `coding_pair_tests` | Candidate combination counts by gene when coding signatures were available. |
| `fields` | Requested maximum resolution, 3 or 4. |
| `four_field` | In four-field mode, per-locus `results`, intron-check `fallback` reasons and `maximum_reported_fields` observed anywhere in the sample. |
| `signal_exons.<gene>`, `intron_fragments.<gene>`, `covered_intron_markers.<gene>`, `indexed_intron_markers.<gene>` | Assigned exon labels and the intron control counts defined in the marker table, where available. |
| `pairs` | All input fragments, including ambiguous and decoy fragments. For single-end input this counts reads. |
| `matched`, `assigned.<gene>` | Number assigned to any panel locus and its per-locus breakdown. Includes `OTHER_LOCUS`. Per-gene keys such as `assigned.A` are literal JSON keys. |
| `reference` | Array of input reference records with filenames, SHA-256 checksums, decoy indicators and available provenance. |
| `imgt_version`, `imgt_commit`, `genomic` | Reference release (`unknown` if unavailable), optional source commit and optional genomic reference metadata. |
| `scan_seconds`, `total_seconds` | Elapsed seconds through lane scanning and through genotype fitting and staged assignment output, respectively. Total includes scanning and excludes indexing and final replacement of existing files. |

### Reading allele support

The columns `unique_reads_1` and `unique_reads_2` follow the original coding allele order. A paired-end fragment counts once, even when both mates support it. For a standard pair the fragment needs at least two matching markers, at least one distinguishing marker in jointly typed sequence, no diagnostic marker for the opposite allele, and a stronger match than any competing called locus or decoy. The `UNIQUE` evidence row records these counts. The `FINAL` comparison and `minor_fraction` permit a majority of conflicting markers, so they can differ. Empty fields indicate no measurable two-allele contrast, including single-type calls. A measured zero is reported as 0.

These are relative to the reported pair. They do not measure uniqueness across the entire reference database, deduplicate PCR products or resolve all subtypes. Check the corresponding candidate comparisons in the evidence table when evaluating a specific substitution.

## Genotyping method

1. **Fragment assignment.** Evapipe reads both mates together and scans for canonical 25-mers. Windows break at bases with quality below Q15. Each marker counts once per fragment, and markers shared by multiple loci have lower weight. Competing loci and decoys can prevent a fragment from being assigned.
2. **Candidate fitting.** The fitter normalizes support across covered blocks to limit the impact of uneven amplification. Non-overlapping polymorphic windows co-observed on a fragment contribute phase evidence. The native scorer fits allele pairs using linear marker support and a second fit with square-root weighting to surface lower-abundance candidates. Both fits maximize a symmetric score over unordered pairs of distinct observable profiles, including pairing a profile with itself. For equal markers the contribution is 5 times their shared vote. Different typed markers contribute 4.35 times the sum of their votes. When one is unknown, only the observed vote contributes, scaled by 4.96 or 4.35 in the sensitive fit. The sum of the two log-transformed reference record counts supplies a prior. The search skips a profile only if its upper bound cannot win, allowing the best partner to vary independently at every site and using the maximum partner prior. The optimum applies to this marker score. The fragment confirmation stage uses a limited neighborhood.
3. **Competitive fragment confirmation.** Candidate comparisons use sequence covered by both reference alleles. When testing a replacement against a fixed partner, shared flanking markers establish fragment origin independently of the tested variant. Other called HLA alleles and decoys supply competing flank evidence with the candidate-difference markers masked. The discriminating markers then supply a single vote per eligible fragment. The fitter challenges recurrent nearby subtypes and rare nearby subtypes with strongly enriched alternate markers even when the two initial fits agree. It also tests recurrent local substitutions across first-field boundaries and revisits candidates that lost their markers during locus assignment. When both members change to new alleles, the fitter rechecks the four original and proposed combinations. Each change must pass with its proposed partner. Among pairs meeting the support gate it prefers more confirmed changes and then the larger minimum evidence margin. A replacement needs at least five votes, a twofold advantage, and a lower 95% Wilson bound above one half. If the local variant is observed and its fragments tie with the fixed partner or a competing locus, the call can carry `UNPHASED_LOCAL_VARIANT`. The tied alleles are retained in `alternatives_1` or `alternatives_2`. Evapipe retains the original representative when all differentiating windows favor it by the same decision rule and a single window accounts for at least 8% of the tied fragments. Otherwise it orders unresolved candidates by reference record count, reference coverage, then allele name. This ordering does not establish phase. PCR duplicates can still contribute separate fragments.
4. **Genomic phasing.** For a comparison at any panel locus with only tied coding fragments, the supplementary index can identify the chromosome of origin using genomic sequence carried by the same pair. The scanner samples canonical 25-mers by sequence hash, excludes the primary index words and keeps each flank once per fragment. An anchor must occur in both candidate groups and be absent from the fixed partner and other indexed genes. Only coding differences vote for an allele. The evidence table labels this second count with `GENOMIC/` and the partner name, or `GENOMIC/.` for a single reported type. It reuses the original fragments, so the two counts must be read separately. `GENOMIC_PHASE_SUPPORT` indicates a decisive genomic comparison. Other variants can still remain ambiguous.
5. **Candidate completion.** A new second allele from the sensitive fit needs at least five distinguishable fragments and an 8% share. Accessory DRB3, DRB4 and DRB5 share up to two reported allele slots, including two alleles at one locus. Comparable strong support at all three can flag an unresolved mixture. For ambiguous coding groups or disagreement between fits, the fitter reopens up to eight distinct profiles per slot with the same typed span as the current allele. Both slots can change. The current pair stays in the search. Alternatives with fewer marker mismatches to the closer haplotype in each block receive priority. A replacement cannot increase the combined mismatch count. The native fragment scorer evaluates complete signatures against competing loci and decoys. A new pair must improve explained fragments and reduce discordant fragments by at least five each. A new two-type combination needs at least five exclusive fragments per member and an 8% minor share. Each change must also win an anchored comparison against the original allele with the proposed partner.
6. **Final review across loci.** All candidate updates enter one sample background. Standard pairs compete against the other final calls and decoys. The fitter withdraws a minor allele below five supporting fragments or 3% of pair support and repeats competition until stable. Across the panel a separate check asks whether one final profile explains the complete set of observed coding markers on a fragment. A standard match needs two or more markers and must beat every other locus and decoy in the background. Weak combinations are flagged. The fitter computes exclusive support against the final background and annotates unexpected DRB1 linkage without removing a call for linkage alone.
7. **Resolution.** Both modes use the same reviewed coding calls. Only `--fields 4` invokes the genomic subtype model described above. After genomic splitting, Evapipe rechecks DRB linkage and flags excess accessory types without dropping them.

The method targets reference-based coding-region typing for amplicon data. Novel alleles, four-field noncoding differences, and copy-number changes require independent validation. Example results and evaluation details are available in [BENCHMARK.md](BENCHMARK.md).
