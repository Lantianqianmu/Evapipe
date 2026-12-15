# Evapipe 1.0.0

Evapipe calls HLA alleles from fragmented genomic DNA amplicons or spliced cDNA. The default panel covers A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4 and DRB5. See the [genotyping method](method.html) for the scoring model and fourth-field refinement.

## System requirements and installation

Use Linux x86-64 with Python 3.11 or newer, Make, a C++17 compiler and zlib development headers. From the repository root run `make` and add the checkout to your PATH.

```bash
make
export PATH="$PWD:$PATH"
evapipe -v
```

The [Makefile](Makefile) builds the k-mer scanner from [markers.cpp](src/markers.cpp), [dense.hpp](src/dense.hpp) and [genomic.hpp](src/genomic.hpp), and the joint diploid search library from [signatures.cpp](src/signatures.cpp). Run `make test` to check the installation. A [Conda recipe](recipe/recipe.yaml) is included. Evapipe uses the [MIT license](LICENSE). Obtain the reference separately from [IPD-IMGT/HLA](https://github.com/ANHIG/IMGTHLA).

## Build a reference index

```bash
evapipe index hla_gen.fasta.zip -o index_folder
evapipe index --imgt-version 3.66.0 -o index_folder
```

Use either a local genomic archive or a release number. Omit both to download the latest release. One index contains both sequence models. Rebuild older indexes. For gDNA every valid 51-base window of the supplied continuous genomic sequence is indexed, including UTRs, complete introns, exon boundaries and the first and last possible windows. For cDNA every valid window of the supplied spliced coding sequence is indexed. Both use a one-base step. A gap, unknown base or unsequenced genomic join breaks a window. The index manifest records the number of verified starts, distinct canonical words and marker classes in each model.

The genomic archive alone does not provide the coding records and annotated boundaries. Evapipe reuses matching `hla_nuc.fasta` and `hla.dat.zip` beside the archive or downloads the missing files from the same release over HTTPS. For offline indexing keep all three files together with the official `release_version.txt` and `md5checksum.txt`. Evapipe also recognizes the original 3.66.0 files by SHA-256. For an unrecognized older archive without metadata, supply its `--imgt-version` so Evapipe can verify it against the release. Keep the resulting index directory together. Genotyping works offline.

## Genotype FASTQ reads

```bash
evapipe genotype --gdna -1 lane1_R1.fq.gz lane2_R1.fq.gz \
  -2 lane1_R2.fq.gz lane2_R2.fq.gz -i index_folder -t 2 -o output_dir
```

| Parameter | Meaning |
|---|---|
| `--gdna` | Use contiguous genomic 51-mers from every valid position of each genomic reference, including all introns, UTRs and flanking sequence. Choose exactly one library type. |
| `--cdna` | Use spliced coding 51-mers including exon junctions. Maximum resolution is three fields. |
| `-1`, `--fq1` | Paired-end R1 FASTQ files in lane order. |
| `-2`, `--fq2` | Paired-end R2 FASTQ files in matching order. Both mate lists are required for paired-end data. |
| `--fq` | One single-end FASTQ file. Use alone for read input. |
| `-i`, `--index` | Required index directory. |
| `-o`, `--output-dir` | Required output directory. Matching output files are replaced after a successful run. |
| `-s`, `--sample` | Set the sample name and prefix each filename with that name and an underscore. |
| `-g`, `--genes` | Comma-separated loci to report. All eleven by default. Other loci still compete. |
| `-t`, `--threads` | Maximum number of lanes scanned concurrently. Default 4. |
| `--fields`, `--filed` | Default 3. With `--filed 4`, Evapipe will try to call four-field alleles if possible. |
| `--frequencies` | Optional population allele-frequency TSV used only to order exact ties between equally complete coding calls. |
| `--calls-only` | Skip the per-fragment alignment file. |

FASTQ files can be plain or gzipped. A fragment means one read pair or one single-end read. Warnings about ambiguity, weak support, DRB linkage and resolution go to standard error.

The same index supports both library types. Rebuild earlier indexes before genotyping. In cDNA mode, requesting four fields issues a warning and returns coding results.

### Optional population frequencies

Supply a tab-separated file with two columns, `allele` and `frequency`. The header is optional. Give each exact coding name once, with a decimal frequency from 0 to 1 for the relevant population. A two-field frequency cannot stand in for a three-field name. Do not supply counts of IMGT records.

Only a tie in the joint fit and reference completeness can reach this step. When all tied names are present, Evapipe compares the products of the two frequencies. A single coding label is counted twice in this calculation. Missing values disable the prior for the entire tie. The program never estimates ancestry. No frequency table is bundled or enabled by default.

`AMBIGUOUS_TYPE` means that the reads and reference completeness leave multiple coding genotypes. `FREQUENCY_TIEBREAK` means that a supplied population prior narrowed the tie. Any remaining tie uses numerical field order solely to display a representative. These warnings go to standard error. The alternatives and scores stay available. A frequency preference cannot establish a fourth field.

## Output files

### alignment.tsv

One row per input fragment in lane order. Only unambiguous panel assignments enter the coding fit.

| Column | Meaning |
|---|---|
| `read_id` | First FASTQ identifier token without the leading @ or a terminal /1 or /2. |
| `locus` | Winning panel gene, or a dot when no panel gene wins. |
| `status` | ASSIGNED for a requested gene, OTHER_LOCUS for another panel gene, DECOY for a non-panel winner, NO_MARKER for zero matches, or AMBIGUOUS for insufficient separation or support. |
| `score` | Sum of distinct matching 51-mer class weights for the best locus. Each class contributes one divided by the number of competing loci containing it. Both mates together contribute each class once. |
| `margin` | Best score minus runner-up. Assignment requires exactly one common origin across all distinct matched words from the fragment. The margin is descriptive. |

### evapipe_calls.tsv

One row per requested gene. The allele slots have no parental order. A single call can reflect homozygosity or insufficient evidence for a second allele. Empty allele slots represent unresolved or absent types.

| Column | Meaning |
|---|---|
| `sample` | Supplied name or the first input filename up to the first dot. |
| `gene` | Reported HLA locus. |
| `allele_1` | First reported allele at the supported resolution. Check the alternatives before interpreting a representative as unique. |
| `allele_2` | Second distinct allele when supported. |
| `coding_allele_1` | First coding call before genomic subtype refinement. |
| `coding_allele_2` | Second coding call. This can remain empty when one coding type splits into two genomic subtypes. |
| `score` | 100 times the number of assigned fragments compatible with at least one selected profile divided by all fragments assigned to this gene. Each fragment counts once. The fit can use inferred background at missing reference positions. A value of 0 accompanies an absent call. This percentage is not a probability of correctness. |
| `unique_reads_1` | Number of fragments compatible with the first profile and carrying a discriminating marker observed in its actual reference at a position known in both references. The second profile must lack that marker. |
| `unique_reads_2` | The reciprocal count for the second coding profile. Both columns are blank without two distinct coding calls. Zero means no qualifying fragment. |

The counts compare the two coding types in the reported pair. They cannot establish that one subtype wins over every alternative. PCR copies can count separately. Low counts warrant review and cannot identify contamination by themselves.

### alternative_calls.tsv

Each row contains `sample`, `gene`, `allele_1`, `allele_2`, `score` and `basis`. The first four columns identify the sample, locus and an alternative genotype. A header alone means no alternatives were retained.

| Basis | Meaning of score |
|---|---|
| `coding_tie` | An unresolved genotype with the same joint fit, reference completeness and any applicable prior. Its score equals the representative’s explained percentage. |
| `coding_incomplete` | Same joint fit and percentage, with more missing reference windows than the representative. |
| `coding_frequency` | Same joint fit, percentage and reference completeness. The alternative has a lower population frequency product in the supplied table. |
| `genomic` | A retained genomic combination. Its score is the percentage of informative genomic fragments compatible with either member, counting each fragment once. Compare only within the same gene and genomic analysis. |

The fit compares both chromosomes simultaneously. Equal displayed scores can also arise from rounding. A `TIES_TRUNCATED` warning means the physical-pair buffer reached its limit of 65,536 entries. Frequency ordering is disabled in that case.

### metrics.json

`version` identifies the software. `imgt_version` comes from the index manifest. `total_seconds` measures elapsed genotyping time from input validation through preparation of the tables, excluding index construction and final file publication.
