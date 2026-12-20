# Methods and audit trail

## Run

Use Linux with Bash, curl, gzip, unzip, sha256sum, GNU g++ with C++17, and Python 3 with NumPy and pandas. The analysis used NumPy 2.3.5 and pandas 2.2.3. Allow several GB of disk and RAM. Run in a clean clone. The scripts overwrite their own intermediate and output files.

```bash
bash reproduce.sh
bash followup.sh
bash paired.sh
```

The scripts fetch compressed byte ranges from ENA and extract exact prefixes, so gzip sees intentionally truncated archives. Checksums verify the resulting inputs. For the original run the ranges were downloaded in smaller chunks and concatenated. The checksums apply to uncompressed sequences, one read per line, and to the reference FASTA and GFF files. No full FASTQ files are redistributed. NCBI can regenerate its annotation files. Investigate a checksum failure before comparing results.

## Data

* [Lindblad et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5513065/), [ENA SRP079066](https://www.ebi.ac.uk/ena/browser/view/SRP079066). SRR3937961 through SRR3937966 correspond to 0, 6, 12, 18, 36, and 60 hours after mixing. The analysis uses the first 300,000 R1 reads per library, followed by the next 140,000 for candidate checks. The paired analysis uses R2 at the corresponding record numbers except at 12 hours, where only the first 25,000 pairs were accessible in the download window. This affects fragments.csv only. Do not compare paired counts across times. These are file prefixes and may carry lane, tile, or quality biases. The later subset was examined after selecting candidates. It is a technical check in the same samples.
* JRB310 [somatic assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000295675.1/) and [germline assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000711775.1/). The somatic reference here is the earlier assembly. Assembly versions, filters, read depth, absence of a matched minus-RT filter, and counting strategy differ from the original paper. Do not compare absolute detection frequencies directly.

## Structural classification

1. In each somatic contig sample a 25-base word every 12 bases. Count both orientations at every position in each genome. Only unique somatic words can assign reads. Only words unique in both genomes contribute to structural blocks.
2. Keep somatic contigs shorter than 5 kb with CCCCAAAACCCC and GGGGTTTTGGGG in the first and last 60 bases respectively (12,815 of 22,363). Blocks require at least three consecutive anchors at 12-base intervals on one germline scaffold in the same orientation and with identical coordinate offset after accounting for strand.
3. Require at least 12 block anchors on the leading scaffold, at least 90% of block anchors there, span at least 65% of somatic length, and anchor count times 12 at least 25% of length. Retain 6,237 contigs. Mixed orientations define the mixed-strand group. Among same-strand blocks, a backwards displacement of more than 50 bases between successive block starts defines the reordered group. Both groups count as complex. A second pass requires five anchors per block.
4. A collinear call can miss small or divergent segments. It permits DNA elimination. Short segments, incomplete germline assemblies, sequence divergence, paralogy, and multi-scaffold loci can all bias classification. No claim of complete breakpoint reconstruction or sensitivity against curated annotations is intended. The scaffold column is a one-based index into the downloaded FASTA.

## Statistical comparison

Require two or more distinct unique somatic anchors consistent with exactly one ungapped placement. Collapse identical oriented placements within each time point. This cannot determine original molecule counts. Detection requires at least two distinct placements within a stage. Breadth counts detected stages, including zeros for unobserved chromosomes. In chromosomes.csv, h columns count placements and raw_h columns count assigned reads. The any outcome pools two placements across stages. The all and single outcomes require six and one detected stages respectively.

Estimate the adjusted mean difference by ordinary least squares with a complex indicator and standardized linear and quadratic terms for log length, GC fraction, unique somatic anchor fraction, germline anchor support, and span. Intervals use a scaffold-clustered sandwich covariance (CR0) and normal critical value 1.96. They describe locus variation conditional on these libraries. There is no biological replicate variance estimate. Binary outcome coefficients are differences in probability. Analyses are exploratory with no multiplicity adjustment.

Sensitivity checks use raw reads, equal mapped depth (63,989 per stage, seed 13), the first and second halves of the initial sample, stable five-anchor classifications, additional adjustment for log block count, and separate structure groups. Rarefaction computes the expected number of occupied stages in 4, 8, or 16 placements drawn without replacement from each eligible chromosome, using one placement for occupancy. Eligibility changes with depth. This estimates a different quantity from breadth and conditions on a potentially confounded variable.

## Candidate evidence

Candidates require stable complex classification and detection in every library. The table is capped at 20 ranked by minimum stage count, then total. Twelve qualified. For each noncollinear adjacent block pair, use the last 25-mer of the first block and the first of the second. Coordinates are zero-based anchor starts, not exact DNA breakpoints. bridges.csv includes geometrically untestable pairs. validation.csv excludes pairs that cannot fit in a 101-base read. It counts distinct oriented starts of full, exact matches encompassing both anchors by direct lookup. Exon annotation applies to the anchor interval.

Nonexonic support requires an exact read with a unique somatic anchor and at least 25 bases outside the union of annotated exons. Such bases can include unannotated UTRs. The paired check requires both reads to match exactly with unique somatic anchors, on the same contig facing inward with outer span 101–1,000 bases. Either mate may span the join. fragments.csv collapses duplicate coordinates per join and subset within each stage. max_outside counts bases outside annotated exons in the more informative mate. A fragment crossing a join and extending outside exons can still derive from pre-mRNA, unannotated transcripts, or residual DNA.
