# Reproduction notes

Run from a clean copy of this directory on Linux x86-64 with Python 3.12, g++, make, curl, unzip, gzip, coreutils, and zlib development headers. Allow roughly 20 GB of free disk and at least 10 GB RAM. The driver regenerates the result tables in place. Keep a separate checkout if comparing changes.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
bash run.sh > study.log 2>&1
```

The analyses were run in stages. The combined shell driver was syntax checked, and the digest checks and result assertions were run separately. A fresh end-to-end download and rerun of this assembled driver has not been tested. The driver builds minimap2 2.28 and downloads DIAMOND 2.1.11. ENA sometimes returned HTTP 503 and incomplete byte ranges. Re-running the downloader reuses completed chunks and resumes partial chunks. A digest failure should be investigated before comparing results. Raw reads and intermediate alignments are excluded from the repository.

## Data

| Species | Somatic NCBI assembly | Germline NCBI assembly |
|---|---|---|
| Oxytricha trifallax JRB310 | GCA_000295675.1 | GCA_000711775.1 |
| Tetmemena sp. | GCA_001273295.2 | GCA_027382625.1 |
| Euplotes woodruffi | GCA_027382605.1 | GCA_027382585.1 |

[Assembly digests](assemblies.sha256) cover the unzipped FASTA files. The Oxytricha coding annotation is the GFF for the somatic assembly.

| Source | Runs | Use |
|---|---|---|
| [PRJNA74629](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA74629) | SRR578165, SRR578166 | MAC discovery and additional Illumina support |
| [PRJNA352762](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA352762) | SRR5003590 | MAC multi-pass PacBio support |
| [PRJNA194431](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA194431) | SRR1013484, SRR1013495 | MIC Illumina |
| [PRJNA1256897](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1256897) | SRR33790091 | MIC Nanopore |
| [Template RNA time course](https://pmc.ncbi.nlm.nih.gov/articles/PMC5513065/) | SRR3937961–66 | First 440,000 first mates per library |

[prefixes.txt](prefixes.txt) and [additional.txt](additional.txt) record the SRR number with file index, count of compressed 20,000,000-byte chunks, complete FASTQ record count, bases, SHA-256 of compressed prefix, and endpoint IDs. In total, 20,229,932 DNA records (2,815,301,936 bases) and 2,640,000 RNA records were screened. Mates and PacBio passes are separate records. These convenience samples are not random. Coverage depends on run order, chromosome copy number, sequence, and mapping filters. Runs with the same strain designation can differ in culture history and nuclear purity. Some sequencing runs contributed to the reference assemblies. Neither independent pedigrees nor biological replication should be inferred.

## Reconstruction

Sample every twelfth MAC 25-mer and keep unique exact matches on both genomes in either orientation. Group consecutive matches on one diagonal into runs of two anchors or more. Require ≥90% of supported anchor mass on one MIC scaffold, ≥12 anchors there, approximate support ≥25% and span ≥65% of the MAC contig. For the join screen require ≥65% of sampled MAC words to be unique in the MAC. Merge nearby runs on the same diagonal. Between adjacent pieces, minimize mismatches over the transition, requiring an exact shared repeat of 2–20 nt, compatible anchor positions, and 50 bases of usable flank per side. Exclude the repeat and allow at most 10 differences in the flanks. See [joins.py](joins.py) for gap, distance, and ambiguity filters. Short pieces can be missed. The calls describe a selected subset of assembly transitions.

[corrected.py](corrected.py) resamples MIC scaffolds 3,000 times, preserving within-scaffold clustering. [enrichment.py](enrichment.py) uses 5,000 draws for the near–far comparison before deduplication. [rescue.py](rescue.py) finds the longest exact tract spanning each differing base on either strand of the same MIC scaffold, seeded with every overlapping 15-mer. It repeats the search with either unused nucleotide. [genome.cpp](genome.cpp) checks centered exact 31-mers on both complete assemblies. A match gives a possible alternative even if the sequence is duplicated. Short tracts do not specify an unambiguous donor. [tracts.py](tracts.py) extends the original assignment into both ends of the alternative to measure possible pointers. [verify.sh](verify.sh) searches the primary raw prefixes for the tract plus ten bases on each side and collapses identical read IDs.

## Reads and linkage

* Primary alignments require mapping quality ≥30 and ≥75 aligned query bases. Ends are trimmed by six bases and calls within two bases of an alignment gap are omitted. The main Illumina files include constant quality strings. Stored qualities are removed and no per-base quality likelihood is claimed. Mates map separately. The MIC target prefilter requires a 19-mer from within approximately 110 bases of a target before whole-assembly mapping. Reads from the additional SRR1013495 mate were mapped without this prefilter.
* [evidence.py](evidence.py) uses one observation per read ID after resolving mate conflicts and then collapses duplicate file/start/strand keys. These are approximate molecule counts. Same-read linkage requires both sites on one alignment. [competition.sh](competition.sh) realigns selected MIC reads to the MAC. A strict MIC observation requires the aligned query length to exceed the alternative by ≥15 bases and ≥10% of the query length. An unmapped MAC comparison has length zero. This conservative proxy favors reads overlapping discarded sequence, with a corresponding loss of power. It is not a test of nuclear purity.
* Discover biallelic markers on ungapped somatic reads with ≥2 observations per allele, minor count ≥25% of the major count, and third count ≤1. Compare pairs 10–80 bases apart, either within one flank or across the repeat. The complementary pair with the largest total support defines h1 and h2. Require ≥2 observations for each. Bins use distance divided by 10 and depth divided by 4, both rounded down, with depths ≥36 pooled. The matched expectation sums within-flank frequencies over eligible across-join pairs.
* PacBio base consensus requires ≥3 subread observations and ≥80% agreement within an SRR molecule ID. Both positions must reach consensus within the same molecule for replication. The RNA counts are exact 31-mer occurrences on either strand with the MAC context held constant, swapping only the center base. Neighboring variants bias this test against the MIC version. Counts from nearby positions can represent the same read.

## Comparative analysis

Use the longest uninterrupted translation among six frames per MAC contig ≥450 nt, with ≥100 amino acids, genetic code 6 for Oxytricha and Tetmemena and 10 for Euplotes. These are protein proxies. Introns, alternative frames, and programmed frameshifts can truncate them. DIAMOND reciprocal top hits use E ≤ 1e−9 with a forward alignment ≥80 residues and ≥30% identity. The stricter annotation subset requires the central 80% of the Oxytricha tract in an annotated CDS translation, alignment length ≥70% of the longer tract, and reported runner-up/top score ratio <0.9 in each relevant search. Missing runner-up scores count as zero.

An order change means a strand flip or backward displacement over 50 bases, and a forward gap means at least 10 additional MIC bases between same-strand runs. The adjusted regression includes logs of alignment length and both contig lengths, fractions of support, uniqueness, and span for each species, and their squares. Intervals use a scaffold-clustered sandwich estimator. Three-way reciprocal matches use pairwise local BLOSUM62 alignments anchored on shared Euplotes residues, requiring ≥80 shared positions. Average the signed difference in mismatch fractions per trio, giving each trio equal weight. Intervals use a paired Student t approach. Gap counts can reflect assembly quality and locus length. Analyses are exploratory with no multiplicity correction.

## Table key

All base coordinates are zero-based. Intervals use an exclusive stop except for alt_first and alt_last, which identify actual endpoint bases. Internal k and s are one-based MAC and MIC FASTA record numbers. Join numbers are zero-based row indices in regenerated joins.tsv.

* **variants.csv** uses x and y for MAC and MIC coordinates. Mmac and Mmic count the two bases in the primary somatic reads. Gmac and Gmic count them in the primary nominal germline data. specific_M and specific_G use the stricter MIC filter including the additional mate. rep and pb indicate additional somatic Illumina and PacBio evidence. length gives the longest alternative match (zero below 15). ctl1 and ctl2 are the corresponding control lengths.
* **markers.csv** uses x and u for the MAC pair and y and v for the MIC pair. h1–h4 give combinations in somatic orientation. M, G, S, rep, and pb indicate primary MAC, nominal MIC, stricter MIC, additional MAC, and PacBio support respectively.
* **comparison.csv** uses O, T, and E for species and 2 for the two-anchor minimum. The full orthologs.csv with sensitivity filters regenerates locally. **genome.csv** uses zero-based variants.csv row numbers and one-based FASTA indices.
