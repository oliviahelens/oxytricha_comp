# Does genome scrambling predict when Oxytricha template RNA is detected?

**Exploratory result.** In 6,237 somatic chromosomes with usable germline maps, the estimated difference was **+0.080 developmental stages** for rearranged chromosomes (95% interval −0.023 to +0.182). The data leave room for a small effect. The strongest lead is a locus where paired reads connect two different rearranged joins, separately, to an unspliced intron.

## Why ask this?

Oxytricha builds a new somatic genome from its germline genome after mating. Some stretches of DNA must be reordered or inverted. An RNA copy of the parental somatic chromosome could supply information about the correct order. If more demanding rearrangements require a broader window of RNA availability, RNA corresponding to those chromosomes might appear at more developmental stages.

[Nowacki et al.](https://doi.org/10.1038/nature06452) established RNA-guided rearrangement. [Fang et al.](https://pubmed.ncbi.nlm.nih.gov/23217708/) showed inherited retention after small-RNA intervention. [Lindblad et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5513065/) already compared features of chromosomes detected at one versus all stages. This reanalysis estimates a contrast across the entire detection range, controls for several features affecting detectability, and asks what individual fragments support. It does not establish a new editor, RNA lifetime, or transmission between generations.

## Genome-wide test

I used equal-sized prefixes of six public template RNA libraries spanning 0–60 hours, with 300,000 first mates per stage for the primary comparison. The somatic and germline assemblies were compared independently of RNA abundance. Among the eligible chromosomes, 417 had mixed orientations, 248 showed changes in order, and 5,572 appeared collinear. A stage counted if at least two distinct oriented read placements were detected.

![Adjusted differences in detection across stages](breadth.svg)

The raw averages were 0.708 versus 0.599 stages out of six. Adjustment for length, GC content, mappability, and germline support reduced the gap. Every breadth interval shown crosses zero. Sequencing sensitivity is a major limitation. Most chromosomes have no detections under these filters, and only 63,989 of the 300,000 reads at 18 hours could be assigned, compared with 230,608 at 0 hours.

At a fixed eight placements per eligible chromosome the estimated difference was +0.133 stages (95% interval +0.003 to +0.264). The four- and sixteen-placement intervals include zero. These secondary analyses changed the eligible set and tested several thresholds. I would not interpret the eight-placement result as a discovery.

## Which reads are informative?

1. [Twelve chromosomes](candidates.csv) had consistent complex structure calls and RNA detections at all six stages.
2. Of 26 candidate joins, 16 could fit within a 101-base read. [Five joins on four chromosomes](validation.csv) had exact read support in both the original and a disjoint subset of 140,000 additional reads per stage. All five lie within annotated exons. Ordinary mature mRNA could produce those sequences.
3. [Paired fragments](fragments.csv) can add information about the same molecule. On **AMCR01011772.1 (Contig19853.0)**, one mate covers a rearranged join within the putative ribosomal protein L7A gene OXYTRI_02410. The other overlaps at least 25 bases of its annotated intron (bases 488–545, one-based inclusive). [Fifteen distinct coordinate pairs](intron.csv) meet this criterion, five at the first join and ten at the second. Three occur at 6 hours, one at 12, one at 36, and ten at 60. Only the first 25,000 mate pairs were available for the 12-hour check, versus 440,000 at each other stage. The counts are unsuitable for a time trend.

The first join links somatic anchors 336 and 360 to germline positions 26058 and 26956 on ARYC01006290.1. The second links 852 and 876 to 25610 and 26693. Both pairs run backwards relative to the surrounding reverse-strand alignment. Coordinates here are zero-based starts of 25-base matches. No single pair establishes both joins or a full-length molecule.

The intron argues against fully spliced L7A mRNA as the sole source of those fragments. Pre-mRNA, alternative transcripts, genomic DNA carryover, and amplification artifacts remain possible. The locus was selected after examining coverage, and the read subsets are from the same libraries. There is no evidence here that L7A protein itself mediates editing.

## Decision and next experiment using existing data

Prioritize evidence for the molecular identity of the RNA before searching for an editing enzyme. The immediate replication would use all paired reads, a version-matched curated rearrangement map, and matched minus-RT and conventional RNA controls where available. Compare intron-linked rearranged fragments with expression-, length-, and coverage-matched controls. Test the candidate list on independent samples without reranking. If conventional RNA or DNA controls explain the pattern, deprioritize it.

A separate inheritance test requires pedigreed crosses with parental somatic states, germline genotypes, and offspring rearrangement outcomes. Compare predictions from genotype alone with predictions adding parental RNA, holding out entire families. These six time points cannot identify that effect. Comparative extension to Tetmemena should first establish comparable RNA sampling and orthology. [Feng et al.](https://elifesciences.org/articles/82979) provide a starting point for comparative structure.

## Reproduce and inspect

Follow [Methods](METHODS.md). After the three shell scripts run, use `python3 intron.py` and `python3 plot.py` for the secondary locus check and figure. Inputs are public. No user data or raw reads are included.

* [Chromosome-level data](chromosomes.csv), [stage counts](stages.csv), and [model estimates](effects.csv)
* [Initial join calls](bridges.csv), [exact read check](validation.csv), and [nonexonic counts](nonexonic.csv)
* [Source study and six libraries](https://www.ebi.ac.uk/ena/browser/view/SRP079066)
