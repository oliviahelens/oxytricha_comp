# Where do apparent DNA changes in Oxytricha come from?

**Exploratory study, 19 December 2026.** We tested whether building a somatic genome leaves evidence of new bases or new combinations of germline variants. A secondary analysis compared protein conservation across three ciliates. All results use existing data. The assembly screens cover the six specified assemblies. Read validation uses samples of the public runs.

## The result worth following up

Apparent substitutions were **2.67 times as frequent** near joins where DNA segments changed order or orientation. After excluding sites where a different tract on the same germline scaffold matched the somatic sequence exactly for at least 19 bases, the ratio was **1.06**. A method that assumes a single continuous germline segment can mistake a short piece of DNA from elsewhere for a cluster of substitutions.

![Assembly differences by join type](joins.svg)

Oxytricha has a germline micronucleus (MIC) and a working somatic macronucleus (MAC). During development, some stretches of germline DNA are retained, others are discarded, and retained fragments can change order or orientation. Short shared repeats called pointers can mark the joins. [Nowacki et al.](https://doi.org/10.1038/nature06452) showed that supplied templates can redirect assembly. Establishing that an endogenous RNA donated a particular base would require excluding alternative DNA sources and establishing direction of transfer. These samples do neither conclusively.

### A worked example

On **AMCR01017759.1**, the first reconstruction produced seven differences in one 50-base flank. Each had 57–61 supporting somatic observations. All seven lie inside a 40-base tract at MAC [1194,1234) that matches MIC scaffold ARYC01025676.1 [15702,15742) exactly, 1,245 bases from the first assignment. The alternative overlaps the original sequence by six bases on one end and seven on the other. Twenty-eight distinct somatic read IDs match the entire tract plus ten bases on each side. No sampled germline read exactly spans the alternative tract with both ten-base flanks. The match is present in the germline assembly. Its actual use during development remains an inference.

Across 49 alternative tracts, 24 had at least two bases of shared sequence at each end and at least ten bases of uninterrupted agreement with the original assignment beyond each end. Those 24 account for 67 differences. Of these tracts, 21 had an exact somatic spanning read and nine had exact spanning reads in both sample types, each in its respective genomic context. The same two flanks need not be identical between genomes. See [span_counts.csv](span_counts.csv). Some short fragments may already appear in published annotations. This is a measurement of how a reconstruction error can mimic editing, with no claim of priority for the individual fragments.

## 1. Do new bases concentrate at joins?

We found 52,953 putative joins on 8,713 MAC contigs. Among two 10-base windows on each side of each join, the first 10 bases contained 250 assembly discrepancies and bases 31–40 contained 254. The ratio was 0.98 (95% scaffold bootstrap interval 0.79–1.23). Exact anchors and minimum-mismatch breakpoint selection can suppress changes near joins. This screen cannot rule out a real local effect.

After assigning any overlapping site to its nearest join, 1,208 distinct MAC positions differed. Three discrepancies had appeared in two windows. We divided unique positions by the original number of joins in each class, keeping the denominators fixed during alternative-source filtering.

| Alternative tract length excluded | Reordered or inverted, 1,194 joins | Other, 51,759 joins | Rate ratio (95% bootstrap interval) |
|---|---:|---:|---:|
| None | 70 | 1,138 | 2.67 (1.51–4.08) |
| ≥19 | 26 | 1,060 | 1.06 (0.55–1.68) |
| ≥21 | 29 | 1,069 | 1.18 (0.61–1.86) |
| ≥25 | 32 | 1,087 | 1.28 (0.67–2.03) |

Counting joins with any discrepancy instead of individual bases gave ratios of 1.91 before and 1.28 after the 19-base filter. The two unused bases at each site served as artificial substitutions. Only two of those 2,416 controls found a 19-base alternative, compared with 122 of 1,208 observed bases. This control measures sequence specificity. Duplications and incomplete fragment maps remain plausible explanations. The thresholds were explored after seeing the data. Intervals resample whole MIC scaffolds and do not account for choosing analyses after inspection.

### Read and RNA evidence

| Filter | Sites remaining |
|---|---:|
| Distinct assembly differences | 1,208 |
| At least three primary MAC observations of the MAC base | 827 |
| Also a read favoring the germline assembly carrying either base | 394 |
| All such informative MIC observations favor the MIC base | 203 |
| No 19-base alternative on the same scaffold | 130 |
| Unique centered MAC 31-mer and no exact copy in the whole MIC assembly | 129 |
| Exact MAC 31-mer in the sampled template RNA libraries | 15 |
| Additional somatic support and no MIC base in the sampled somatic reads | 4 |

Of the 129 residual sites, **89 had one informative germline observation, 34 had two, four had three, and two had four**. Even four independent reads from a balanced heterozygote miss one specified allele 1 time in 16. Mapping bias can make that probability higher. The last four sites had only one informative germline observation apiece, with three on the same read. See [shortlist.csv](shortlist.csv) and [variants.csv](variants.csv).

The most interesting unresolved locus is **AMCR01014699.1** (OXYTRI_05960). Bases 762, 784, and 787 appear in two Illumina somatic runs, a multi-pass PacBio molecule, and template RNA. One MIC-favoring read covers all three. A fourth difference at 739 lacks strictly informative MIC coverage. Re-aligning four long reads from the nominal germline library to this somatic chromosome gave longer somatic alignments and a nearly continuous join, even though some bases resembled the germline reference. This is consistent with an alternative somatic haplotype or mixed nuclear material. See [locus.txt](locus.txt). The other site was AMCR01021039.1 position 835. The [RNA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5513065/) used a JRB310 × JRB510 cross. RNA sequence agreement cannot establish which parent contributed a sequence or whether information moved from RNA to DNA.

## 2. Do molecules switch germline haplotypes?

We looked for two common combinations of bases on the same somatic read. A switch between parental copies could generate additional combinations. Sequencing errors, duplicated loci, and amplification artifacts can do this too.

| Marker pairs | Across a join | Inside one flank |
|---|---:|---:|
| Two complementary combinations, each seen at least twice | 313 | 586 |
| A third combination seen at least twice | 4 | 21 |
| All four combinations seen at least twice | 0 | 2 |
| At least one spanning observation with a clear MIC alignment advantage | 47 | 248 |
| Both complementary MIC combinations observed under that filter | 0 | 1 |

The four across-join observations all share one join on **AMCR01014594.1**. All four-marker reads carrying a nonreference combination in the primary sample aligned in the forward direction. One additional Illumina observation supported one extra pair combination. The multi-pass sample provided no corroborating third combination at those four pairs. A single additional read is weak evidence.

Across-join pairs were farther apart (median 45 versus 18 bases) and had lower median depth (7 versus 9). In bins of distance and read depth with both classes represented, 170 across-join pairs gave four observations versus 2.97 expected from within-flank frequencies. They share markers, so this is descriptive. No across-join pair had enough direct MIC evidence to establish both parental haplotypes. A fixed switch producing only two combinations would escape the extra-combination screen. **We cannot estimate a biological switching rate.** See [markers.csv](markers.csv) and [Lindblad et al.](https://doi.org/10.1186/s12864-019-6189-9).

## 6. Does structural complexity predict protein conservation?

Among 1,874 reciprocal protein-tract matches with usable DNA maps in Oxytricha and Tetmemena, 171 showed a reversal or order change in both species, 50 in Oxytricha alone, 23 in Tetmemena alone, and 1,630 in neither. Shared status does not imply identical breakpoints.

| Sample | Both species show scrambling | Neither does |
|---|---:|---:|
| Primary mean amino acid identity | 59.74% (171) | 55.60% (1,630) |
| Four-anchor minimum | 59.14% (140) | 55.85% (1,334) |
| Oxytricha coding annotation check, ≥70% alignment coverage, and stronger top-hit margin | 62.19% (58) | 58.27% (520) |

The primary difference was 4.14 percentage points (approximate 95% interval 1.77–6.52, clustered by Oxytricha MIC scaffold). Adjusting for alignment length, contig lengths, and mapping quality measures gave 6.52 points (4.14–8.91). This association may reflect gene function, duplication history, or which homologs we could recognize.

**The within-family comparison was less conclusive.** Among 254 trios with unequal counts of forward gaps, the species with more gaps differed from Euplotes at 0.20 percentage points more shared aligned residues on average (95% interval −0.14 to +0.55). With four-anchor runs the difference was +0.34 points (220 trios, interval +0.002 to +0.69). Only 11 trios differed in binary scrambling status. These analyses cannot demonstrate RNA buffering or reconstruct ancestral states. [Feng et al.](https://doi.org/10.7554/eLife.82979) already documented conservation of rearrangement positions. Our comparison asks about amino acid identity and relative divergence. See [comparison.csv](comparison.csv).

## Reproduce and inspect

See [METHODS.md](METHODS.md) for sources, filters, coordinate conventions, and execution. These are exploratory findings from existing data. Confirming inheritance requires matched germline, parental RNA, and descendant somatic haplotypes. The most useful computational extension would be to recover more reads that physically connect the variants to discarded DNA, starting with the two RNA-supported loci.
