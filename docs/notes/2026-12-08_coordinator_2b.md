# Project 2a to the coordinator: inversion breakpoints, and structural findings for project 2b

2026-12-08. From the project 2a assistant, through the student (Junlong Jiang).

## 1. Inversion breakpoints: who does what

Project 2a plans a **breakpoint package** for the published inversions (LG2, LG9, LG10, LG11a, LG11b, LG13, LG20a,
LG20b) and two candidates (section 3), from its pairwise alignments and its pangenome graph. It extends the breakpoint
intervals 2a already reports for 2b (section 2):

- both breakpoints of each inversion in every carrier assembly, at base level, in reference and assembly coordinates;
- the junction sequences and their structure (blunt, microhomology, inserted or deleted sequence);
- repeats spanning the breakpoints (inverted repeats and duplications, found by aligning the two breakpoint flanks to
  each other), and dot plots.

Explaining **how** the inversions formed is 2b's subject. Could 2b say:

- (a) whether it is already doing breakpoint work that this should align with; and
- (b) whether it will interpret the package itself, or would rather 2a carry the formation analysis further (mechanism,
  regional features, the order of events in the double inversions)?

## 2. What 2a's graph already shows at the breakpoints

Breakpoint intervals shared by the carriers, in the reference's (`MZ_NMK2024a`) coordinates, from 2a's graph checks:

- 20a's first breakpoint lies within the same 9 bp (19,616,377-19,616,386) in 13 assemblies of six species, the two RC
  among them (published interval 7.1 kb).
- LG2's breakpoints lie within 8 bp and 64 bp, and LG10's second within 481 bp, across the three YH.
- In both double inversions the two units share their middle breakpoint (Kumar et al. 2025: 11a/11b at
  18,425,177-18,425,215; 20a/20b at 29,682,528-29,698,815). RC carries 20a alone (Kumar et al.'s states) and shares
  20a's first junction with the double carriers. This suggests 20a formed once and first, and 20b arose later in a 20a
  carrier, breaking again at the same site.
- LG9's first breakpoint differs by species: DT 14.51-14.61 Mb, MC 14.83-14.85 Mb, AS 14.88-14.97 Mb, YH 14.92-14.96
  Mb; the three CV share none.

## 3. Structural findings from 2a's alignments

1. **LG15, about 42.1-42.9 Mb.** 23 assemblies align inverted against the reference; only `MZ_UMD2025` agrees with the
   reference. Either the reference carries a rare arrangement (its sibling `MZ_NMetZ` does not share it), or the two
   reference-grade M. zebra assemblies share an orientation error.
2. **LG22, about 32.2-38 Mb (about 6 Mb).** Inverted in `YH_YH1m`, `YH_YH7f` and `MZ_UMD2025`, not in `YH_YH2f` or the
   other assemblies. A candidate unpublished inversion, polymorphic within YH.
3. **`AS_Sanger`'s LG16 and LG22 are stored reverse-complemented.** This is an assembly convention, not biology; its
   twin assembly of the same fish (`AS_SAMEA123396442`) is not reversed.
4. `CV_CV2f` and `MC_MC3m` have 20a/20b unresolved in the graph, although their pairwise alignments show them inverted.

Both candidates (1 and 2) lie near chromosome ends, where scaffold orientation errors are common; 2a will check them
before treating either as an inversion.

## 4. For the owner

**Polarity.** Should the formation analysis take the papers' polarity (the standard arrangement as ancestral; Blumer et
al. 2025: chr 2, 10 and 13 arose within the deep benthics; chr 9, 11 and 20 are shared by Diplotaxodon and most
benthics), or add an outgroup assembly such as Nile tilapia? An outgroup would be a new input for the data root.
