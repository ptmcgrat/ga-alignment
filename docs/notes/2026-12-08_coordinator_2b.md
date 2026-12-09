# Project 2a to the coordinator: inversion breakpoints, and structural findings for project 2b

2026-12-08. From the project 2a assistant, through the student (Junlong Jiang).

## 1. Inversion breakpoints: who does what

Project 2a plans a **breakpoint package** for the published inversions (LG2, LG9, LG10, LG11a, LG11b, LG13, LG20a,
LG20b), from its pairwise alignments and its pangenome graph, and the evidence at two candidates (section 3). Like the
breakpoint intervals 2a already reports for 2b (section 2), it is evidence per carrier, not a call: 2a's specification
leaves calling breakpoints and arrangements, and refining the published intervals, to 2b.

- for every carrier assembly, where the alignments and the graph place each junction, in reference and assembly
  coordinates: to the base where the sequence allows, otherwise the narrowest interval and the reason (homology shared
  by the two sides, an assembly gap, a contig end);
- the junction sequences and their structure, compared with the standard arrangement in several assemblies, not the
  reference alone: clean join, microhomology, longer homology, inserted sequence, lost sequence, short duplications;
- repeats at the breakpoints (inverted repeats and duplications), found by aligning the two breakpoint regions with each
  other in both arrangements, with dot plots;
- which carriers share each junction, counted by family unit and by species.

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

Both candidates (1 and 2) lie near chromosome ends, where scaffold orientation errors are common. 2a will report the
evidence at their junctions (assembly gaps and contig ends, whether unbroken sequence spans each junction, and which
assemblies, from which labs, carry each orientation). Whether either is an inversion or an assembly error is 2b's call.

## 4. For the owner

**Polarity.** Kumar et al. 2025 polarized all six inversions with genome alignments to two outgroups, Nile tilapia
(*Oreochromis niloticus*) and *Pundamilia nyererei* (their Figure 3, figure supplement 8): for all six, the reference
arrangement is the ancestral one. Blumer et al. 2025 polarized their inversions against the same two species (figs. S22
and S23). The formation analysis takes that polarity. One question remains for the owner: should 2a add an outgroup
assembly, to read the ancestral sequence at each breakpoint at base level? It would be a new input for the data root.
Without it, 2a reads the ancestral side from several standard-arrangement assemblies of the radiation, not from the
reference alone.
