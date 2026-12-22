# Alignment specification

**Project:** 2a, Alignment
**Repository:** `ga-alignment` (`github.com/ptmcgrat/ga-alignment`)
**Document version:** 0.32, 2026-12-10 (0.1: first draft from coordinator specification v0.7; 0.2: P1 downloaded and chromosome labels, from v0.8; 0.3: the first conversation starts at the briefing; working with a student; using the common library, from v0.10; 0.4, 2026-11-18: questions 1 and 2 decided by the student, to whom the owner left them; gate 0 closed; the environment; 0.5, 2026-11-19: Cactus 4.0.0; gate 1 closed; the pairwise run details; the input check; 0.6, 2026-11-20: the input check's results; the B chromosome; Kumar's assemblies by name; gate 2's answers; the pairwise order, threads and version folder; 0.7, 2026-11-24: all 28 pairwise runs, `asm5` confirmed; gate 2 closed; Kumar et al.'s Version of Record (assemblies identified; Supplementary files 2 and 4 as recorded inputs); the scoring rules for the pairwise checks; 0.8, 2026-11-24: column 11 and ambiguous bases; the published tables moved to `published/`; 0.9, 2026-11-24: the first check results; inversion calls from the flanks next to the units; breakpoints scored for YH only; column 10 and N facing N; 0.10, 2026-11-24: the pairwise checks pass; gate 3 closed; the graph settings; the graph runner; 0.11, 2026-11-25: the chromosome graph runs; the graph checks; 0.12, 2026-11-25: the graph checks' results; breakpoint intervals through overlaps; fragments as contiguous pieces; `--viz`; 0.13, 2026-11-26: the whole-genome subset graph; graph checks for whole-genome runs; 0.14, 2026-11-26: the subset graph's checks; a 10 kb breakpoint tolerance; shared breakpoint intervals reported; 0.15, 2026-11-27: the full graph's settings; gate 4; 0.16, 2026-11-30: the full graph built; its checks adapted; 0.17, 2026-11-30: the full graph checked; 0.18, 2026-11-30: gate 5; the paper plan and its priorities; the bubble variant file; 0.19, 2026-12-01: the bubble variant file written; its checks; 0.20, 2026-12-01: the RS/RD rule for nested records corrected; 0.21, 2026-12-02: the landscape tables; matplotlib; 0.22, 2026-12-02: the landscape figures; the Fig. 6 inputs confirmed; 0.23, 2026-12-02: the landscape rewritten: SV graph composition, per-allele SV classes, group-specific alleles, density, relationships; 0.24, 2026-12-03: SV units and leaves; four kinds; mismatch distances; pairs; 0.25, 2026-12-03: panel individuals; PCA by individual and by species; Fig. 6A; 0.26, 2026-12-04: Fig. 6A for four kinds with the minigraph calibration; Fig. 6B-C; 0.27, 2026-12-04: species-specific density along the genome; the paper figures 6A-C; 0.28, 2026-12-07: fixed, any and polymorphic states; deep-water groups; region tests; the catalogue; 0.29, 2026-12-08: zip 028's results recorded; priorities; inversion formation, stage 1; 0.30, 2026-12-08: stage 1 checked against the briefing and this specification; the breakpoint package (zip `030`); polarity from the papers; 0.31, 2026-12-09: zip `030`'s run discarded; the self-homology maps corrected (zip `031`); Araya et al.'s TE tests for stage 2; 0.32, 2026-12-10: the slow maps diagnosed (a 237 bp tandem satellite at LG22 32.2 Mb; minimap2's `-f`); a flaw in zip `031`'s maps (inverted repeats within one region); the candidates to run apart from the published units; synteny plots of LG15 and LG22 for discussion with the owner (zip `032`))
**Owner:** McGrath lab
**Status:** questions 1 and 2 decided (sections 4 to 6); environment ready; inputs checked; pairwise alignments done and checked; the chromosome graphs, the whole-genome subset graph and the full graph built and checked; gates 0 to 4 closed and gate 5 answered (registration waits for the coordinator's data-root folder); the bubble variant file written and checked; the landscape and Fig. 6A-C (zips `024`-`027`); group-specific density (zips `027`, `028`), results recorded (zip `029`); inversion formation: the breakpoint package (zip `030`, its maps corrected in zip `031`) running, to review, its maps to change again and the candidates to run apart (zip `033`), its interpretation after the coordinator's answer on the split with project 2b; synteny plots of LG15 and LG22 (zip `032`) for discussion with the owner; the SV analyses that need TE information wait for the repeat library

This is the single specification document of project 2a. It is always replaced whole. It records what the
coordinator specification already fixes, and the methods the project has decided. Questions 1 and 2 were left to the
student by the owner (2026-11-17); what is still open is in section 7.

---

## 0. Where the first conversation starts, and who is working

**The person working on this project is a student, supervised by the owner (the professor).** The assistant acts as a mentor
and checker: it explains, asks questions, and checks the student's understanding against the documentation and against
evidence the student pastes. The student proposes; **the owner decides.** Where a choice is the owner's, the assistant writes it
into section 7 as an open question and does not settle it.

**Read at the start of every session:** this specification and `docs/alignment_briefing.md`.

**Before the first conversation, the student uploads the reference PDFs** listed in the briefing, Part D (items 1–8 are required,
9 and 10 may follow). The assistant's first action is to list the documents it can see in the project, with the title of each, and
to ask for anything missing or unreadable. It does not go on until items 1–8 are there.

**The first conversation follows this order:**
1. The student reads Kumar et al. 2025 (the six inversions, the reference, and the alignments in their Figures S2–S7) and Quah et al.
   2025. The assistant goes through Parts A and B of the briefing with the student.
2. **Question 1:** how should the pairwise alignments and the graph be built, and how do we compare the options on a subset (briefing, Part B)?
3. **Question 2:** how will we know the alignments and the graph are right (briefing, Part C)?
4. The student writes their proposals for questions 1 and 2 into sections 6 and 7 for the owner to review.

**No installation and no alignment or graph run** until the gate 0 questions (section 4a) are answered and the owner has agreed the
plan for questions 1 and 2, unless the owner says otherwise.

Anything that needs another project goes to the coordinator (blocking items and integration requests only).

---

## 1. Purpose and scope

**Does:**
- align every assembly of the panel to the reference *M. zebra* assembly (GCF_041146795.1), pairwise;
- build the pangenome graph of all assemblies (unclipped).

**Does not:** call variants, call arrangements or breakpoints, or annotate genes. Projects 2b (Structure) and
3 (Variant finder) consume its output through the coordinator.

---

## 2. Inputs

| input | version | location | state |
|---|---|---|---|
| assemblies: one genome FASTA per panel assembly | panel P1 (25 assemblies, by accession version) | `<data root>/Genomes/<assembly_id>/<accession_version>/genome.fna.gz` (BGZF) | **downloaded 2026-10-26**: all 25 assemblies (with GFF3 for the 8 annotated), in Dropbox and on mzebra |
| repeat annotation per assembly | from project 1, panel P1 | registered output of project 1 | not yet produced |
| the panel | P1, `config/genome_panel_P1.tsv` | coordinator repository; read with `ga_common.panel` | available |
| sequence names, lengths and NCBI chromosome labels of each assembly | as fetched | `provenance.json` in the same folder | available |
| accessions of LG2, LG9, LG10, LG11, LG13, LG20 per assembly | P1, `config/panel_chromosomes_P1.tsv` | coordinator repository (generated from the downloads) | available |

- The registry holds no entries yet. Until it does, `ga_common.paths` gives the location of each assembly; the
  project never builds a data path by hand.
- The common library is `ga_common`, in the `common/` folder of the coordinator repository (`ga-coordinator`). Install and
  use it as `docs/USING_COMMON.md` in that repository describes: on mzebra,
  `pip install -e ~/GenomeAlignments/ga-coordinator/common`, or pinned to the tag `common-v0.2.1`. It finds the coordinator's
  configuration through `GA_CONFIG_DIR` or the standard location `~/GenomeAlignments/ga-coordinator/config` (Python 3.9 or newer).
- Whether the repeat annotation is an input to the alignment at all (soft-masking) is the project's decision
  (section 7).

**Naming and label cautions (observed on the P1 download; coordinator specification, section 4).**
- Sequence names are exactly as NCBI delivers them: RefSeq names (`NC_...`) for the 8 annotated assemblies,
  GenBank names (`CM...`, `OZ...`) for the others.
- NCBI's chromosome labels are the submitters'. 17 assemblies use `LG1`–`LG20`, `LG22`, `LG23`; 8 use plain
  numbers with the same set (`AC_SAMEA123396440`, `AC_SAMEA123396441`, `AC_fAstCal68`, `AS_SAMEA123396442`,
  `AS_Sanger`, `DT_SAMEA123396444`, `MZ_SAMEA123396453`, `MZ_SAMEA123396454`). That a number is the same
  chromosome as the reference's LG is a **working assumption**, not a result. Accession order is not a guide to
  labels (in `AS_Sanger`, label 9 is `NC_138960.1`, after label 23's `NC_138958.1`).
- **Length observations** (not interpreted by the coordinator; assembly completeness may explain some):
  the reference's LG2 is 48.8 Mb against 38.5–42.3 Mb in the 24 other assemblies; LG3 varies 1.8-fold across
  assemblies (58.7–105.3 Mb; reference 64.4); LG20 is only 17.8 Mb (`MC_MC3m`) and 20.3 Mb (`CV_CV2f`) against
  35–42 Mb in most, and 44.5–46.1 Mb in `DT_004f` and `CV_CV4f`; LG10 of `YH_YH2f` is 28.4 Mb against 34–42 elsewhere;
  `MZ_UMD2025` is short on LG3, LG9, LG11 and LG13. Kumar et al. 2025 describe the reference's left arm of chromosome 2
  and the highly repetitive chromosome 3 as the places where alignments of *M. zebra* genomes to it differ most. How
  chromosomes are anchored across assemblies is for this project and project 2b to decide.
- `YH_LG10Y` (the Y haplotig, held beside the panel) is at `Genomes/YH_LG10Y/h2tg000014l/`, with `genome.fna.gz` and
  `provenance.json` but no `sequence_report.jsonl` (observed 2026-11-18).
- **Input check** (`scripts/check_inputs.py`, 2026-11-19): all 26 genome files match their recorded sha256, and every sequence
  name and length matches `provenance.json`. The 150 labels in `panel_chromosomes_P1.tsv` agree with NCBI's, including the five
  LG10s the panel marks as inferred. The reference has 22 linkage groups (933.9 Mb) and 41 other sequences (28.2 Mb).
- **A B chromosome:** `MZ_UMD2025` carries, besides LG1–LG20, LG22 and LG23, a 26.7 Mb sequence labelled `B` (`CM105978.1`),
  very likely a B chromosome. Its alignments may look like rearrangements.
- **Soft-masking and gaps:** all 25 NCBI files are soft-masked (31–34% lower case); `YH_LG10Y` is not. The Georgia Tech
  assemblies carry 3–37 Mb of N (most in `CV_CV4f`, 37 Mb; `CV_CV2f`, 34 Mb; `DT_004f`, 30 Mb); the Sanger and Cambridge
  ones almost none.
- **Kumar et al.'s assemblies** (Version of Record: Supplementary file 3, Data availability): MZ_GT3.2 is `MZ_NMetZ`
  (959,221,546 bp against our 959,220,039), MZ_GT3.3 is `MZ_MZ4f`, YH_GT1.1 is `YH_YH1m` (male), YH_GT1.2 is `YH_YH2f` (female)
  and YH_GT1.3 is `YH_YH7f`: matched by total size, each within 0.4 Mb while any other pairing differs by more than 10 Mb, and by
  sex in Supplementary file 2. The Version of Record's figure captions swap the YH sexes ("YH_GT1.1f, YH_GT1.2m"); the labels
  inside its plots, version 2, the NCBI names and Supplementary file 2 all agree with the matching here.
- **The reference is GT3a, in Table S4's coordinates:** Kumar et al.'s Data availability names GCF_041146795.1 as GT3a's RefSeq
  annotation, and their Supplementary file 1 gives GT3a chromosome lengths equal to ours (LG1 45,605,991; LG3 64,350,661;
  LG9 37,905,347).
- **`YH_YH1m`'s LG9** (pairwise, 2026-11-20): reference 0–6.2 Mb lies at the start of YH's LG9 on "+", while the rest of the
  chromosome runs reversed; it belongs next to reference 6.8–9.7 Mb, which lies at the other end (YH 34.0–37.2 Mb). Kumar et
  al.'s YH_GT1.1 had it as a separate scaffold; most likely a scaffolding join with one piece reversed (flagged to project 2b).

---

## 2a. Relatedness context (coordinator specification, section 4b)

Context, not results and not a design. Sources: Malinsky et al. 2018, Blumer et al. 2025, Kumar et al. 2025; the
species table is `config/species_context.tsv` in the coordinator repository.

| code | species | ecogroup | expected inversions vs the reference (LG2, 9, 10, 11, 13, 20) |
|---|---|---|---|
| MZ | *Maylandia zebra* (reference species) | mbuna | none |
| AC | *Astatotilapia calliptera* | generalist (stands in for the ancestor) | none |
| RC | *Rhamphochromis longiceps* | Rhamphochromis (pelagic) | LG20 left arm only |
| DT | *Diplotaxodon limnothrissa* | Diplotaxodon (pelagic) | LG9, LG11, LG20 |
| CV | *Copadichromis virginalis* | utaka | LG20; LG9 and LG11 segregating |
| MC | *Mchenga conophoros* | shallow benthic | LG20; LG9 and LG11 segregating |
| YH | *Aulonocara* sp. 'chitande type north' | deep benthic (true deep clade) | all six |
| AS | *Aulonocara stuartgranti* | deep benthic | LG20; LG9 and LG11 segregating; not LG2, 10, 13 |

- **The sequences are very close:** about 0.1–0.25% average divergence between species pairs (SNP level) within a
  radiation roughly 0.4–0.8 million years old. Expect near-identical alignments broken by large rearrangements.
- **Six large inversions**, each roughly 10–20 Mb, on LG2, 9, 10, 11, 13 and 20 (LG11 and LG20 are tandem doubles).
  The table above is a literature expectation, not a result; project 2b's arrangement table holds the results.
  Pairwise alignments and the graph must be able to represent them.
- The reference carries the ancestral state of all six. Kumar et al. note an error or polymorphism in the
  reference on LG2.
- The group tree is not strictly bifurcating (extensive gene flow), so "closely related" is a group-level summary.

---

## 3. Outputs

- Contract `alignment`: PAF with the `cs` tag, each assembly against the reference (owner: this project): one PAF per
  assembly, written by minimap2 with `-c --cs` (section 4). PAF is 0-based, half-open. Exact fields are to be agreed (section 7).
- Contract `graph`: GFA, unclipped (owner: this project): Minigraph-Cactus's full graph, `--gfa full` (section 4).
- Every output names the panel version it was built from, and is registered through the coordinator.
- Location and version-folder layout of these outputs are not yet defined (coordinator section 13: where
  registered outputs live). Until the coordinator adds data-root folders for them, results stay in `~/scratch/ga-alignment`.

---

## 4. Methods

Decided by the student, to whom the owner left questions 1 and 2 (2026-11-17); the reasons are in section 6.
Fixed by the coordinator specification: pairwise alignment of every assembly to the reference; an unclipped pangenome
graph; whole genomes (decision 2026-10-26); all results in reference coordinates.

### Pairwise alignment (contract `alignment`)

- **Tool:** minimap2 2.31 (`2.31-r1302`, bioconda), one version for every PAF; the version the binary reports is recorded with
  each output.
- **Target and queries:** the reference `MZ_NMK2024a` against each of the other 24 P1 assemblies; whole genomes, sequence
  names as delivered, inputs as in section 2.
- **Settings:** base-level alignment with the `cs` tag (`-c --cs`), preset `asm5` for all 24.
- **Sensitivity check:** one `asm10` run on `YH_YH1m`, compared with its `asm5` alignment on coverage and identity per
  reference chromosome, the six inversions against Table S4 and Figures S2–S7 of Kumar et al., fragmentation near the
  breakpoints, LG3 coverage, and wall time and peak memory. If the two agree, `asm5` stands and the comparison is reported.
- **Reverse direction** (the reciprocity check): the reference aligned to `YH_YH1m` and to `AC_SAMEA123396441`.
- **Per assembly:** one PAF, plus a log of command, version, input checksums, wall time and peak memory.
- **Records kept:** minimap2's default secondary alignments (up to 5 per primary, per its README); every record is kept in the
  PAF, and statistics use primary alignments only. Whether the registered PAF is filtered is open (section 7).
- **Reference index:** built from the FASTA in each run, minimap2's default. No saved index (`-d`): a saved index fixes the
  indexing parameters (`-k`, `-w`, `-H`, `-I`) of the preset it was built with (minimap2 README), and building it takes minutes.
- **Where the PAFs go:** `~/scratch/ga-alignment/pairwise/PW_v1/<assembly_id>.<preset>.paf` (reverse runs in `reverse/`), with a
  log per run and a `manifest.tsv`, until the coordinator adds a data-root folder for them (section 3).
- **Order** (decided 2026-11-20): `YH_YH1m` with `asm5` and `asm10` side by side; then a review (gate 2, question 10, on its LG9
  records; the two presets compared) that settles the preset; then the other 23 with that preset, and the two reverse runs.
- **Runs, done:** 28 in `PW_v1`, all with exit status 0: the 24 with `asm5`, `YH_YH1m` with `asm10`, the reverse runs for
  `YH_YH1m` and `AC_SAMEA123396441`, and `YH_LG10Y`. Each took 12–24 min and 27–37 GB; a run keeps about four threads busy,
  so the bulk ran 6 at a time with 8 threads each.
- **`asm5` confirmed** for all 24 after the comparison on `YH_YH1m`: `asm10` covered 1.0 point more of the reference (2.8 on
  LG3) with a third fewer records, but its gap-compressed divergence was 0.54% against 0.47% (LG3: 0.97% against 0.72%), so
  what it adds is about 7% divergent: repeat copies rather than the same sequence in both genomes. The `asm10` PAF stays in
  `PW_v1` as the record of the check.
- **Threads:** 16 per run (`-t 16`): two runs at once for `YH_YH1m`, then six (96 threads), under `nice -n 10`, in `screen`.
  One run with 96 threads would leave most of them idle: minimap2 handles each query sequence as a unit, within batches of
  200 Mb (README, steps 2–7).
- **Looks correct**, before the other 23: minimap2 exits 0 and the log records time and peak memory; every record carries `cs`;
  all 22 linkage groups are well covered by primary blocks, except LG2's left arm and parts of LG3; the six inversions show as
  inverted blocks near their Table S4 intervals, LG11 and LG20 as doubles. (The identity criterion first written here, 99.7–99.9%,
  was wrong for the measure computed: column 10 / column 11 counts gap bases. The gap-compressed divergence, the `de` tag, is the
  measure for it: 0.47% on `YH_YH1m`.)
- **Scripts:** `scripts/align_pairwise.py` (the runs, their logs and the manifest), `scripts/paf_overview.py` (per-chromosome
  tables and block lists of one PAF), `scripts/check_pairwise.py` (the exact and accounting checks of section 5) and
  `scripts/summarize_pairwise.py` (the known-feature and measured checks), with `scripts/pafkit.py` shared by the last two.
- **Recorded inputs** (`published/`; not `data/`, which the repository's `.gitignore` keeps out because data lives
  under the data root): `kumar2025_suppfile4_breakpoints.tsv` (Kumar et al.'s Supplementary file 4, the eight
  breakpoint units) and `expected_inversions.tsv` (each assembly's expected state per unit, from their Supplementary file 2),
  each with its source file and that file's sha256.
- **`YH_LG10Y`** (the Y haplotig) is aligned too, after the 24 panel assemblies.

### Graph (contract `graph`)

- **Tool:** `cactus-pangenome` from Cactus v4.0.0 (released 2026-11-09), run under Apptainer from the release image
  `quay.io/comparative-genomics-toolkit/cactus:v4.0.0` (`~/containers/cactus_v4.0.0.sif`, sha256
  `f10a1389628d4f086e60269bf652802c00bb0aac912952742141c5a6a44daae5`). Read from the image itself (2026-11-19): its default
  configuration sets `zipAlleles="1"` and `GAFOverlapFilterExact="1"`, and every planned option is in its help texts. Its
  binaries are built for x86-64-v3, which mzebra's CPUs support. Sample names follow PanSN in 4.0.0 (`SAMPLE#HAPLOTYPE`); the
  assembly ids, none of which ends in `.N`, are used as they are.
- **Reference:** `--reference MZ_NMK2024a`; `--refContigs` lists its 22 linkage-group sequences, from its `provenance.json`;
  `--otherContig` keeps the rest; sample names are the assembly ids.
- **Outputs:** the full graph (`--gfa full`) is the `graph` deliverable. On the subset the clipped graph is also written, to
  measure what clipping would remove. Cactus's stats directory is kept with every run. `--validate` (new in 4.0.0) checks the
  output base for base against the inputs, alongside our own path check (section 5).
- **Settings** (step 4, agreed 2026-11-24): `--reference MZ_NMK2024a`; `--refContigs` with its 22 linkage groups and
  `--otherContig chrOther`, which lumps its 41 other sequences into one; `--gfa full clip` on the subset and `--gfa full` on
  the full graph (`--gfa` alone gives the clip graph); `--validate`; Cactus's default chromosome-assignment thresholds (no
  `--permissiveContigFilter`); the configuration's deletion filters as they are (`delFilter` 10 Mb, `delFilterThreshold`
  0.01, `delFilterMaxRemove` 1 Mb, `delFilterMinSupport` 2, `delFilterQuerySizeThreshold` 2; in the clip graph
  `delEdgeFilter` 10 Mb); `--viz` (agreed 2026-11-25), which adds odgi's 1-D image of each chromosome's full graph and
  changes no graph. The clip graph is written on the subset only, to measure what clipping removes and to check our
  accounting against Cactus's `clipped-by-reference-contig.tsv`.
- **Caps:** `taskset` confines a run to a CPU range; the per-step options (`--mgCores`, `--mapCores`, at most 6, `--consCores`,
  `--indexCores`, and `--maxCores`) size each job; `--maxMemory` is the ceiling `--consRetainPages auto` sizes against. In
  4.0.0, `--maxCores`, `--maxMemory` and `--maxDisk` limit what one job may request, not the run as a whole (its help). Runs
  go under `nice -n 10` in `screen`.
- **Runs:** in `GR_v1`, one folder per run holding its job store, working directory and outputs; after an interruption,
  `--restart` resumes from the job store. Chromosome runs first (LG8, LG9, LG20), from per-chromosome FASTAs chosen by the
  pairwise assignment, then one whole-genome run of the subset; `scripts/build_graph.py`.
- **The full graph** (step 6) is built from scratch, not by adding genomes to the subset graph (`--inGFA`): only the minigraph
  construction would be reused, since the alignment reruns for every genome; reusing the mappings needs `zipAlleles="0"`;
  and construction is iterative in the input genomes, so the full graph would depend on the subset's order. Whether
  `YH_LG10Y` joins the full graph is decided at step 6.
- **Settings:** documented defaults. Two candidates for change, each decided from the pairwise results and recorded in
  section 6 with its reason: `--delFilter` (the reference's LG2) and `--permissiveContigFilter` (LG3). Every option is checked
  against the installed version's own help before it is used.
- **Throttling:** `--maxCores`, `--mgCores`, `--mapCores`, `--consCores`, `--indexCores` and `--maxMemory` set explicitly.
- **Stages:** (1) the subset on LG2, LG3, LG9, LG10, LG11, LG13 and LG20 plus one control chromosome, with each assembly's
  sequences chosen from the pairwise alignments, not from labels; (2) one whole-genome run of the subset, to test Cactus's own
  chromosome assignment and measure cost at a second size; (3) all 25 assemblies in one run, built from scratch rather than
  extended from the subset graph.

### The subset

| role | id | why |
|---|---|---|
| reference | `MZ_NMK2024a` | required |
| no inversions; label test | `AC_SAMEA123396441` | one contig per chromosome; plain-number labels |
| same species | `MZ_NMetZ` and `MZ_MZ4f` | Kumar's two *M. zebra* controls (MZ_GT3.2f and GT3.3f); Figures S2–S7 apply directly |
| all six inversions | `YH_YH1m` | Kumar's YH_GT1.1m (assembly name A_spYH_male_GT1.1); LG10 noted as an X/Y mosaic |
| all six; sequence split across chromosomes | `YH_YH2f` | Kumar's YH_GT1.2f (section 2); LG10 X/X; in his Figure S4 its LG10 is split across scaffolds |
| LG20a only | `RC_006pf` | *R. longiceps*, RefSeq names |
| *Diplotaxodon* | `DT_SAMEA123396444` | inverted on 9, 11 and 20, not on 2, 10 or 13 |

The seven are reviewed first against Kumar's figures, and they are the graph's subset.

### What the graph needs from the pairwise alignments

| from the PAFs | what it decides for the graph |
|---|---|
| the reference chromosome each query sequence aligns to, unplaced scaffolds included | the sequences in each chromosome run (not the labels); a prediction of Cactus's own assignment, checked against its split log |
| sequences aligning substantially to two chromosomes | what Cactus will drop at the split; accept and report it, or raise it with 2b |
| size and position of the reference-only stretch on LG2 | whether `--delFilter`'s installed default would drop mappings there, and the value to test |
| how much of each assembly's LG3 aligns, and to what | whether any LG3 risks being called ambiguous (`--permissiveContigFilter`), and what `--otherContig` must keep |
| reference sequences outside the 22 linkage groups that receive alignments | what `--otherContig` keeps |
| each assembly's inverted blocks and large insertions | the yardsticks the graph must reproduce |
| coverage and identity per chromosome | the choice of control chromosome |

The subset's graph runs need only the subset's alignments. The full graph needs all 24 reviewed first: sequences split across
chromosomes, or LG3s at risk, can sit in assemblies outside the subset (`MC_MC3m` and `CV_CV2f` are).

### Order of work

Each step's code comes as the next numbered zip; each step ends with results sent back and reviewed. Gates (section 4a) ask
their questions before their commands.

1. **Environment** (zip `004`): conda env, Cactus image, `scripts/check_env.py`. Done 2026-11-19, with Cactus 4.0.0.
2. **Inputs** (gate 1, zip `005`; done 2026-11-19, every check passed): locate the 25 genomes and `YH_LG10Y` through `ga_common`; check names and lengths against `provenance.json`; one
   sequence table per assembly (name, length, NCBI chromosome label, role); the reference's chromosomes; Kumar's assemblies
   among the panel ids. Decides the final subset.
3. **Pairwise** (gate 2, zip `006`; done): `YH_YH1m` with `asm5` and `asm10`; then the other 23 with `asm5`, the reverse runs
   for `YH_YH1m` and `AC_SAMEA123396441`, and `YH_LG10Y`. The checks (zip `007`) follow, reviewed against Supplementary file 4
   and Figure 3's supplements 2–7, the seven first.
4. **Graph settings**, from step 3, each recorded in section 6 with its reason.
5. **Graph on the subset** (gate 3): the chromosome runs, then one whole-genome run of the subset; checks as in section 5.
6. **Full panel:** the remaining pairwise alignments (they can run during step 5), reviewed the same way; then the full graph,
   all 25 in one run; gate 4 checks; gate 5 registration, once the coordinator has added a data-root folder for the results.

**Prior art, recorded and not adopted:** Kumar et al. 2025 anchored GT3a's own scaffolds to linkage groups with minimap2 2.28
(through D-GENIES); the alignments behind their Figures S2–S7 used minimap2 2.22 with default settings, after which secondary
matches, blocks under 30% identity or under 10 kb, and contigs with under 2 Mb aligned were removed. They confirmed all six
inversions in the YH assemblies. Quah et al. 2025 built a minigraph (structural-variant) graph of 8 assemblies; the Human
Pangenome Reference Consortium used Minigraph-Cactus and PGGB at 90 haplotypes.

The plan (outputs, formats, checks) is recorded here **before any code is written**: v0.4 records it, before the first code (zip `004`).

---

## 4a. Working with a student: how the assistant behaves, and the checkpoint questions

**How the assistant behaves**
1. It treats the user as a student under the owner's supervision (section 0). It asks the question for a gate before giving the
   commands for that gate, and asks the student to paste evidence (the command, the log lines, a version or `ls` output) before
   moving on.
2. If an answer is wrong or vague, it points to the passage of the documentation or the briefing first. After a second miss it
   explains. It never lets a "yes" stand without the evidence.
3. It explains every command before the student runs it: what it does, what the output should look like, how to undo it. Scripts
   take throttling options (`--threads`, `--max-jobs`); long jobs run inside `screen` on the shared server; one person works on a
   repository at a time.
4. It never invents. If it is unsure whether an option exists or what a default is, it says so and has the student check the
   documentation of the **installed** version.
5. It records a two-line summary of the student's answers at the end of each gate, so the owner can review them.
6. Decisions that belong to the owner (the tools, the subset, the checks and when they are good enough, the output layout) go into
   section 7, not into code.

**Checkpoint questions.** The hints are what a good answer contains; the assistant does not show them before the student has tried.

*Gate 0: concepts, before any software*
1. What are the twelve columns of a PAF line, and what does the `cs` tag add? Why must it be written when the alignment is made?
   *(Query and target name, length, start, end; strand; block and mapping quality; the `cs` string lists matches, substitutions and
   indels; a tag that was not written cannot be rebuilt, and variant calling from assembly alignments needs it.)*
2. What does a pangenome graph represent that a set of pairwise PAFs against one reference does not? *(Relations between the
   non-reference assemblies, and sequence that the reference lacks, such as private insertions.)*
3. Quah et al. built their graph with minigraph. What level of variation does that represent, and what do Cactus (in Minigraph-Cactus)
   and PGGB add? *(Structural variants only; base-level alignment, so SNVs and indels too.)*
4. What does "clipped" mean in Minigraph-Cactus, what is the default, and why does our specification say unclipped? *(Unaligned
   stretches over 10 kb are removed by default; our large private insertions run to about 250 kb; the reference is never clipped.)*
5. How does an inversion appear in a PAF, and why can a single collinear alignment not describe it? *(Alignment blocks on the
   opposite strand, split at the breakpoints.)*

*Gate 1: inputs*
6. Which files do you use, where are they, and how do you locate them? *(`genome.fna.gz` under the Genomes folder by assembly id and
   accession version, through `ga_common.paths`; never a hand-built path.)*
7. What are the names of the sequences the tools will see, and how will you keep track of which reference chromosome each belongs to?
   *(RefSeq or GenBank names as received; two label styles; `provenance.json` and `config/panel_chromosomes_P1.tsv`; the
   plain-number labels are an assumption to be tested.)*
8. Which assembly is the reference, what is its accession, and what is unusual about its LG2 and LG3? *(`MZ_NMK2024a`,
   GCF_041146795.1; LG2 is 48.8 Mb against 38.5–42.3 Mb elsewhere; LG3 is repetitive and varies in length.)*

*Gate 2: running the pairwise alignment*
9. Which minimap2 preset do you use, and why? What does the documentation of the installed version say about divergence? *(Check
   the installed version; the figures differ between versions.)*
10. What does your PAF contain where an assembly carries an inversion? *(Look at it; do not assume.)*
11. How many threads, and why? How do you limit them on the shared server, and how does the job survive a lost connection? Where do
    the outputs go while the job runs? *(`-t`, the throttling flag, `screen`; scratch first, then the data root.)*

*Gate 3: the graph*
12. Which graph builder, and why? What did your comparison on the subset show? *(The numbers from the comparison, not preference.)*
13. What do `--clip` and `--filter` do (Minigraph-Cactus), or `-p`, `-s` and `-n` (PGGB)? *(Check the documentation.)*
14. How do you make the run restartable, and how do you keep memory and disk under control on a shared server? *(The builder's job
    store or per-chromosome runs; throttling.)*

*Gate 4: checking*
15. How do you check that each assembly's path in the graph reproduces its sequence? *(Compare the path-spelled sequence with the
    input; report any difference.)*
16. Which known features do you check, and what do you expect to see? *(Briefing C1: the six inversions per species, the reference's
    LG2 and LG3, the short LG20, the plain-number labels.)*
17. Is a discrepancy an assembly error or a real inversion, and who decides? *(Project 2b decides; this project reports and flags
    through the coordinator.)*

*Gate 5: before registering*
18. What goes in the manifest, and why is a version folder never overwritten? *(Panel version, assemblies and reference, tool
    versions, commands, parameters, date; a version is a record of what was done.)*
19. Which fields do you propose for the `alignment` and `graph` contracts, and what do you need from the coordinator? *(A proposal;
    the coordinator adds the output layout and the validators to the common library once it is agreed.)*

---

## 5. Checks

Written once and applied to every run, in four kinds. Thresholds for the measured kind are set from the subset's numbers
before the full run, relative to the same chromosome in the other assemblies.

1. **Exact: 100%, or the output is not accepted.** Query and target names and lengths match their `provenance.json`; every
   panel assembly has a PAF; every `cs` string reproduces its aligned query segment and agrees with the CIGAR, its matched
   bases less N facing N equal column 10, and its columns minus the ambiguous bases (the `nn` tag) equal column 11, which leaves them out; every graph path
   spells its input (our own script, case-insensitive, differences reported with positions); one complete, forward, acyclic
   reference path per reference sequence; every output validates against its contract version (once defined).
2. **Accounting:** every input base is aligned or in the graph, or listed as missing with a reason; our count from the GFA
   matches Cactus's `clipped-by-reference-contig.tsv` exactly.
3. **Known features** (decided 2026-11-24). Units and breakpoint intervals: Kumar et al.'s Supplementary file 4 (2, 9, 10, 11a,
   11b, 13, 20a, 20b). Expected states: their Supplementary file 2, in `data/expected_inversions.tsv` (an assembly's own genotype
   where its individual was genotyped, otherwise its species', same sex first; the single LG11 genotype applies to 11a and 11b).
   Blocks: Kumar et al.'s four filters (primary; identity at least 30%; at least 10,000 bp; from sequences with at least
   2,000,000 bp of such blocks). A unit is inverted when at least 80% of its interior's aligned bases on its main sequence lie on
   the strand opposite to that sequence's strand in the flanks next to the units (within 2 Mb before the first unit and after
   the last on the chromosome, with at least 0.5 Mb aligned there), normal when at most 20% do, and otherwise unresolved;
   unresolved too when the interior and the flanks lie on different sequences. A segment belongs to a unit's inverted stretch
   only if most of it lies inside the unit. For YH, whose alignments Supplementary file 4 came from (its caption), an inverted
   unit's observed breakpoint intervals must overlap the published ones within 10 kb; each runs from the nearest segment clear of the
   inverted stretch to the stretch, extended through any segment overlapping its edge (2026-11-25, after the graph
   results: an overlap is aligned both ways and may hold the breakpoint); for the other assemblies they are reported, with the
   distance of the block ends from the published intervals. Scored on the subset, 55 units: a disagreement
   sends the plan back to question 1; an unresolved unit is reported, not failed. Heterozygous and unknown states are not scored
   (`YH_YH1m`'s LG10, heterozygous in this male). Reported, not scored: the other 17 assemblies against the same expectations;
   `YH_LG10Y` on LG10 (expected normal: the X inverted, the Y normal); the reference's LG2 left arm; LG3; the short chromosomes
   (LG20 in `MC_MC3m` and `CV_CV2f`, LG10 in `YH_YH2f`, and `MZ_UMD2025`); label assignments; the B chromosome in `MZ_UMD2025`.
4. **Measured:** coverage and identity per chromosome (both the BLAST-like identity, column 10 / column 11, and the
   gap-compressed divergence, the `de` tag); reciprocity; each assembly's share of the graph per chromosome; graph length per
   chromosome; time, memory and disk. Flagged, not scored: a chromosome whose coverage is more than 5 points below the subset's
   median, or whose divergence is more than twice it.
5. **Graph checks** (agreed 2026-11-25, before any graph result was read; `scripts/check_graph.py`). Exact: every walk in the
   full and clip graphs spells its input contig over its stated range, compared in upper case, with the first differing
   position; the reference has one walk per reference contig, complete, forward only, and visiting no node twice.
   Accounting: per input contig (fragments being contiguous pieces, abutting walks merged, as Cactus counts them), its
   bases in each graph plus Cactus's absent intervals for that graph equal its length, and
   our counts per contig and per reference contig and genome equal Cactus's `clipped-by-input-contig.tsv` and
   `clipped-by-reference-contig.tsv` exactly. Known features: each walk is projected onto the reference walk (steps on
   reference nodes, merged into blocks where the strand holds and both coordinates continue within 10 kb), then called by
   the PAF check's rules, and scored on the subset, in the **full** graph: the clip phase severs some inversion junctions
   (LG20: 4 of 16 reverse-strand runs). Reported: the graph's call and breakpoints against the PAF's; reference-only
   stretches (at least 10 kb) against those no subset PAF covers, flagged below 90% either way, with Cactus's `refgaps.bed`
   alongside; and the measured figures (graph size, bases per genome and graph, clipping by reason, time, memory, disk).
   In whole-genome runs (2026-11-26), contigs outside `--refContigs` are named by `--otherContig`, as Cactus names them,
   and each contig's graph according to Cactus is compared with the PAF assignment (reported). Contigs whose walks touch no
   reference node take Cactus's chromosome and are reported; reference-only stretches are flagged only where PAF-only
   stretches are missing from the graph's; and for each unit, every carrier's interval in the graph and the interval they
   share are reported for project 2b (2026-11-26).
6. **The bubble variant file** (2026-12-01). Exact: every record's contig is a reference contig; its REF equals the
   reference at POS; RS and RD give the span of the record's top-level site, so for a top-level record they equal POS and POS + len(REF), and a nested record lies within them and they equal the span of a top-level record on its chromosome; it has one genotype per sample; the samples are the
   run's genomes except the reference. Reported: records by nesting level; top-level records by kind (SNV, small, and
   insertions, deletions and complex changes of at least 50 bp); per sample at top level, called, non-reference and
   missing (missing means the sample's path does not cover the site, not a reference call); per chromosome; and how many
   genomes carry the non-reference allele at biallelic top-level sites.
7. **Landscape tables** (reported; zip `023`, revised in zip `024`). Composition, from minigraph's raw SV graph (the run's
   first stage, `all.sv.unzipped.gfa.gz`): each genome's segments and bases by its segment tags, as a share of the graph.
   From the checked bubble file, read twice: records of 1 Mb or more are not counted themselves; an **SV unit** is a
   record under 1 Mb that is top-level or a child of a record of 1 Mb or more, so the variation inside the large
   inversion bubbles is kept; a **leaf** is a record under 1 Mb with no children. Alleles are classed against REF:
   a length difference of at least 50 bp is an insertion or deletion (complete if the shorter allele is a prefix or
   suffix of the longer, otherwise partial); a same-length allele of at least 50 bp whose core is at least 90% identical
   to the reverse complement of REF's is an inversion; a length difference of 1-49 bp is an **indel**; any other
   same-length change is an **SNV** (one base) or an **MNP** (several bases). SVs are counted at SV units; SNVs, indels
   and MNPs at leaves; either counts if at least 20 genome-wide genomes have a called allele. Reported: SV alleles by
   class, by length and carrier count, and a heatmap of 5,000 random SV units; per genome, alleles by class per called
   leaf or unit, inversions as counts; the sharing spectrum by kind; alleles specific to a species, an ecogroup or a
   subradiation (the reference allele included, carried by the reference genome), fixed or private, and per pair of
   members of each species; sites per 1 Mb window; relationships as the share of co-called sites at which two genomes
   carry different alleles (the reference genome included), at SV units and at biallelic SNV leaves, with
   neighbor-joining trees and a PCA of SV alleles. Ecogroups and subradiations come from the project's species table:
   MZ mbuna; AC generalist; CV utaka; DT Diplotaxodon; MC shallow benthic; RC Rhamphochromis; YH and AS deep benthic;
   benthic subradiation CV, MC, YH and AS; pelagic DT and RC. Genome-wide genomes exclude `YH_LG10Y`.
8. **Gene features** (reported; zips `025`, `026`; after Quah et al. 2025, Fig. 6A). Features from the reference's
   RefSeq annotation (`GCF_041146795.1-RS_2025_09`), mRNAs of protein-coding genes, every isoform: coding exon (CDS), 5'
   and 3' UTR (exon outside the CDS, by strand), intron, 2 kb upstream and downstream (by strand), intergenic; each base
   takes the first class covering it in that order. Callable bases: covered by primary alignments of at least 20 of the
   24 genome-wide genomes (the forward `asm5` PAFs); a site counts when its start is callable. Four kinds from the site
   table (`sites.tsv.gz`, zip `026`): SV units by their span, taking the highest class the span touches (Quah et al.'s
   intersection rule), with Quah et al.'s 95% interval from 100 shifts of up to +-1 kb and an expectation from 100
   random placements of the same spans; SNVs, indels and MNPs at their start, with a Poisson interval and the exact
   expectation for uniform placement (binomial interval). Calibration of the SV row: minigraph's bubbles (`gfatools
   bubble` on `all.sv.unzipped.gfa.gz`, rows with 2 or more paths), treated like SV units, so that a difference from
   Quah et al. can be told apart into unit and panel. Genes overlapping transposable elements are not yet filtered
   (that needs the final repeat annotation).
9. **Gene conservation** (reported; zip `026`; after Quah et al. 2025, Fig. 6B-C). For every chromosome graph, a BED of
   each protein-coding gene's body and of its exons (merged over its protein-coding mRNAs) on the reference's paths, then
   `odgi pav -i <og> -b <bed> -S -M` (ratios grouped by sample, as a matrix; format checked on three LG10 genes,
   2026-12-04). A gene's exon ratio is the length-weighted mean over its exons; conserved means above 95%. Fig. 6B: per
   genome, the share of genes conserved in the body and in exons. Fig. 6C: genes by the number of genome-wide genomes
   conserving them (all genomes for now; by family unit once the families are settled). Also Quah et al.'s set of genes
   with no SV unit in the body or within 2 kb. The paper's figures 6A-C come from these tables through `plot_genes.py` (zip `027`): Fig. 6A
   with Poisson intervals; Fig. 6B grouped by species with Quah et al.'s ranges; Fig. 6C at Quah et al.'s 50% presence
   threshold (the main figure, comparable to theirs) and at 95% (intact genes, a supplement), the reference counted
   (1 = the reference only), counts on the bars.
10. **Group-specific density along the genome** (reported; zips `027`, `028`; proposal A, the student's choice of
   2026-12-04). Sites: the landscape's counted sites (SV units holding an SV allele; leaves holding SNV, indel or MNP
   alleles; at least 20 genomes called). Groups: the 8 species and groups of species, each label stating its make-up:
   deep benthic (YH, AS), benthic (CV, MC, YH, AS), pelagic (DT, RC), and from zip `028` deep water (YH, DT) and deep
   water with AS (YH, AS, DT), after Malinsky et al. 2018's selection shared by deep benthics and *Diplotaxodon*. An
   allele state is specific to a group when the group carries it and no genome outside it does; the reference counts as
   MZ; a group of species needs the state in at least two of its species. SV states match by length (the same kind of
   change, inversion or not, lengths within 5% or 10 bp); small variants match exactly. Three measures (zip `028`): any
   specific state; fixed (carried by every genome of the group's species, all of them called); polymorphic (specific,
   not fixed). Windows: 1 Mb for SVs, 100 kb for SNVs, indels and MNPs; at least 20 and 50 sites; windows less than half
   callable (the Fig. 6A mask) are flagged and left out of the tests. Each window is tested against the group's
   genome-wide share: quasi-binomial, the dispersion estimated robustly from the median squared Pearson residual (zip
   `028`; Pearson's statistic in zip `027`), two-sided, Benjamini-Hochberg q per measure, group and kind; hot and cold at
   q < 0.05. Regions (the published inversions, the LG5 W region, the LG10 MSY, and any listed in a regions table) are
   tested as a whole against every stretch of as many windows around the genome (circular shifts). Runs: at least 3
   adjacent windows all at least 1.5 times, or at most 1/1.5 times, the group's share. Catalogue: adjacent hot windows
   merged, with the protein-coding genes inside and the group's fixed sites by gene feature; every fixed site is listed
   with its feature and genes, for the candidate-gene step. Each group is compared with itself, so unequal sampling and
   relatives change the baseline, not the test; but "fixed" means fixed in the sampled genomes, and is not separable from
   individual or family for AS (one fish) and MC (one family).
11. **Inversion junctions: the breakpoint package** (reported; zips `030`, `031`; inversion formation, stage 1;
   `scripts/inversion_junctions.py`). Evidence per assembly for project 2b, not calls (section 1); deciding between
   assembly error and biology stays 2b's. Units: Supplementary file 4's eight, and the candidates from zip `028`'s check
   (LG15 near 42.1 and 42.9 Mb, LG22 near 32.2 and 38.0 Mb, approximate). Calls: summarize_pairwise.py's rules, per
   assembly. **Junctions:** along each assembly sequence, consecutive blocks of Kumar et al.'s filters that change strand
   or jump more than 1 Mb on the reference. Each side is named by the breakpoint within 1 Mb (identical published
   intervals merged, so 11a's second breakpoint is 11b's first), L for reference sequence left of the breakpoint and R for
   sequence right of it, so a junction reads like `20a.1L|20a.2/20b.1L`; a block of under 200 kb aligned away from the
   breakpoints between two sides is bridged. **Structure:** each junction realigned with minimap2 (`-cx asm5 --cs -P`):
   the assembly window (20 kb of each anchor and what lies between) against the reference around both sides; each
   side's alignment starts from its anchor and follows hits on the anchor's diagonal (within 2 kb) across gaps of up to
   1 kb. Their overlap in the assembly is homology shared by the two sides; a gap is sequence found at neither. Positions
   are the narrowest interval the sequence allows: an L side ends within [p - h, p], an R side starts within [p, p + h].
   Classes, fixed before the first run: clean join (0 bp), microhomology (1-20 bp), longer homology (over 20 bp),
   inserted sequence, assembly gap (N in the inserted sequence); raw lengths kept. **Breakpoints:** per assembly, the L
   side's end and the R side's start, from one junction or two: reference bases between them are missing at the
   junctions (lost), bases on both sides are present twice (duplicated, the mark of staggered breaks), within the
   homology neither; assemblies called inverted with no junction at a breakpoint are listed. **Sharing:** assemblies
   whose sides overlap (their homology intervals, exactly), counted by family unit and by species, with the distance to
   the nearest other group (a substitution next to a junction can stop an alignment a few bp short); one origin is stage
   2's reading. **Graph:** each breakpoint against the assembly's interval in the newest check of the full graph, within
   10 kb. **The standard arrangement:** assemblies without a junction at a breakpoint: whether one alignment spans the
   other assemblies' junction positions (+-1 kb), with substitutions, indels and N bases there (cs tags). **Repeats**
   (corrected in zip `031`): the cookbook's self-homology map exactly (`minimap2 -DP -k19 -w19 -m200`, without
   base-level alignment, as the cookbook advises with `-P` on large inputs: coordinates are approximate, and a hit's
   matching bases come from its seeds, a seed cover that understates identity) of the breakpoint regions (+-50 kb) in
   the reference, in `AC_fAstCal68` (the standard arrangement, Sanger) and in every assembly with a junction near a
   breakpoint, around its junctions. Junctions or junction positions within 100 kb share one region, so that no two
   regions overlap, and each is a mark. Reported: repeats between the regions, inverted or direct, and repeats within a
   region with a copy at a mark (the others counted), with each copy's distance to the nearest mark; for pairs between
   regions with both copies at their marks (the 50 longest per map), the two copies aligned base by base (`-c` with
   the same options) for their identity; dot plots. The maps run in parallel; every minimap2 call is stopped after
   600 s and reported (`maps.tsv`; a stopped map's input kept in `stopped_maps/`). **Candidates,** for 2b: the
   junctions found, N bases near them, their distance to the sequence ends, whether the inverted stretch runs to a
   chromosome or sequence end, and the submitter. **Read first,** by eye, before the tables are used (briefing B1):
   `YH_YH1m`'s junctions on 2, 11a, 9, 13 and 20a, shown base by base. Tested on synthetic genomes with known junctions.
   Writes `pairwise/PW_v1/junctions/<stamp>/`. Known limits of zip `031`'s maps, to change in zip `033` (section 7):
   inverted repeats within one region are lost, and maps across the LG22 satellite are stopped (section 8, 2026-12-10).
12. **Synteny plots** (reported; zip `032`; `scripts/plot_synteny.py`; for discussion with the owner, section 7). Per
   region (a reference chromosome, or a stretch of one), one track per assembly: the reference first, then by species
   in the gene figures' order (MZ, AC, MC, AS, YH, CV, DT, RC), each species' RefSeq assembly and its family unit first.
   A track holds the assembly's sequences that carry blocks on the chromosome (the forward `asm5` alignments with Kumar
   et al.'s four filters, item 3). Each sequence is turned to its main strand on the whole chromosome (the strand of
   most of its aligned bases) and placed in reference order; blocks are blue in their track's orientation and red
   against it. Ribbons join neighbouring tracks where their blocks align to the same reference stretch of at least
   1 kb (composed through the reference, the option recommended in section 7): grey where the two run the same way,
   red where one is inverted against the other. Limits, stated on the figure: sequence absent from the reference has
   no ribbon, and a sequence that lies wholly inside an inversion cannot show it. Each track also marks its assembly
   gaps (runs of at least 10 N) and its tandem-repeat density per 10 kb bin (the share of the bin's 19-mers seen at
   least 10 times within it), which shows satellite arrays such as LG22's at 32.2 Mb; published units and candidates
   are marked above the reference. Default regions: LG15 and LG22, whole and each candidate +-2 Mb. Tables: per region
   and assembly, its sequences and their orientation, aligned bases, inverted stretches of at least 100 kb in reference
   coordinates (a direct block ends one), gaps and tandem bases; every block drawn. Tested on synthetic genomes (an
   inversion beside an assembly gap, a carrier stored reverse-complemented, a chromosome in two sequences, a tandem
   array). Writes `pairwise/PW_v1/synteny/<stamp>/`.

Graph and PAF must agree on the inversion intervals, the reference-only stretches and the contig-to-chromosome assignment.
Outputs name the panel version; commands, tool versions and image checksums are recorded. Disagreements are flagged to
project 2b through the coordinator; deciding between assembly error and biology is 2b's. What could not be checked is reported.

---

## 6. Decisions

| date | decision | reason |
|---|---|---|
| 2026-10 | Pairwise alignment to the reference plus an unclipped graph | coordinator decision |
| 2026-10-26 | Whole genomes | coordinator decision |
| 2026-10-26 | Where the tools run is this project's choice | the owner wants flexibility |
| 2026-10-26 | The first conversation starts at the briefing (prior work, then questions 1 and 2); no installation or run before the owner agrees the plan | the owner wants the design questions settled before compute |
| 2026-10-26 | The assistant works with a student under the owner's supervision, with checkpoint questions (section 4a) | the owner's request |
| 2026-10-26 | The student uploads PDFs of the reference papers and pages (briefing Part D); the assistant confirms it can see items 1–8 before going on | uploaded copies are always present and fixed to a version |
| 2026-11-04 | Graph builder: Minigraph-Cactus; the deliverable is the unclipped (full) graph | the owner with the student: the design is anchored on the reference, matching "all results in reference coordinates", and the pipeline reports exactly what is missing from each graph |
| 2026-11-04 | Pairwise aligner: minimap2 | the owner with the student: the only documented option that writes the `cs` tag the `alignment` contract requires |
| 2026-11-04 | The comparison of builders in briefing Part B3 is dropped | the owner's decision |
| 2026-11-17 | The owner leaves the decisions on questions 1 and 2 to the student | the owner's decision |
| 2026-11-17 | Methods, subset and checks as in sections 4 and 5 | the student's decision |
| 2026-11-17 | Preset `asm5` for all 24, with one `asm10` run on `YH_YH1m` as a sensitivity check | `asm5` fits the panel's low divergence; the check covers the breakpoints and LG3, where divergence is local and higher |
| 2026-11-17 | Environment: conda env `ga-alignment` with Apptainer 1.5.3 and squashfuse 0.6.1, Python 3.11, minimap2 2.31 and `ga_common` at `common-v0.2.1`; Cactus v3.3.0 image in `~/containers` | project 1's tested recipe (base's Apptainer 1.2.2 cannot mount images); one pinned version of each tool for all outputs |
| 2026-11-18 | Pairwise alignment of all 24 assemblies can start | the owner's confirmation |
| 2026-11-19 | Cactus v4.0.0 instead of v3.3.0 | v3.3.0's default configuration has neither `zipAlleles` nor the exact overlap filter, which the inversion checks rely on; 4.0.0 has both on, matches the documentation the plan was written from, fixes a minigraph mapping bug present since v2.1.0, gives reproducible output and adds `--validate` |
| 2026-11-19 | `YH_LG10Y` is aligned too, after the 24 panel assemblies | the student's decision |
| 2026-11-20 | Pairwise order: `YH_YH1m` with `asm5` and `asm10` first, then the other 23 with the chosen preset, and the reverse runs | the student's decision; settles the preset before the bulk |
| 2026-11-20 | 16 threads per run, two runs at once and then six, under `nice -n 10`; version folder `PW_v1` | the student's decision; minimap2 works per query sequence, so more runs use the machine better than more threads per run |
| 2026-11-20 | The seven assemblies of section 4, including both of Kumar's *M. zebra* controls and `DT_SAMEA123396444`, are reviewed first and form the graph's subset | the student's decision |
| 2026-11-24 | `asm5` confirmed for all 24, after the comparison on `YH_YH1m` (decided before the bulk runs; recorded here) | `asm10`'s additional alignment is about 7% divergent (section 4) |
| 2026-11-24 | Known features scored as in section 5: Kumar et al.'s four block filters; the 80% strand rule; breakpoint intervals scored by overlap with Supplementary file 4 | the method of Kumar et al.'s Version of Record; real blocks end short of breakpoints, which lie in repeats (`YH_YH1m`, LG9) |
| 2026-11-24 | Expected states from Supplementary file 2; `YH_YH1m`'s LG10 not scored; DT's LG11 scored as both 11a and 11b | genotypes for six of our individuals and all eight species; LG10 is XY in YH; LG11 is one genotype in Supplementary file 2 |
| 2026-11-27 | The full graph (step 6): the 25 panel genomes and `YH_LG10Y`, 26 in all, built from scratch; `--gfa full --viz --gbz full --chrom-og full --validate`; CPUs 0-47; `--maxMemory 400G` | the student's decisions. `YH_LG10Y` puts the Y haplotype into LG10's graph beside the X arrangements, for 27.7 Mb. `--gbz` and `--chrom-og` keep what other viewers need (Sequence Tube Maps, regions for Bandage-NG, odgi plots), since the pipeline's own images are not good enough for figures. The subset's largest process was 68.2 GB with 8 genomes |
| 2026-11-30 | The graph checks handle a run that wrote no clip graph (the full graph's): they check the full graph and compare only its columns of Cactus's tables. Shared breakpoint intervals are also reported per species with two or more carriers | the full graph has only `--gfa full`; with several species carrying each inversion, the interval all carriers share is often disjoint (as `DT`'s and YH's first LG9 breakpoints already are) |
| 2026-12-09 | Zip `030`'s run on mzebra discarded and its outputs deleted (the student). Passes 1 and 2 took 1 h 26 min with 6 jobs. The self-homology maps, run one at a time with `-c`, took from 1 s to 25 min each (the reference's LG22 map 25 min on 1.2 Mb); `CV_CV4f`'s LG22 map ran over 90 min on 1.06 Mb (10 regions), and a watchdog stopped three more LG22 maps at 10 min (`RC_005m`, `YH_YH1m`, `YH_YH2f`). Three faults besides: one assembly mapped per family unit (which misses a carrier where members differ, as `MZ_MZ4f` and `MZ_UMD2025` do at LG22); overlapping regions around junctions under 100 kb apart (the overlap reads as a perfect direct repeat); "carrier" for any assembly with a junction | the run's timings; the assistant's review of the maps |
| 2026-12-09 | Zip `031`'s maps: the cookbook's recipe exactly (`-DP -k19 -w19 -m200`, no `-c`); identity from aligning two copies base by base (`-c` with the same options), for pairs between regions with both copies at their marks, the 50 longest per map (`--pair-limit`); every assembly with a junction mapped; close junctions merged into one region, each a mark; maps in parallel; every minimap2 call stopped after 600 s (`--minimap2-timeout`) and reported, a stopped map's input kept; the self-test adds the pair alignment. Before the full run, the new map is timed on the slowest inputs kept from zip `030`'s run. No new tool or option | the student ("fix bugs and build 031"), on the assistant's proposal; the defaults are the assistant's; the cookbook |
| 2026-12-09 | Araya et al. 2025 (Atlantic cod, *Genome Biol Evol* 17:evaf131; `Robin2025_GBE.pdf` in the project) as the template for TE content at the breakpoints in stage 2, if stage 1 shows clues of TE mediation, with the changes in section 7 | the student; the assistant's review of the paper |
| 2026-12-10 | The candidates LG15c and LG22c stay in stage 1, but run apart from the published units: in zip `033`, separate runs (`--unit`) with their own folders and summaries, so that a candidate's maps or junctions cannot hold up or crowd the published units' | the student ("keep the two candidates, but they must not interrupt the others") |
| 2026-12-10 | Synteny plots of LG15 and LG22 with every assembly, for the student's discussion with the owner (zip `032`; section 5, item 12): composed through the reference from the checked blocks, the option recommended in section 7; no new tool. A figure for discussion; whether it becomes a deliverable stays open (section 7) | the student; the design is the assistant's |
| 2026-12-08 | Priorities (the student): the following analyses focus on SVs, the advantage of assemblies over short reads; those needing TE information (SV sequence content, lineage-specific TE insertions, TE-mediated SVs near genes, TE content at breakpoints) wait for the final repeat library, together with the statistics fixes and the candidate-gene step planned for zip `029`; inversion formation (TE-independent) comes first. Zip `028`'s results are recorded (section 8) | the student |
| 2026-12-08 | Hahn et al. 2017's supplementary files: the journal labels them one file out of step. `Hahn2017_EL_TableS4.xls` in the project is Table S3 (scaffold id, gene annotation, gene id in the old Broad M. zebra annotation, RAD tag); `Hahn2017_EL_TableS3.xlsx` is Table S2 (pairwise global FST) | the student; the files' contents |
| 2026-12-08 | Correction: window hotspots of sparse measures are over-called. With a tiny expected count per window, the normal approximation fails and the robust dispersion (zip `028`) falls to 1 when most windows are empty. Species-level fixed SNVs are in a valid regime (8-30 expected per 100 kb window; MZ 4.8 borderline); multi-species fixed measures, and fixed indels, MNPs and SVs, are sparse or borderline. Region tests are unaffected | the assistant's design in zip `028` |
| 2026-12-08 | Stage 1 checked against the briefing and this specification (the student's request). Neither gives a method for inversion formation; the five-step plan (section 7) is the only one, and these rules bind it. Corrections: the package reports, per assembly, where the alignments and the graph place each junction; it calls no breakpoint and refines no published interval (section 1; 2026-11-26: the refinement is 2b's); it does not judge the candidates real or artefact (briefing C3; section 5; gate 4, question 17) but reports the evidence; positions are the narrowest interval the sequence allows (briefing A5: repetitive DNA near the breakpoints); junctions are realigned base by base, not read from block ends (briefing B1); the junction classes add short duplications (the five-step plan); the standard arrangement is read in several assemblies, not the reference alone (briefing A4, C1); minimap2's options come from its README and cookbook in the project (section 4a, item 4); sharing is counted by family unit and by species, and one origin is stage 2's reading | the student; the assistant's check |
| 2026-12-08 | Polarity: Kumar et al. 2025 polarized all six inversions with genome alignments to Nile tilapia (*O. niloticus*, UMD_NMBU) and *Pundamilia nyererei* (their Figure 3, figure supplement 8): "the reference haplotype found in the GT3a assembly represents the ancestral state". Blumer et al. 2025 polarized theirs against the same two species (figs. S22, S23). The formation analysis takes that polarity, as section 2a records. Left to the owner: an outgroup assembly for base-level ancestral junction sequence (a new input), optional | the papers; the question to the owner corrected (it asked for a choice the papers had made) |
| 2026-12-08 | Stage 1 defaults (the student): sharing counted by family unit and by species; junction classes clean join 0 bp, microhomology 1-20 bp, longer homology over 20 bp, raw lengths kept; sides shared only when their homology intervals overlap, the nearest other group reported; stage 1 starts once the note has gone to the coordinator, without waiting for 2b's answer (reports are already 2a's), and aligns with 2b's work if 2b answers that it does the same. The note of zip `029` corrected (sections 1, 3 and 4) and replaced in zip `030` | the student |
| 2026-12-08 | Zip `030`'s tools: minimap2 2.31, the pinned version, for the junction realignment (`-cx asm5 --cs -P`) and the self-homology maps (the cookbook's `-DP -k19 -w19 -m200`, with `-c`). The options are the README's and the cookbook's; at the start of every run a self-test checks that the installed minimap2 takes them and finds a known inverted copy, and the run stops if not. No new tool | section 4a, item 4; the README and cookbook in the project |
| 2026-12-07 | Zip `028`: fixed, any and polymorphic states (polymorphic hotspots kept for the student's later question about new traits and early divergence); deep-water groups YH+DT and YH+AS+DT, since Malinsky et al. 2018's depth signal is shared by deep benthics and *Diplotaxodon*, and they place *A. stuartgranti* between the shallow and deep benthics; windows under half callable flagged (this catches LG3's poorly covered, repeat-rich stretch, LG2's reference-only arm and poorly covered chromosome ends); a robust dispersion; region tests by circular shifts; runs; the catalogue and the fixed-site table. The ecogroup labels stay (the student's choice), each with its make-up stated. The recount by family unit is postponed | the student; zip `027`'s results |
| 2026-12-07 | Literature for candidate genes: Malinsky et al. 2018 (selection candidates enriched for haemoglobin and oxygen transport, phototransduction and vision, and immunity; selection shared by deep benthics and *Diplotaxodon* in RH2A-beta, RH2B, RH1, SIX6, GRK7, arrestin-C, GNAT2, peripherin-2 and haemoglobins of the LA and MN clusters; residues RH2A-beta S290Y and S292G); Hahn et al. 2017 (*Diplotaxodon*: photoreceptor regulators, photopigments, lens morphology, haemoglobin); Blumer et al. 2025 (depth adaptation and sex-specific selection on the large inversions) | project files; web search |
| 2026-12-04 | Zip `027`: species-specific density along the genome (section 5, item 10) and the paper figures 6A-C from the repository (`plot_genes.py`), with Fig. 6C at Quah et al.'s 50% presence threshold ("lenient ... to accommodate large introns") and at 95%, the reference counted as Quah et al. counted their backbone. The recount by family unit moves to zip `028`, after the YH and RC broods are checked. Proposals B (lineage-specific gene loss from the `odgi pav` table) and C (relationships along the genome) wait | the student |
| 2026-12-04 | Fig. 6A's observed intervals become Poisson: Quah et al.'s shifts of +-1 kb move SVs into nearby exons, so they estimate the neighbourhood's density (0.35 against an observed 0.087 per kbp in coding exons), not an interval on the observed | zip `026`'s tables |
| 2026-12-04 | Fig. 6A for four kinds (SVs by span; SNVs, indels, MNPs at their start) and a calibration of the SV row with minigraph's bubbles; Fig. 6B-C with `odgi pav`; the site table added to the landscape tables (one rerun); the recount by family unit moved to zip `027` | the student; zip `025`'s exon ratio (0.10 against Quah et al.'s 0.40) traced to placing each bubble at one point |
| 2026-12-04 | Minigraph's bubbles: `gfatools bubble` (gfatools 0.5-r296; Quah et al. used 0.4-r214) on `all.sv.unzipped.gfa.gz`, minigraph's raw graph from Cactus's first stage (0.21-r606, `-c -xggs` with Cactus's `--ggs-cnv --ggs-ends --ggs-end-min 10000`; Quah et al.: 0.18-r538, `-xggs`): 298,701 rows in 16 s and 3.2 GB; 298,618 with 2 or more paths (75% with 2), 83 with one path (80 of them zero-length), 2,996 with a length difference under 50 bp; column 6 is 1 in 796 rows (probably inversions, not yet checked); columns 9-11 unused. Totals barely depend on the unit (298,618 bubbles against 281,151 SV units), so the higher density than Quah et al.'s comes mainly from 26 assemblies against 8 | the student's runs |
| 2026-12-04 | Corrections: in Fig. 1C, only the second assembly of fAulStu2 (0.70%, 13.2 Mb) and the later MC relatives (0.50-0.62%) sit at the noise level; other later conspecifics add 1.07-2.88% (20-54 Mb), and the first of each species 2.28-3.81% (43-72 Mb). "group: unknown groupid 2620" comes from Singularity (the files' group has no name on mzebra), not from the graphs | the assistant's earlier statements |
| 2026-12-03 | Panel individuals: `AS_Sanger` and `AS_SAMEA123396442` are two assemblies of one fish (fAulStu2: the same ToLID, collected 16 Feb 2023; BioSamples SAMEA112818851 and SAMEA123396442); `MC_MC1m`, `MC_MC2f` and `MC_MC3m` are relatives; `MZ_NMK2024a` and `MZ_NMetZ` are lab siblings; `DT_004f` and `DT_005m` are farm-raised, likely relatives; `MZ_MZ4f` and `MZ_UMD2025` are as close as siblings (0.054) although the lab's record puts `MZ_MZ4f` with the reference's family (0.14 from it). Family units, the first member kept: (`AS_Sanger`, `AS_SAMEA123396442`), (`MC_MC1m`, `MC_MC2f`, `MC_MC3m`), (`MZ_NMK2024a`, `MZ_NMetZ`), (`MZ_MZ4f`, `MZ_UMD2025`), (`DT_005m`, `DT_004f`): 19 independent genomes with the reference. How genomes count depends on the question (next row); each species' RefSeq assembly is its representative (`MZ_NMK2024a`, `AC_fAstCal68`, `AS_Sanger`, `CV_CV1m`, `DT_005m`, `MC_MC1m`, `RC_006pf`, `YH_YH1m`); the fAulStu2 pair is kept as a control for assembly noise and haplotype choice. "Private" will read "polymorphic" (species-specific, not in every member) when the group tables are next drawn | NCBI's assembly pages; the student's records (MC, the MZ lab fish, the DT farm); the SNV distances (fAulStu2 0.030, MC 0.037-0.041, MZ siblings 0.051, `MZ_MZ4f`-`MZ_UMD2025` 0.054, DT 0.063, unrelated conspecifics 0.10-0.13); "private" read as "in one assembly" |
| 2026-12-03 | How genomes count, by question. Species-specific (found in no other species): all 25. Fixed or polymorphic within a species: every member must carry it, relatives included, reported with the species' number of independent units; not estimable with one unit (AS, MC). Comparing fixed and polymorphic counts across species: unrelated pairs only. Spectrum: carriers counted per family (a family carries an allele if any member does). PCA and trees: one genome per family unit (species with relatives keep their most representative member; unrelated conspecifics all stay), with all 25 as the check. Per-genome measures and Fig. 6A: all | the student; the assistant's earlier rule (family units for everything counting sharing) was wrong: dropping relatives loosens "fixed" and removes sex-specific alleles |
| 2026-12-03 | Sex-specific variation delayed: primary assemblies are collapsed, each heterozygous region a mosaic of the two haplotypes (sex-determining regions included). Exceptions for later: `YH_LG10Y` (a phased Y; the LG10 work continues in the sex-determination paper), Sanger's alternate haplotypes, and assemblies of the homogametic sex | the student; the assistant's refinements |
| 2026-12-03 | Order of work: finish the landscape (zips `025`, `026`), then inversion formation (section 7), then the TE analyses once the repeat library is final (TE insertions on the Y and on the deep-benthic inversions included) | the student; the owner's interests |
| 2026-12-03 | Zip `025`: PCA (PC1-2, PC3-4) and the relationships (heatmaps, NJ trees) on one genome per family unit, against all 25, to see whether axes and branches match Malinsky et al. better; PCA also on one genome per species; Fig. 6A from the RefSeq annotation; a first look at `odgi pav`'s output (its matrix format not yet seen) | the student's decisions; the MC family pulled zip `024`'s PCA apart |
| 2026-12-03 | The landscape revised (zip `024`): SV units and leaves; four kinds (SNVs, indels < 50 bp, MNPs, SVs >= 50 bp), replacing "small"; inversions drawn on their own scale; relationships by allele-mismatch distance with the reference genome included, and an SNV tree beside the SV tree; species also compared per pair of members | checking zip `023`'s figures against the published descriptions found three errors of the assistant's: the 28 records of 1 Mb or more were left out with everything nested in them, emptying the inversion regions (about a tenth of the genome); Jaccard similarity on non-reference alleles made genomes close to the reference (`MZ_NMetZ`) look distant; fixed counts depend on how many members a group has. The names, and making inversions visible, are the student's requests |
| 2026-12-02 | The landscape rewritten (zip `023`): composition from minigraph's raw SV graph by segment tags; SV alleles classed per allele; added per-genome counts, the sharing spectrum, species-, ecogroup- and subradiation-specific alleles, windows and relationships. Zips `021`'s and `022`'s figures withdrawn; `021`'s tables kept as the record of the full graph's private sequence | the first version classed every allele at a bubble holding an SV allele, so SNVs and small changes became 202,222 "substitutions" and swelled the other classes; and it measured composition on the unclipped Cactus graph, where 73-172 Mb per genome is private, mostly sequence Cactus left unaligned (both the assistant's errors). SV counts come from the bubble file, not from minigraph `--call`: exact replication of Quah et al. is not needed (the student) |
| 2026-12-02 | Recorded: Cactus 4.0.0 built the SV graph with `minigraph -c -xggs --par-align --ggs-cnv --ggs-ends --ggs-end-min 10000`, genomes in its own order (the MZ genomes first), then zipped alleles; these are 4.0.0's defaults, not this project's settings. No minigraph rerun | from the run's log and minigraph's help: `--par-align` leaves the output unchanged; `--ggs-cnv` and `--ggs-ends` add copy-number events and telomeric end tips. Our SV figures describe the graph our base-level graph is built on |
| 2026-12-02 | Landscape figures after Quah et al. 2025: Fig. 1C (graph composition) and Fig. 3 (SV landscape) first; Fig. 6 (bubbles in gene features; gene conservation with `odgi pav`) once the reference annotation's contig names and the `.og` files' path names are confirmed. matplotlib added to the `ga-alignment` environment for the figures | the student's decisions. Extra sequence is reported both relative to the reference and as a share of the graph, because the two differ: Quah et al.'s 33.1% relative to their backbone is 24.87% of their graph |
| 2026-12-01 | Corrected rule: RS and RD are the span of a record's top-level site; only a top-level record must have RS = POS and RD = POS + len(REF), and a nested record must lie within RS and RD, which must equal a top-level record's span | the first check failed exactly the 7,168,184 nested records, all on this rule, because it expected every record's own span (the assistant's error); every REF, contig, genotype and sample passed |
| 2026-12-01 | The bubble variant file is checked before use: REF against the reference, RS and RD, genotypes and samples exactly; counts reported by level, kind, sample, chromosome and carrier number (section 5, item 6) | like the graph, a deliverable is checked before anything is built on it; nested records overlap their parents, so counts are by level, and missing genotypes are kept apart from reference calls |
| 2026-11-30 | The bubble variant file: `vg deconstruct -P MZ_NMK2024a -C -a -r all.full.snarls` on `all.full.gbz` (vg v1.78.0 in the Cactus image), BGZF with a tabix index, in `graph/GR_v1/all/variants/`, recorded in `deconstruct.json`; proposed as an addition to the `graph` contract | the student's decision; the input for the polymorphism and TE-insertion work of the pangenome paper. `-P` names the reference sample, `-C` keeps the RefSeq contig names, `-a` keeps insertions nested inside larger bubbles (with LV and PS tags), `-r` reuses the run's snarls. The contract addition is for the coordinator and the owner |
| 2026-11-30 | Two papers: a pangenome paper (projects 2a, 2b and 3, with the repeats project) and the YH sex-determiner paper. In the pangenome paper two lines run in parallel: the role of TEs in ecogroup evolution (the priority) and early sex-chromosome evolution, comparing whole sex chromosomes first; the species-level TE results decide which line leads. Order of work: (0) the bubble variant file and assembly covariates; (1) the TE landscape, compared at species level; (2) TE distribution and hotspots, against inversions, breakpoints, sex-determining regions and centromeres; (3) species- and ecogroup-specific insertions; (4) genes | the student's plan, for the owner. A species-level comparison must allow for assembly source, which is confounded with species in panel P1: AC and AS come only from Sanger and Cambridge, CV, MC, RC and YH only from Georgia Tech, and MZ and DT from both, which measures the source effect; comparisons use regions assembled without gaps in all genomes |
| 2026-11-30 | Gate 5 (questions 18 and 19) answered, with corrections | section 8 |
| 2026-11-30 | Contigs with no bases in the graph that Cactus still assigns to a chromosome take Cactus's label in the accounting, reported as such; shared breakpoint intervals intersect only the carriers that resolve the breakpoint, and say how many do | the graph cannot place a contig it does not hold (one, 32,876 bp, in `MZ_UMD2025`, labelled `chrOther` by Cactus); one unresolved carrier made a whole group's interval "unresolved" |
| 2026-11-27 | Gate 4 (questions 15 to 17) answered, with corrections | section 8 |
| 2026-11-26 | Breakpoint intervals count as overlapping the published ones within 10 kb. The fourth scoring change made after seeing results; the owner to be told | the student's decision. In the whole-genome subset graph, `YH_YH2f`'s first breakpoints of 11a and 2 missed the published intervals by 1.7 and 5.2 kb, with the calls right and the graph agreeing with the PAFs; 10 kb is the graph check's own continuity tolerance. It changes those two units only |
| 2026-11-26 | Contigs whose walks touch no reference node take Cactus's chromosome in the accounting, reported as such; the reference-only flag looks only at PAF-only stretches missing from the graph's | the graph alone cannot place such a contig (one, 127 kb, in `YH_YH2f`); graph-only stretches always exceed PAF-only ones, so the two-way flag fired everywhere |
| 2026-11-26 | Each unit's carriers' graph intervals, and the interval they share, are reported | the student's proposal that the multi-assembly graph can narrow the published intervals; refining them is project 2b's work (section 7) |
| 2026-11-25 | Breakpoint intervals run through any segment overlapping the inverted stretch's edge (section 5). Changed after the graph results | YH's 20a and 20b segments overlap by about 25 kb at the tandem junction in the graph, and the published interval lies in the overlap; previewed on the PAF segments, it changes no scored verdict and one reported one (`YH_YH7f` LG9, to agree) |
| 2026-11-25 | Fragments are counted as contiguous pieces | Cactus's definition; counting walks was a bug in our check (every base count already matched) |
| 2026-11-25 | `--viz` in graph runs | the student's choice: images of each chromosome's graph to read structural variants by eye; it adds files and changes no graph |
| 2026-11-25 | The graph checks as in section 5 (item 5); the whole-genome subset run waits for their results on LG9 and LG20 | agreed with the student; a settings problem found on two chromosomes costs less than one found on the whole genome |
| 2026-11-24 | Graph settings and caps as in section 4 (step 4) | agreed with the student after gate 3; options and defaults read from the 4.0.0 help and configuration |
| 2026-11-24 | The full graph is built from scratch at step 6 | section 4: little is reused, reusing mappings needs `zipAlleles` off, and the result would depend on the subset |
| 2026-11-24 | Inversion calls take the background strand from the flanks next to the units (2 Mb on each side, at least 0.5 Mb aligned there) instead of the whole chromosome; a segment joins a unit's inverted stretch only if most of it lies inside the unit. Changed after the first results (section 8) | the whole-chromosome rule let misplaced terminal pieces of up to 17.4 Mb outvote the true neighbours (YH and `MC_MC2f` on LG20, `YH_YH7f` on LG9); reading the immediate flanks is how a dot plot is read. Previewed on the real segments: 55 of 55 scored units agree, at 1, 2 and 5 Mb windows alike |
| 2026-11-24 | Breakpoints scored against Supplementary file 4 only for YH; reported for the other assemblies. Changed after the first results | the table's caption: the intervals were calculated from alignments of YH to GT3a; DT's first LG9 breakpoint lies 0.37 Mb from YH's in all three DT assemblies |
| 2026-11-24 | Breakpoint bounds stay as written in zip `007`; a proposed clipping of flank segments that overlap an inverted stretch was withdrawn | previewed on the real segments, it moved `YH_YH2f`'s first LG9 breakpoint out of the published interval, which it had matched |
| 2026-11-24 | Supplementary files 4 and 2 kept in `published/` as recorded inputs, each with its source and sha256, and pinned by `tests/test_published.py` | the checks read recorded inputs, not numbers in code; `data/` is kept out of the repository by its `.gitignore` (data lives under the data root) |
| 2026-11-24 | Soft-masking is not an input | Minigraph-Cactus ignores it (its FAQ); minimap2 aligns masked sequence (89.5% of the reference covered on `YH_YH1m`, of which only 68% is upper case) |
| 2026-11-19 | Pairwise: minimap2's default secondary alignments, every record kept; the reference indexed in each run; PAFs in scratch until a data-root folder exists | the student's decision; a saved index would fix one preset's indexing parameters (minimap2 README) |

---

## 7. Open questions

| question | blocking |
|---|---|
| Exact fields of the `alignment` and `graph` contracts: short or long `cs`; all PAF records or a filtered set; sorted or not (coordinator, with project 3) | before first integration |
| **Output layout:** folder, version naming and manifest for the alignment and graph outputs (the common library knows only `Genomes/` and `RepeatInformation/`); the student proposes, then the coordinator adds the paths | before the first output is registered |
| Data-root folders for the results, added to `ga_common.paths` and `sync.py` by the coordinator; until then results stay in `~/scratch/ga-alignment` | before results leave scratch |
| Readers and validators for PAF and GFA, and coordinate-frame conversions, to be added to the common library by the coordinator once the fields are agreed | before first integration |
| How chromosomes are anchored across assemblies given mixed naming and submitter-specific LG labels (section 2): tested by the pairwise alignments (section 4), with project 2b | no |
| A shared place for the published tables, if project 2b needs them too (coordinator) | no |
| Refining the published breakpoint intervals with the multi-assembly graph (the student's proposal): 2a reports each carrier's interval in the graph and the shared one; the refinement itself is project 2b's (coordinator). Zip `030` reports each assembly's junction positions, still not a refined table | no |
| Synteny ("riparian") figures: zip `032` draws LG15 and LG22, whole and around the candidates, from our checked blocks composed through the reference (recommended), for the student's discussion with the owner (section 5, item 12). Open: whether they become a deliverable, for which chromosomes, and whether the alternatives are needed (from the HAL: `halSynteny` v2.2 and `hal2paf` are in the image; SyRI and plotsr on new pairwise alignments); coordinated with project 2b if they do | no |
| The bubble variant file as part of the `graph` contract, and which project calls TE insertions from it (project 3 or the pangenome paper's analyses) (coordinator; owner) | no |
| Requests to the repeats project: mask `YH_LG10Y` with the final library; share its verification loci, adding Munby et al.'s *gsdf* 5 kb and chr19 700 bp TE insertions (coordinator). Proposed 2026-12-09, the student to decide: curate first the TE families at the inversion breakpoints, as Araya et al. 2025 did, from the published intervals (already in the reference's coordinates) and later stage 1's junctions | before phase 1 |
| Phased haplotypes (hifiasm hap1/hap2) of heterogametic individuals, for the sex-chromosome line | before that line's comparisons |
| The papers behind the gene lists (opsins, social behaviour) | before phase 4 |
| The figure record (a published page, private to the student until shared) is updated as figures are verified | with each checked result |
| Family units for `YH_YH1m`-`YH_YH2f` and the two RC: the student is checking the lab's records | before zip `028` |
| Proposals B (genes lost or disrupted in a species or ecogroup, from the `odgi pav` table) and C (relationships along the genome) | after proposal A |
| Statistics fixes for group-specific density: an expected-count rule (windows pooled until at least 5 sites are expected), the robust dispersion on pooled windows, q-values for region tests, masks (LG20 for fixed counts in CV, MC and benthic; chromosome ends; `MZ_UMD2025`'s B-chromosome alignments), and a sweep track (fixed over fixed plus polymorphic) | with the SV analyses, after the repeat library |
| Inversion formation, stage 1, the breakpoint package (zip `030`, maps corrected in zip `031`; section 5, item 11): per assembly, where the alignments and the graph place each junction of the published inversions and the two candidates; their structure; bases lost or duplicated at each breakpoint; sharing by family unit and species; the standard arrangement; repeats at the breakpoints. Evidence for 2b, not calls | zip `031`'s run to review, `YH_YH1m`'s junctions first, by eye; then zip `033` |
| Zip `033`, the breakpoint package's maps and runs (proposed by the assistant 2026-12-10, the student to decide): `-f 0.02` added to the cookbook's recipe (minimap2's README, step 3: the top fraction of most frequent minimizers is ignored; the default is 2e-4); `-c` again if the student's timing (`slow_maps_f002.txt`, with and without `-c`) shows it fast, which keeps the two copies of an inverted repeat within one region apart; a per-region report of tandem and high-copy repeats (period, copies); the published units and the candidates as separate runs (section 6, 2026-12-10); fixes from zip `031`'s review | before zip `033` |
| Inversion formation, stage 2, the interpretation: mechanism per inversion, ancestral against derived junctions, regional features against random windows (GC, gene density, SV density, callability, distance to centromeres), the double inversions (order of events; breakpoint or repeat reuse) and LG9's species-specific breakpoints; TE content at the breakpoints after the repeat library. Needs the coordinator's answer on the split with project 2b (`docs/notes/2026-12-08_coordinator_2b.md`). Polarity: the papers' (section 6, 2026-12-08). TE tests after Araya et al. 2025 (section 6, 2026-12-09), changed: same-family copies at both breakpoints against random region pairs, counting inverted copies only, the pairs matched to the breakpoints' distance on the same chromosome, centromeres excluded, in both arrangements; random windows rather than a t-test over correlated windows; whether each junction falls inside the copies and, where the two ancestral copies differ, which copy it matches on each side (a chimera; needs no library); the transposition route (an element at one ancestral breakpoint; its ends at the derived junctions, a few target-site bases found at both; Zhang & Peterson 2004, Ac/Ds); later insertion, strongest near the breakpoints in heterozygotes, as the alternative to rule out. Stage 1's maps find recent, similar copies only (exact 19-base seeds): a breakpoint with no repeat in them still needs the library before "no TE" is said | after stage 1 |
| An outgroup assembly (*P. nyererei* or Nile tilapia) for base-level ancestral junction sequence: a new input for the data root (owner) | optional, for stage 2 |
| Candidate genes, deferred: a curated list (Malinsky et al.'s vision and haemoglobin genes, mapped from their XP_0045... identifiers to the current RefSeq genes; Hahn et al.'s regions; the inversions); each group's fixed and any variants per gene by feature; amino-acid changes for coding SNVs and MNPs, computed from the reference CDS; the published residues (RH2A-beta 290, 292) in YH, AS and DT; enrichment against matched random genes. Malinsky et al.'s Supplementary Information and Hahn et al.'s Table S3 (`Hahn2017_EL_TableS4.xls`) are now in the project | with the SV analyses, after the repeat library |
| GO enrichment genome-wide (needs GO annotations for the M. zebra genes: a new input for the data root); coordinates on `MZ_NMK2024a` for the LG7 XY and chr19 sex regions, and whether to test 11a/11b and 20a/20b separately (the student); the polymorphic hotspots' meaning | later |
| `MZ_MZ4f`'s origin: the lab's record says the reference's family, the data say `MZ_UMD2025`'s; and whether `YH_YH1m`-`YH_YH2f` (0.080) and `RC_005m`-`RC_006pf` (0.084), closer than unrelated conspecifics, are lab relatives (the student, from the lab's records) | before species-level counts |
| Inversion formation (the owner's interest), planned in five steps: (1) both breakpoints of every inversion (2, 9, 10, 11a, 11b, 13, 20a, 20b) in each arrangement at base level; (2) junction anatomy, ancestral against derived: inverted repeats spanning the breakpoints (NAHR), microhomology (end-joining), short duplications (staggered breaks), filler sequence; (3) what is special about the regions: +-50 kb around each breakpoint against random windows (inverted repeats and segmental duplications by self-alignment, GC, gene density, SV density, distance to centromeres from Blumer et al. table S6; TE content once the library is final); (4) the double inversions (11a/11b, 20a/20b): order of events from the arrangements' combinations, and breakpoint or repeat reuse; (5) LG9's species-specific breakpoints. Needs first: a coordinator note (inversions are project 2b's subject) and the owner's choice of polarity (corrected 2026-12-08: the papers already polarized all six against outgroups; section 6) | refined into stages 1 and 2 (2026-12-08) |
| SV alleles compared at allele level: two copies of one insertion differing by an SNV inside count as different alleles, inflating "private" and singleton counts (fAulStu2's two assemblies differ by 54,158 species-specific SV alleles). Proposed: for species-level sharing, alleles of the same class within 5% in length count as one SV; zip `026` computes both and lets the fAulStu2 twins (two assemblies of one fish) show which is right | before species-level TE claims |
| Fig. 6 inputs. Confirmed 2026-12-02: the annotation in the data root is NCBI RefSeq `GCF_041146795.1-RS_2025_09` (fetched as `GCF_041146795.1` into the folder named for `GCA_041146795.1`; provenance checks pass; contig names `NC_…` as in the graph; LOC143420689 present); the `.og` files are one per reference contig plus `chrOther`; path names are `sample#0#contig#N` (N a fragment number; 29 paths in LG10's graph), so `odgi pav -S` groups them by genome | before the Fig. 6 tables (zip `024`) |
| Misplaced terminal pieces, each at the start of a chromosome on "+" although it belongs at the far end next to its reference neighbour: `YH_YH1m` LG9 (reference 0–6.2 Mb), `YH_YH7f` LG9 (0–9.7 Mb), and LG20 of `YH_YH1m`, `YH_YH2f`, `YH_YH7f` and `MC_MC2f` (0–17.4 Mb). The identical placement in four Georgia Tech chromosome builds suggests how they were built, not biology: to project 2b through the coordinator | no |
| DT's first LG9 breakpoint, 0.37 Mb from YH's in all three DT assemblies; `YH_YH7f`'s first LG9 breakpoint, where flank and inverted segments overlap (14.71–14.94 Mb) around the published interval; `CV_CV4f`'s LG20, normal on 20a and unresolved on 20b against CV's 26 of 26 inverted: to project 2b | no |
| Note for the owner: the Version of Record's figure captions swap the YH sexes (section 2) | no |
| `MZ_UMD2025`'s B chromosome (section 2): its alignments may look like rearrangements; projects 2b and 3 should know (coordinator) | no |
| The briefing says mzebra has no docker or singularity; Apptainer runs there from a project conda env (project 1's recipe). A correction for the coordinator | no |

---

## 8. Status

- Questions 1 and 2 decided (sections 4 to 6) by the student, to whom the owner left them (2026-11-17).
- **Gate 0** (2026-11-12): the PAF columns and the difference between minigraph and Cactus were correct first time. What a
  graph adds over pairwise PAFs, and what clipping removes, were correct on the second try. Explained after two attempts: what
  `cs` records beyond the CIGAR and why it must be written at alignment time; that clipping cannot remove deletions (that is
  `--delFilter`); and how an inversion appears in PAF records, to be rechecked on real output at gate 2, question 10.
- **Gate 1** (2026-11-19): where the genomes are, and that only the first word of each header reaches the tools, were right
  first time; locating files through `ga_common.paths` was right on the second try. Explained after two attempts: that chromosome
  labels are the submitters', in two styles, and are confirmed by alignment rather than taken from the records; that the
  reference's file carries RefSeq names under a folder named by its GenBank accession; and the LG2 and LG3 length observations.
- The environment is ready (2026-11-19): Apptainer 1.5.3, Python 3.11.18, minimap2 2.31-r1302, `ga_common` 0.2.1, and the Cactus
  4.0.0 image (section 4); mzebra has 96 CPU threads with x86-64-v3 and 3.7 TB free in home.
- **Gate 2** (closed after `YH_YH1m`'s runs of 2026-11-20, before the other 23): question 9 right in substance after two corrections (the divergence figure is 0.1–0.25%;
  the `asm10` run tests the alignment around structural variants). Question 11 explained: the throttle flags, `nice`, checking
  the load, `screen`, scratch first, and why several 16-thread runs use the machine better than one with 96. Question 10, on
  real output: the LG9 inversion and both breakpoint intervals found and matched to Table S4. Corrected: an inversion is marked
  by its strand relative to its flanks. Explained: the misplaced first segment of `YH_YH1m`'s LG9, a likely scaffolding error.
- Inputs checked (2026-11-19): every check passed (section 2).
- Pairwise alignments done (section 4): 28 runs in `PW_v1`.
- Zip `007`'s first check run (`checks/20261125-024645`) failed 27 of the 28 runs on one comparison only. Its rule took column
  11 to count every alignment column, but column 11 leaves out ambiguous bases, which minimap2 counts in the `nn` tag: the
  differences were 100, 200 or 300 bases, NCBI's 100-N runs for assembly gaps. Every `cs` string rebuilt both genomes base
  for base and agreed with its CIGAR; the reference has no letters other than A, C, G, T and N. The same zip's two tables
  were left out of git by `.gitignore` (`data/`), so the summary could not start. Zip `008` fixes both; the checks rerun.
- Zip `008`'s check run (`checks/20261125-030421`): 24 of 28 runs passed every exact check; the ambiguous bases counted by
  minimap2's `nn` tags (2,474,206) equal the N columns counted from the genomes. The four failures were N facing N inside
  matched runs, which column 10 does not count as residue matches, in three Georgia Tech assemblies aligned to the Georgia
  Tech reference.
- Zip `008`'s summary (`summary/20261125-030423`): 50 of 55 scored units agreed. The five disagreements: `YH_YH1m` and
  `YH_YH2f` on 20a and 20b, from the whole-chromosome background rule; and `DT_SAMEA123396444`'s first LG9 breakpoint.
  `YH_YH1m`'s breakpoint intervals equal Supplementary file 4's to the base on 2, 11a, and the first of 9 and 13. The Y
  haplotig `YH_LG10Y` is normal on LG10 (other strand 0.009), as the genotypes imply (the X inverted, the Y normal). Zip
  `009` changes the rules (section 6, owner to be told); the checks rerun.
- Zip `009`'s checks pass (`checks/20261125-033145`, `summary/20261125-033146`): 28 of 28 runs pass every exact check; 55 of
  55 scored units agree; 131 of 138 reported units agree. Of the 30 scored breakpoints (all YH), 8 observed intervals equal
  Supplementary file 4's to the base and 25 inverted-stretch ends lie inside the published intervals; the other 5 lie up to
  570 kb away. The findings for project 2b are drafted for the coordinator (section 7).
- **Gate 3** (2026-11-24): question 12 named minigraph; corrected to Minigraph-Cactus, with the reasons recorded in section
  6 (no builder comparison: the owner dropped it); completeness and accuracy mapped onto section 5's checks. Question 13:
  the subgraph relation was right; what `--clip` and `--filter` remove was explained; `--filter` is not used. Question 14
  explained: the job store and `--restart`, per-chromosome steps, and the resource options, confirmed in the 4.0.0 help.
- Chromosome graph runs (2026-11-25), each the reference and the seven, all exit 0 with `--validate` passed: LG8 24 min, 2
  CPU-hours, largest process 8.8 GB; LG9 43 min, 5 CPU-hours, 8.7 GB; LG20 33 min, 3 CPU-hours, 7.0 GB; 1.0-1.3 GB of disk
  each. Every chromosome sequence is complete in its full graph. Left out of every graph, as unassigned or ambiguous, were
  only the extra unplaced scaffolds that the pairwise assignment had added (for example 4 of `YH_YH1m`'s, 2.75 Mb, on LG20):
  Cactus's thresholds are stricter than ours. On LG20, the deletion filter removed 589 mapping lines (2.48 Mb of matches)
  and the clip phase severed 4 of 16 reverse-strand runs. Zip `011` checks the three graphs.
- Zip `011`'s graph checks (`graph/GR_v1/checks/`): exact, 6 of 6 graphs (1.70 billion bases spelled). Accounting: every base
  count equals Cactus's; only fragment counts differed, from our counting of walks rather than contiguous pieces. Known
  features: 19 of 21 scored units agreed; `YH_YH1m` and `YH_YH2f` on 20b disagreed on the first breakpoint only, from the
  25 kb overlap of their 20a and 20b segments. Reference-only stretches: everything no PAF covers is reference-only in the
  graph too (99.9-100%), but the graph has more reference-only sequence (1.0, 2.6 and 1.9 Mb on LG8, LG9 and LG20, of which
  9-65% is PAF-only), and our count agrees with Cactus's `refgaps.bed` within 1-2%: the graph leaves some reference
  unaligned that minimap2 aligned. Clipping removed up to 21.8% of a chromosome's input (`MZ_NMetZ`, LG9, 9.85 Mb); LG9's
  graph is 83.3 Mb full and 54.1 Mb clipped. DT's first LG9 breakpoint: 14.50-14.61 Mb in the graph, 15.11-15.24 Mb in the
  PAFs (reported). Zip `012` fixes the fragment count and the interval rule; both checks rerun before the whole-genome
  subset run.
- Zip `012`'s reruns (2026-11-25) pass: PAF, 55 of 55 scored units; graph, exact 6 of 6, accounting 3 of 3, known features
  21 of 21.
- Whole-genome subset run (`graph/GR_v1/subset`, 2026-11-25/26): exit 0 with `--validate` passed; 368 min, 55 CPU-hours,
  largest process 68.2 GB; `--viz` images for each chromosome. Left out of every graph, as unassigned or ambiguous: 0.02-13.7
  Mb per assembly (at most 1.4% of a genome, `MZ_NMetZ`), mostly unplaced scaffolds, some of them large (3.58 Mb), and in
  four assemblies a 16.6 kb contig, the size of the mitochondrial genome. Zip `013` adapts the graph checks to
  whole-genome runs; they run next.
- Zip `013`'s check of the subset graph: exact, 2 of 2 graphs (14.66 billion bases spelled). Accounting: every base and
  fragment count equals Cactus's; one 127 kb `YH_YH2f` contig touches no reference node, so our check could not name its
  chromosome. Known features: 53 of 55; `YH_YH2f`'s first breakpoints of 11a and 2 missed the published intervals by 1.7
  and 5.2 kb. Reference-only stretches: the one-directional pattern on every chromosome, including LG2's left arm (11.0
  Mb) and the reference's unplaced contigs, few of which any assembly pairs with after the chromosome split. Assignment:
  Cactus and the PAFs agree on every chromosome-scale contig; they differ on two small contigs (0.01 and 0.13 Mb). Zip
  `014` adds the 10 kb tolerance and the other changes of section 6; the checks rerun.
- Zip `014`'s reruns (2026-11-26/27): PAF, 55 of 55 scored units agree; subset graph, exact 2 of 2, accounting 1 of 1
  (one unanchored contig, 127,327 bp, takes Cactus's chromosome), known features 55 of 55. Breakpoint intervals shared by
  the carriers in the subset graph (reported, for project 2b): 20a's first, 8 bp across `DT`, `RC` and both YH (published
  7.1 kb); 2's first 8 bp and second 53 bp; 9's second 212 bp; 10's second 497 bp; 20b's second 510 bp; the 11a/11b
  junction 55 kb (published 38 bp). On 9's first breakpoint, `DT`'s interval (14.51-14.61 Mb) and YH's (14.92-14.97 Mb)
  do not overlap.
- Gate 4 (2026-11-27). Question 15, corrected from "checked by the scripts" to the exact spelling of each walk against its
  input, the reference walk's form, the accounting against Cactus's tables and Cactus's `--validate`. Question 16, corrected
  from "breakpoints, inversions and insertions/deletions" to the scored states and YH breakpoints and the reported features
  of section 5; insertions and deletions are measured, not known features. Question 17: recurrence across assemblies is
  evidence, not proof (an inversion can be private or polymorphic; an error can recur across builds from one pipeline);
  project 2b decides, this project reports and flags through the coordinator.
- Full graph (`graph/GR_v1/all`, started 2026-11-27): exit 0 with `--validate` passed; 1,575 min (26.3 h), 475
  CPU-hours, largest process 70.4 GB. Written: the full GFA, the GBZ with its snarls, the HAL, the `--viz` images and the
  per-chromosome odgi graphs (`all.chroms`). Cactus's warning lists contigs left out of every graph as unassigned or
  ambiguous in every assembly shown. The largest: `MZ_UMD2025`, 101 contigs, 45.3 Mb, including the B chromosome
  (`CM105978.1`, 26.7 Mb, ambiguous); ambiguous scaffolds of 11.0 Mb in `CV_CV1m`, 12.1 Mb in `MC_MC2f`, and 6.2 and 3.2 Mb
  in `RC_005m`. A 16.6 kb contig, the size of the mitochondrial genome, is left out in most assemblies. Against the subset
  graph: `DT_SAMEA123396444` and `AC_SAMEA123396441` unchanged; `MZ_MZ4f` one contig more (37, 5.84 Mb), `MZ_NMetZ` one
  fewer (33, 12.39 Mb). Zip `016` adapts the graph checks to a run without a clip graph.
- Zip `016`'s check of the full graph (2026-11-30; 72 min, 53.5 GB): exact, 1 of 1 graph (23.88 billion bases spelled);
  known features PASS, 55 of 55 scored units. Accounting: every base and fragment count equals Cactus's; one `MZ_UMD2025`
  contig with no bases in the graph is labelled `chrOther` by Cactus and no chromosome by our check (zip `017`); 4 contigs
  (1.34 Mb) touch no reference node. `YH_LG10Y`'s one contig (27.69 Mb) is in LG10's graph, where the PAF places it.
  Reported: `CV_CV4f` 20a normal and 20b unresolved (0.466), as in the PAFs; `CV_CV2f` and `MC_MC3m` 20a and 20b unresolved
  in the graph though inverted in the PAFs (being looked into). Assignment: Cactus and the PAFs agree on every
  chromosome-scale contig; Cactus leaves out large scaffolds the PAFs place, among them the B chromosome (26.7 Mb; the PAF
  puts 49% on LG3), 12.1 Mb in `MC_MC2f` (58% on LG2), 11.0 Mb in `CV_CV1m` and 5.7 Mb in `YH_YH7f` (mostly on the
  reference's unplaced contigs).
- Breakpoint intervals shared in the full graph (reported, for project 2b): 20a's first, 9 bp across 13 assemblies of six
  species (published 7.1 kb); 2's first 8 bp and second 64 bp, and 10's second 481 bp, across the three YH. 11a's first
  breakpoint starts at 8,304,767-8,304,769 in AS, MC and YH alike, 1.7 kb past the published interval. LG9's first
  breakpoint differs by species: `DT` 14.51-14.61 Mb, `MC` 14.83-14.85 Mb, YH 14.92-14.96 Mb and AS 14.88-14.97 Mb, while
  the three CV share none; its second lies at 32.763 Mb in YH and `DT` but 32.45 Mb in `MC`.
- Zip `017`'s rerun of the full graph's checks (2026-11-30): exact 1 of 1, accounting 1 of 1 (one contig with no bases in
  the graph takes Cactus's label), known features PASS on 55 of 55 scored units; `YH_LG10Y` normal on LG10, the Y-like
  haplotype in the ancestral orientation. `CV_CV2f`'s and `MC_MC3m`'s LG20 contigs (`CM171502.1`, 20.3 Mb; `CM171433.1`,
  17.8 Mb) are in LG20's graph where the PAFs place them, so why the graph leaves their 20a and 20b unresolved is open, for
  project 2b. Outputs: GFA 2.6 GB, GBZ 1.9 GB, HAL 9.8 GB, odgi graphs 16 GB (23), images 22.
- Gate 5 (2026-11-30). Question 18, corrected to the manifest's full content (panel version; assemblies by accession version
  with sha256; reference; tool versions and the image's sha256; commands and parameters; date; outputs with checksums;
  checks passed) and to why a version is never overwritten (it is a record others cite; a change is a new version).
  Question 19, corrected from "details about structural variants" to concrete fields for `alignment` and `graph`, the
  proposed bubble file, and what the coordinator provides (data-root folders and layout, manifest format and validators,
  where the large files live).
- In the image: `halSynteny` v2.2, `halLiftover` v2.2, vg v1.78.0 (help texts in `env/`).
- The bubble variant file (zip `018`, 2026-12-01): exit 0; 30 min, largest process 56.3 GB; 2.8 GB, BGZF with a tabix
  index; vg, bgzip and tabix found in the image. 15,597,253 records: 8,429,069 top-level (LV=0) and 7,168,184 nested (LV
  1 to 8). By record, nested ones included and so overlapping: 11,613,146 SNVs, 3,593,276 small changes and 390,831
  records with an allele differing by at least 50 bp. Zip `019` checks it.
- Zip `019`'s check (2026-12-01): REF, contigs, genotypes and samples exact on all 15,597,253 records; the RS/RD rule failed
  on exactly the 7,168,184 nested records, an error in the rule (section 6), corrected in zip `020`. Top level: 6,306,149
  SNVs, 1,917,365 small changes, and 99,777 insertions, 46,457 deletions and 59,321 complex changes of at least 50 bp. Per
  sample: non-reference alleles at 0.54 million top-level sites in `MZ_NMetZ`, the closest to the reference, to 1.85
  million; missing at 96,059 to 320,838 top-level sites, generally fewer in the Sanger and Cambridge assemblies
  (96,059-149,825) than in the Georgia Tech ones (113,636-298,846), most in `MZ_UMD2025`; `YH_LG10Y` covers 127,749 sites,
  its LG10 haplotig only. Biallelic top-level sites: 3,452,508 carried by one genome, and 24,147 with no called carrier,
  to be explained before those sites are used.
- Zip `020`'s rerun (2026-12-02): exact PASS on all 15,597,253 records. Biallelic top-level sites with 23 carriers peak
  (139,801), mostly where the reference alone differs and `MZ_NMetZ` shares its allele; 25 carriers occur only within LG10
  (1,436), the one chromosome `YH_LG10Y` covers.
- matplotlib 3.11.2 and numpy 2.4.6 (conda-forge) installed in `ga-alignment` (2026-12-02).
- Zip `021`'s tables (2026-12-02), on the full Cactus graph: 3,919,626,558 bp, of which the reference 962,175,383 bp;
  73-172 Mb private per genome, mostly sequence Cactus did not align (largest in `CV_CV2f`, 172 Mb, with 34 Mb of gaps).
  Their SV counts are withdrawn (section 6). minigraph's SV graph: raw 1,884,590,989 bp in 1,453,248 segments; zipped
  1,874,580,901 bp in 1,454,819; built in 7 h 46 min on 48 threads.
- Zip `023`'s landscape (2026-12-02): the SV graph has 1,884,590,989 bp, the reference 51.05% of it; each other genome
  adds 0.50-3.81% (9-72 Mb), the first of each species most. SV alleles: complete deletions 72,750, partial deletions
  127,217, partial insertions 154,728, complete insertions 193,379 (the same order as Quah et al.'s four classes),
  inversions 173 (distinct alleles, 50 bp to 1 Mb). Fig. 3C matches Quah et al.'s pattern: singletons dominated by
  complete insertions peaking at 1-3 kb; alleles carried by nearly all genomes dominated by complete deletions near 1 kb
  (sequence only the reference has). `MZ_NMetZ` carries far fewer non-reference alleles than any other genome, as its
  0.13% divergence from the reference predicts (Kumar et al.'s MZ_GT3.2; the reference is Mzebra_GT3a). The density
  maps were empty over the inversions, which zip `024` corrects (section 6).
- Zip `024`'s landscape (2026-12-03): 281,151 SV units, 12,972,163 leaves, 33 records of 1 Mb or more counted through
  their children; the inversion regions now carry variation at densities like the rest of their chromosomes. SV alleles:
  complete deletions 102,995, partial deletions 180,607, partial insertions 218,244, complete insertions 271,962 (Quah
  et al.'s order), inversions 240. The SV and SNV neighbor-joining trees have the same topology: each species a group;
  pelagic RC and DT together; mbuna beside *A. calliptera*; deep benthic YH and AS together with MC as their sister; CV
  (utaka) on very short branches between the benthics and the rest; the reference beside `MZ_NMetZ`. White on the
  density maps only where expected: LG2's left arm (reference-only) and LG3's poorly covered end. SV alleles fixed per
  pair of members: AS 50,257 and MC 49,531, against 11,376-23,101 elsewhere, which is the twin assemblies and the
  family, not species.
- Zip `025`'s results (2026-12-04). Relationships by family unit (19 genomes): the same SV and SNV tree topology as with all
  25. PCA by family unit: *A. stuartgranti* lies between the shallow benthic MC and the deep benthic YH (Malinsky et al.
  2018: *A. stuartgranti* and *A. steveni* lie between the shallow and deep benthics); YH now at the far end of PC1-2.
  PCA by species (8 RefSeq assemblies): Malinsky et al.'s three radiations on PC1-2. Fig. 6A (SV units placed at POS):
  799,490,157 callable bases; 271,659 of 281,151 SV units callable; observed over expected: coding exon 0.10, 5' UTR
  0.44, 3' UTR 0.53, intron 1.04, upstream 1.25, downstream 1.11, intergenic 1.12 (Quah et al.: exon 0.40, intron 0.98,
  intergenic 1.10). `odgi pav` on three LG10 genes: matrix columns chrom, start, end, name and one per sample (26 in
  LG10's graph); rows not in BED order; the reference 1 everywhere; the MC family identical.
- Zip `026`'s results (2026-12-04). The landscape rerun repeated zip `024` exactly (281,151 SV units, 12,972,163 leaves).
  Fig. 6A: minigraph's bubbles (280,069 of 298,618 callable) give the same ratios as SV units to within 1% (coding
  exons 0.133 against 0.132), so the unit does not explain differences from Quah et al.; on their scale (observed over
  the genome-wide average) introns 1.03 against 0.98, intergenic 1.10 against 1.10, coding exons 0.26 against 0.40,
  though the absolute exon densities nearly match (0.087 against 0.090 per kbp). Coding exons over expected: indels
  0.096, SVs 0.132, MNPs 0.364, SNVs 0.668; indels 1.30 in 3' UTRs; SVs 1.35 upstream. Fig. 6B: genes above 95%, gene
  body 68.5-89.9% and exons 80.5-92.8% (Quah et al.: 83.2-85.6% and 93.5-94.7%); `MZ_NMetZ`, the reference's sibling,
  highest; other M. zebra 76-81%, A. calliptera 73%, the rest 68-72% (gene bodies). All 27,012 protein-coding genes
  placed; in every genome above 95%: 12,849 gene bodies, 17,407 exon sets. Genes free of SVs: 2,892 (10.7%; Quah et
  al.: 17.7%).
- Zip `027`'s results (2026-12-07). Fig. 6C at 50%: 19,513 of 27,012 gene bodies (72%) present in all 25 genomes, 1,138
  (4%) only in the reference. Group-specific density (any states; Pearson dispersion): genome-wide shares follow
  sampling (MZ highest, AS and MC lowest); dispersion 1.4-16.5; hotspots from 0 (CV, all kinds) to 119 (deep benthic
  SNVs); coldspots only where a group's share is large (MZ, AC, RC), the test being lopsided for small shares. Inside the
  inversions, Kumar et al.'s states explain the main patterns: deep benthic (YH+AS) shared states depleted across LG2,
  LG10 and LG13, which YH carries and AS does not; pelagic (DT+RC) depleted across LG9 and LG11, which DT carries and RC
  does not (Blumer et al. 2025: chr 9, 11, 20 shared by all Diplotaxodon and most benthics; chr 2, 10, 13 arose within
  the deep benthics). Not yet explained: deep benthic enrichment in LG11; pelagic enrichment at the start of the LG2 box,
  next to LG2's reference-only arm. Cold clusters on LG3 (MZ, AC, RC) most likely reflect its poor coverage. CV has no
  hot or cold windows: its dispersion is the highest among species (10.7 for SNVs), its three genomes are unrelated, and
  every inversion it carries is shared with other species.
- Zip `028`'s results (2026-12-08). Region tests by circular shifts: 161 of 1,248 at p < 0.05, against about 62 expected
  by chance (q-values pending). Robust, consistent across kinds: YH-only fixed states 4-5 times enriched in the LG2, LG10
  and LG13 inversions, which YH alone carries (p down to 0.0001); deep benthic (YH+AS) depleted across LG2, LG10, LG13
  (0.10-0.43), where YH and AS differ in arrangement; pelagic (DT+RC) depleted across LG9 and LG11 (0.33-0.58), which DT
  carries and RC does not; benthic enriched in LG9 (1.26-1.33; fixed SVs 4.0), which all four benthics carry, and
  depleted in LG10 and LG13; RC enriched in LG20 (1.15-1.19), RC alone combining inverted 20a with standard 20b; LG11
  enriched for states shared by YH, AS and DT (1.73-1.81, p down to 0.0003) and by YH and DT (1.5-1.6), although MC
  carries the LG11 inversion too: a candidate deep-water haplotype (Malinsky et al.'s deep benthic-Diplotaxodon sharing).
  Sweep-like blocks (fixed states high, the share of any specific states low): DT LG16 ~20-32 Mb (460-940 fixed sites
  per Mb against 25-250 elsewhere on LG16), YH LG15 ~29.5-39 Mb, YH LG22 ~7-18 Mb, all mainly small variants; no
  inversion of 100 kb or more in those species there (forward asm5 alignments). CV: fixed SNV blocks across the LG11
  inversion (Kumar et al.: normal or unknown for CV). Artefacts: over-called window hotspots of sparse measures; LG20
  empty for fixed CV, MC and benthic (`CV_CV2f`, `MC_MC3m`); MC's and AS's fixed states follow family and individual
  blocks; LG3 cold clusters (MZ, AC, RC) persist despite the callable flag; MZ and AC fixed hotspots at chromosome ends.
  Structural, reported to project 2b: LG15 ~42.1-42.9 Mb inverted in 23 assemblies against the reference, only
  `MZ_UMD2025` agreeing with it; LG22 ~32.2-38 Mb inverted in `YH_YH1m`, `YH_YH7f` and `MZ_UMD2025`, not in `YH_YH2f`
  or the others; `AS_Sanger`'s LG16 and LG22 stored reverse-complemented.
- Leads for inversion formation (2026-12-08), from the shared breakpoint intervals above. In both double inversions
  the two units share their middle breakpoint (Kumar et al.: 11a/11b at 18,425,177-18,425,215; 20a/20b at
  29,682,528-29,698,815). The graph agrees for LG11 (18,373,075-18,425,215, in all 11 carriers); for LG20 its intervals
  overlap Kumar et al.'s in AS, DT, YH and RC, while MC's (29,659,947-29,673,638) lies 9 kb to the left. RC carries 20a
  alone and shares 20a's first junction (the same 9 bp) with the 11 double carriers resolved in the graph, which suggests
  that 20a formed once and first and that 20b arose in a 20a carrier, breaking again at the same site (within Kumar et
  al.'s 16 kb): a reading for stage 2, resting on the papers' polarity and on a shared junction meaning one origin.
- Zip `030` (2026-12-08): the breakpoint package (section 5, item 11), tested on synthetic genomes with known junctions
  (an inverted repeat at both breakpoints, a 3 bp microhomology, a 25 bp insertion, 7 bp lost, 5 bp duplicated, an
  assembly gap, a reverse-complemented carrier, a terminal candidate); 173 tests. Its run (2026-12-09) was discarded:
  the self-homology maps were too slow (section 6, 2026-12-09).
- Seen in that run's map inputs, to confirm in zip `031`'s tables: `CV_CV4f` has ten junctions within 1 Mb of the LG22
  candidate's left point (32.2 Mb) and none near its right (38.0 Mb): eight strand switches with both sides within
  1 Mb of 32.2 Mb (small inverted pieces, not the 6 Mb candidate) and two jumps of more than 1 Mb along LG22;
  `CV_CV2f` and `CV_CV1m` have 7 and 3 regions there. CV is not an LG22 carrier in zip `028`'s check. Evidence for 2b
  once the tables show it.
- Zip `031` (2026-12-09): the maps corrected (section 5, item 11; section 6); 185 tests. To run on mzebra.
- Zip `031`'s first step stalled again (2026-12-09): the slow inputs kept from zip `030`'s run stalled without `-c`
  too (the student stopped it). The diagnosis (2026-12-10, `slow_maps_diagnosis.txt`): a tandem satellite with a 237
  bp unit at the LG22 candidate's left point (~32.2 Mb), its most frequent 19-mers seen 1,200-3,000 times in a region.
  The stall is chaining over that many seed anchors, not base-level alignment (zip `031`'s premise, that `-c` was the
  cause, was wrong). With minimap2's `-f 0.02`, `CV_CV4f`'s ten LG22 regions map in 0 s (109 hits), as with `-f 0.2`;
  `-f 0.002` takes 20 s (20,755 hits). The 237 bp period matches SATA, the centromeric satellite of African cichlids
  (Franck et al. 1992, *Genome* 35:719-725; Ferreira et al. 2010, *Cytogenet Genome Res* 129:314-322): an inference
  from the period alone, not from its sequence. Whether the array is LG22's centromere needs Blumer et al.'s
  centromeric satellite regions (their table S6, not in the project) placed on the reference. The satellite also
  explains the many junctions near 32.2 Mb in CV, RC and others: alignments fragment in it, so the LG22 candidate's
  left end is weak evidence and its right end (38.0 Mb) the informative one.
- A flaw in zip `031`'s maps, seen in its run's self-test (an inverted 500 bp copy reported as a 2,988 bp hit): without
  `-c`, the two copies of an inverted repeat within one region lie on one anti-diagonal and chain into a single hit whose
  query and target spans are the same, which the repeat table drops as a self-hit. Inverted repeats within one region
  are therefore lost; pairs between regions (the two breakpoints of a large inversion) are not affected. Zip `031`'s run
  goes on (maps across the satellite are stopped at 600 s and reported); zip `033` changes the maps (section 7).
- Zip `032` (2026-12-10): synteny plots (section 5, item 12); 202 tests. To run on mzebra beside zip `031`'s run.
- 2026-11-18: an environment zip mistakenly numbered `alignment_001` was committed here (5d9f9e2) and reverted (f60fbea); the
  same content comes as `004`. The same zip had been pushed to `ga-repeats` by mistake (f15e6dc) and was reverted there.
- The repeat annotation (if it is an input) is not yet produced. Nothing is ready to integrate.

---

## 9. Environment and delivery (from coordinator specification, section 3a)

- Repository `ga-alignment`: `~/GenomeAlignments/ga-alignment` on the laptop and on mzebra (outside Dropbox).
  One person works on it at a time (the server account is shared).
- **Code is delivered as numbered zips** (`alignment_001.zip`, ...) with `MANIFEST.txt`, `INSTRUCTIONS.md` and
  `files/`. On the laptop: `git pull`, unzip the exact file, `rsync` `files/` over the repository (excluding `.git`
  and `config/local.yaml`), `git rm` anything under DELETE, check `VERSION`, commit, push. On the server: `git pull`.
- **Data root:** Dropbox `Apps/GenomeAlignments`, mirrored on mzebra at `~/Temp/GenomeAlignments`. Move version
  folders with the coordinator's `scripts/sync.py` (dry run unless `--go`; never overwrites).
- **Throttling:** every script takes `--threads` and `--max-jobs` (`GA_MAX_THREADS`, `GA_MAX_JOBS`); no limit unless asked.
- Install commands are printed in the conversation with every zip, and specifications are shared as files
  readable in the browser.
- Using the coordinator's code: `docs/USING_COMMON.md` in the coordinator repository (install, configuration, examples, what is missing).
- **Documents in the Claude project:** this specification, `docs/alignment_briefing.md`, `genome_panel_P1.tsv`, `species_context.tsv`
  and `panel_chromosomes_P1.tsv` from the coordinator repository, and the papers and pages of the briefing, Part D, **uploaded by the
  student as PDFs** (items 1–8 required, 9 and 10 may follow).
- Python 3.9 is the minimum for code that uses the common library.
- **`VERSION`** holds the number of the last zip applied, three digits (`032`). Every zip's instructions start by checking `pwd`,
  `git remote -v` and `VERSION` before anything is copied.
- **This project on mzebra:** conda env `ga-alignment` (section 6); Cactus image `~/containers/cactus_v4.0.0.sif` (the v3.3.0 image may be removed), with the
  pull cache and tmp in `~/containers/cache` and `~/containers/tmp`, set per session (`.bashrc` is not edited); working space
  `~/scratch/ga-alignment`; long jobs in `screen`; nobody commits or pushes on mzebra.

---

## 10. Relatedness context

See section 2a.
