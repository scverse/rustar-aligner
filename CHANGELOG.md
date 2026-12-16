# rustar-aligner Changelog

<!--
Release notes are extracted from this file by the release workflow.
Each released version needs a heading of the form:

    ## [Version X.Y.Z](https://github.com/scverse/rustar-aligner/releases/tag/vX.Y.Z) - YYYY-MM-DD

Sections commonly used: Features, Bug fixes, Other changes.
-->

## [Unreleased]

### Bug fixes

- STARsolo `Solo.out/SJ/raw/features.tsv` is a symlink to `SJ.out.tab` by absolute path, as
  STAR makes it (`SoloFeature_outputResults.cpp:45-61`), instead of a copy. With
  `--soloOutGzip yes` (no STAR counterpart) it stays a gzipped file.

- An annotated junction is no longer subject to `--alignIntronMax`. STAR stitches the two
  halves of a junction-insert hit through the annotated junction before any gap test
  (`stitchAlignToTranscript.cpp:18-34`), so a read across an annotated intron longer than
  `--alignIntronMax` is spliced, with `N` in its CIGAR. It was soft-clipped here, or written
  with a `D`. On *C. elegans* with `--alignIntronMax 10000`, 17 reads across a 13,622 bp
  intron now match STAR, as do `SJ.out.tab` and `Log.final.out` (#395).
- An annotated junction shorter than `--alignIntronMin` counts as a junction in the
  short-exon check, as in STAR (`stitchWindowAligns.cpp:98-102`). It was taken for a
  deletion there, so the next junction was read with its annotation and a 2 bp exon between
  them passed: yeast read ERR12389696.6581810 got two extra alignments
  (`5M19N2M93651N143M`, `NH:i:4` instead of 2) and `SJ.out.tab` two extra junctions.
- A gap shorter than `--alignIntronMin` that is an annotated junction is spliced when
  stitching finds it, as in STAR, which looks deletions up in the sjdb too
  (`stitchAlignToTranscript.cpp:216-231`). It gets `N` in the CIGAR, the sjdb score instead of
  the deletion penalty, and a line in `SJ.out.tab`; as in STAR it also still counts as a
  deletion in `Log.final.out`. A read across a 15 bp annotated intron with a mismatch near it
  was unmapped as too short here, or written with a `D`.
- With `--peOverlapNbasesMin`, a junction of the merged read stays a junction in the two
  mates whatever its length, as STAR copies the merged alignment's junctions
  (`ReadAlign_peOverlapMergeMap.cpp:190-195`). An annotated junction shorter than
  `--alignIntronMin` became a `D` with the deletion penalty, so the pair lost 34 points and
  `SJ.out.tab` the junction. As in STAR, such a junction counts one deletion of length 1 in
  `Log.final.out`.
- Under `--alignEndsType EndToEnd`, a pair whose end-to-end mate extensions add more
  than `--outFilterMismatchNmax` mismatches is now "too many mismatches" in `Log.final.out`,
  as in STAR, instead of "too short". STAR's simple stitch through an annotated junction
  (`stitchAlignToTranscript.cpp:18-34`) does not check the mismatch count, so such a pair
  stays `trBest` and fails `mappedFilter` on mismatches; rustar-aligner rejected the stitch
  and reported a lower-scoring single-mate transcript instead. On C. elegans 500k PE 2x150 this moved 437 reads (STAR
  535 / 9,496, rustar-aligner 98 / 9,933 before); alignments are unchanged.
- `--alignEndsType EndToEnd`: a window transcript whose score is 0 or less once the
  genomic-length penalty is added (an extension over adapter, or one stopped by a
  chromosome edge) is kept at score 0, as STAR floors it, and is never the read's best. A
  pair whose transcripts all score 0 is now "unmapped: other" in `Log.final.out`, as in
  STAR, not "too short" (DIVERGENCE.md §5). With `--chimSegmentMin` as well, this moved
  663 of the yeast 10k pairs. Chimeric detection still pairs such a transcript, as STAR's
  `trAll` holds it, unless no transcript of the read scores above 0.
- `--clip3pAdapterSeq`, `--clip3pAdapterMMp` and `--clip3pAfterAdapterNbases` take one
  value per mate, as STAR does; one value still applies to both mates, as for
  `--clip3pNbases`. STAR's paired-end spelling (`--clip3pAdapterSeq AGATCGGAAGAGC
  AGATCGGAAGAGC --clip3pAdapterMMp 0.1 0.1`) failed at startup with exit 2 (#398).
- `--outWigType bedGraph`: the signal is built from the coordinate-sorted BAM's records in
  their order, as STAR's `signalFromBAM` reads `Aligned.sortedByCoord.out.bam`, instead of
  per read during alignment. Adding the same `1/NH` weights in another order can change a sum
  in its last bit, and STAR starts a new bedGraph line on any change, so
  `Signal.UniqueMultiple.*.out.bg` had a few runs where STAR writes two lines with the same
  printed value (#407). Records the BAM leaves out (past `--outSAMmultNmax`) no longer add to
  the signal, single-mate alignments of a pair now do, and the RPM counters are STAR's: `+1`
  per record with `NH:1`, `+1/NH` per record with a larger `NH`. As in STAR, `--outWigType`
  now requires `--outSAMtype BAM SortedByCoordinate`.
- STARsolo `--soloMultiMappers` groups the genes of a multi-gene UMI as STAR
  does (`UniqueAndMult-*.mtx` only). A UMI's gene-ambiguous reads count for
  the genes they all map to, not for every gene any of them maps to, and a
  UMI whose reads share no gene is not counted. With `--soloUMIfiltering`, a
  UMI that the cell's unique-gene reads already use is not counted again
  (for `MultiGeneUMI_CR`, the UMI after 1MM_CR correction). The unique counts
  are added once to the multi part, which is summed in UMI order, with each
  UMI's genes in the order of STAR's libstdc++ `unordered_map`
  (`src/solo/libstdcxx_hash.rs`), as STAR writes it.
- `--soloCellReadStats` takes STAR's values, `None` and `Standard`, and
  `CellReads.stats` is STAR's, byte for byte, for `Gene` and `GeneFull`:
  - each feature counts its own flags: `featureU`/`featureM` from its own
    genes (`featureM` without `--soloMultiMappers` too), `exonic` for `Gene`
    when the read has a gene and never for `GeneFull`, which STAR does not
    classify; STAR sets no `intronic`, `exonicAS` or `intronicAS` there;
  - barcodes resolve as when counting: a 1MM correction rejected by
    `oneExact` or a 1MM_multi barcode the posterior cannot pick goes to
    `CBnotInPasslist`, a resolved 1MM_multi barcode to its cell under
    `cbMMmultiple`; reads with no barcode match or a rejected UMI are in
    `CBnotInPasslist`;
  - `nUMImulti` and `nGenesMulti` are the first `--soloMultiMappers`
    method's multi-gene totals, and a cell no feature record went to
    shows 0 for all four totals;
  - rows come in the order of STAR's libstdc++ `unordered_map`
    (`src/solo/libstdcxx_hash.rs`), filled in read order, with a thread
    count of 1 or more.
- STARsolo `--soloCBwhitelist None` writes the count matrices, as STAR does: each feature's
  barcodes are those of its counted reads, sorted, and `Velocyto` and the `CB` tag follow STAR's
  use of the last feature's list (Velocyto's cells are the Gene feature's indices). Any
  `--soloCBmatchWLtype` is accepted, as nothing is corrected, and the CB+UMI Q30 is STAR's
  `-nan`. On mouse chr19 (`Gene GeneFull SJ Velocyto`, sorted BAM with `CB`/`UB`), every file of
  `Solo.out` and every BAM record match STAR; only `Barcodes.stats` was written before.
- STARsolo `--soloCellFilter CellRanger2.2` (the default) and `EmptyDrops_CR`: the UMI threshold
  of the simple cell calling is STAR's `round(nUMImax / maxMinRatio)`, at least 1; it was rounded
  up, so a robust maximum of 11 UMIs, for one, called cells from 2 UMIs where STAR calls them
  from 1.
- A pair with one aligned mate is no longer reported as one unique location. Single-mate
  alignments now compete with pairs for the score range, the primary and `NH`, and pass the
  same `mappedFilter` and `--outFilterMultimapNmax` checks: a mate in a 3-copy repeat gets
  `NH:3 MAPQ:1` on all 3 copies. The unmapped mate's record is written only under
  `--outSAMunmapped Within`, after the read's alignments; `Within KeepPairs` writes one after
  each single-mate alignment. `NH` of a pair also counts alignments past `--outSAMmultNmax`.
- A pair whose mate is clipped away entirely (for example by `--clip3pAdapterSeq`) is still
  aligned, as in STAR: the other mate maps alone, with the mate unmapped, instead of the
  whole pair counting as unmapped "other". Only a pair with both mates clipped away is skipped.
- A read of a pair with a single-mate alignment gets its tags like any other read (the
  "single-mate" residual of DIVERGENCE.md §5). Its mapped records carry WASP
  `vW`/`vA`/`vG`, `--outSAMsplicingStatus` `sp` and STARsolo `GX`/`GN`/`gx`/`gn`/`sF`; the
  unmapped mate's record carries none, as in STAR. Checked against STAR 2.7.11b on 50k
  C. elegans pairs, 8k of them with single-mate alignments: the WASP tags and the solo gene
  tags and counts (`Gene` and `GeneFull`, `--soloBarcodeMate 1`) now match. Found on the
  way, and fixed with it:
  - WASP `vA`/`vG` list a reverse pair's left mate (mate 2) first, as STAR does; `vW` tries
    the allele combinations in STAR's order, which decides between codes 4, 5 and 6; and
    `vA`/`vG` are written on every alignment of a multimapper that overlaps a variant, also
    when its primary does not. These changed ordinary pairs too, and the last two
    single-end reads.
  - STARsolo classifies a mate-2-only alignment on the strand of STAR's read, the reverse of
    mate 2's own strand, for its gene tags and its counts.
- STARsolo with the barcode read in mate 1 (`--soloBarcodeMate 1`, `--clip5pNbases`): the
  records of an unmapped pair under `--outSAMunmapped Within` keep mate 1's clipped barcode
  bases in SEQ and QUAL, as STAR writes the reads as they were read. 79 records of 50k
  C. elegans pairs lacked them.
- `--quantMode GeneCounts`, paired-end: a read whose one alignment is a single mate is
  counted on that mate's genes, on the strand of STAR's read (a lone mate 2 counts on the
  reverse of its own strand), instead of under `N_unmapped`. On 50k C. elegans pairs,
  `N_unmapped` was 5938 where STAR has 79, and 329 gene lines differed.
- STARsolo `--soloFeatures SJ`, paired-end: the junctions of a read whose one alignment is a
  single mate are counted, as in STAR; only a pair with both mates was.
- `--quantGeneCoverage Yes` (`GeneCoverage.out.bin`, a rustar-aligner extension) counts a pair
  whose one alignment is a single mate as a fragment of that mate, as `GeneCounts` now does;
  only pairs with both mates were counted.
- `--quantGeneSplicing Yes` (`ReadsPerGeneSplicing.out.tab`, a rustar-aligner extension) follows
  `GeneCounts` for a pair whose one alignment is a single mate: it is classified from that
  mate, on the strand of STAR's read, instead of counted as unmapped.
- The four alignment residuals of DIVERGENCE.md §5 are fixed. On the parity
  suite's yeast (10k and 100k, SE and PE, chimeric, `--outSAMunmapped
  Within`), human chr21 (SE, PE) and fusion runs, alignments, `SJ.out.tab`
  and `Log.final.out` now match STAR 2.7.11b, mate order included.
  - `nM` is STAR's mismatch count as accumulated while stitching, not a
    recount of the final alignment. The two differ when a junction scan moves
    a junction back over bases already counted as mismatches against the
    intron: STAR counts them again and keeps both counts.
  - The two mates of a pair are written in STAR's order: the one on the
    forward strand first, so mate 2 leads when mate 1 is reverse. Every
    paired alignment was mate 1 first before, about half of STAR's.
  - A pair whose two alignments share their mate positions but place an
    indel or junction differently inside one mate is no longer collapsed to
    one alignment. The extra mate-2 dedup that did it is gone; STAR's window
    dedup compares the whole pair.
  - A read is dropped as "other" when a window full of anchors receives one
    more align, whatever that align is (STAR's
    `MARKER_TOO_MANY_ANCHORS_PER_WINDOW`). A non-anchor arriving there was
    skipped instead, so the read could map or count as "too short".
- The two STARsolo residuals of DIVERGENCE.md §5 are fixed. On the parity
  suite's mouse chr19 runs every `Solo.out` file matches STAR 2.7.11b.
  - STARsolo `--soloMultiMappers EM` is STAR's EM: it starts from the unique
    counts plus the uniform spread, zeroes values below 0.01 at the start of
    each round, and stops once no gene moves by 0.01 (or after 101 rounds),
    so a gene can keep a value below 0.01. Every gene of a cell's unique or
    multi-gene counts is written to `UniqueAndMult-*.mtx`, a zero included.
  - A gene-ambiguous read whose barcode has several 1MM whitelist matches is
    kept for `--soloMultiMappers` and its barcode resolved at counting time,
    as for a unique-gene read; one it cannot resolve counts as
    `noTooManyWLmatches`. It was dropped before.
  - `--soloUMIfiltering` applies to the STARsolo `SJ` feature as it does to
    genes: a read that crosses two junctions is one UMI on two features, a
    tie `MultiGeneUMI_CR` drops.
- `--alignEndsType EndToEnd`, `Extend5pOfRead1`, `Extend5pOfReads12` and
  `Extend3pOfRead1` on paired-end reads: both ends of a mate are extended while
  the pair's transcript is stitched, so the extension's mismatches count in the
  pair's score and limits, as in STAR. The inner ends of the mates were left
  soft-clipped (`96M4S`, `AS:190` where STAR has `100M`, `AS:182`), and a mate
  that cannot reach its end could be clipped into a pair. A single-end read that
  runs past a chromosome end now counts as unmapped "other", as in STAR.
- `--peOverlapNbasesMin` with `--alignEndsType EndToEnd`: a pair whose
  overlapping mates hang over a chromosome edge maps soft-clipped at the edge
  (`1S99M` / `100M`), as in STAR, instead of staying unmapped. The merged
  read's transcript that hits the edge is kept at score 0, unextended, and
  every transcript of the merged read is split back into mates and rescored,
  not only the best ones.
- `--peOverlapNbasesMin`: a pair whose merged mates protrude past each other
  (mate 2 forward at 535973, mate 1 reverse at 535972) is written to SAM
  without the proper-pair flag 0x2 (161/81, not 163/83), as in STAR. The flag
  now follows STAR's SAM test, where the first mate may not start before the
  second nor end after it beyond its soft clip; BAM output keeps 0x2 on every
  pair, as STAR's does. On 500,000 2x150 C. elegans pairs, 6,015 pairs had
  the wrong flag.
- `--peOverlapNbasesMin`: the alignments of a merged pair keep the merged
  read's window order, and the primary is the first best-scoring one, without
  the shorter-span tie-break of stitched pairs, as in STAR. On the same
  C. elegans pairs, 25 multimapping pairs had another primary or order.
- `--peOverlapNbasesMin`: the score of a merged pair takes its genomic-length
  penalty over STAR's span, first exon start to last exon end in transcript
  order, not over the pair's extent. Mates that protrude past each other
  (mate 1 at 749391, mate 2 at 749281, 150 bases each) score `AS:i:287` as in
  STAR, not 286.
- `--peOverlapNbasesMin`: `Log.final.out` counts the insertions and deletions
  of a merged pair as STAR does, from the merged read: an indel where the
  mates overlap counts once, and each deletion counts as 1 base long, since
  STAR sets the deletion length to the deletion count there. The average
  lengths on the C. elegans pairs are now STAR's 1.07 (deletions) and 1.06
  (insertions), not 1.30 and 1.04.

- `--alignMatesGapMax` limits the gap between the mates, as in STAR, not the
  fragment span. A pair with mates at 33713 and 33997 (gap 184) was reported
  unmapped "too short" under `--alignMatesGapMax 300`; STAR maps it. A pair
  is also flagged proper (0x2) whatever its span.
- Window bins are capped by the index's `genomeChrBinNbits`, as in STAR. The
  cap was skipped when `--alignIntronMax` and `--alignMatesGapMax` were both 0,
  and read the command-line value rather than the index's, so genomes of many
  small contigs lost reads as "too short" and reported repeats as unique. The
  bin size now also uses STAR's integer divisions (`--alignIntronMax 1450`
  gives 8, not 9).
- Chimeric detection no longer hangs on one read. `place()` turned a negative
  block length into a huge one when the trailing segment ended before the
  leading segment's last block (seen with `--chimJunctionOverhangMin 1`). Such
  a candidate is now rejected. STAR crashes on the same read (DIVERGENCE.md
  §1.9).
- `SJ.out.tab` is written even with no junction, as STAR writes it empty.
  Before, a run without junctions left no file, which fails pipelines that
  expect it.
- SAM output now reports a failed final write. The last buffer was flushed
  when the writer was dropped, which discards errors, so a full disk could cut
  `Aligned.out.sam` with exit code 0. The `Log.out`, genome `Log.out` and
  `Log.progress.out` writers flush the same way now.
- `Unmapped.out.mate*` names are written as STAR writes them: `@q9 0:N: ` for single-end reads, and `@p 0:N:  10` / `@p 1:N:  10` for pairs, with the filter flag read from the FASTQ name line and whether each mate mapped. A FASTQ mate 2 record carries mate 1's name, and a pair's records are no longer clipped.
- FASTA reads are accepted, in one or several lines, mixed with FASTQ, as in STAR. Their records have `*` for quality, and they go to `Unmapped.out.mate*` as FASTA.
- A blank line at the end of a read file no longer stops the run. A blank line with reads after it is an error. See `DIVERGENCE.md` §4.8.
- Mates named `SRR1.5.1` / `SRR1.5.2` are accepted as a pair. `SRR1.1` / `SRR1.2` are still refused, since there the number is the read's.
- Both records of a pair carry mate 1's full name as QNAME, as STAR does. A `_1`, `.R1` or `.1` suffix was removed from it.
- Sort spill files stay in the output folder when `--outFileNamePrefix` ends in `/`. They went to the folder above it.
- `--outBAMcompression -1` compresses like level 1, as STAR does. It wrote uncompressed BAM.
- Streamed FASTQ input (FIFOs, `<(...)`, `/dev/stdin`) fails instead of passing
  for complete. A compressed stream cut in a way the FASTQ parser took for a
  clean end of file (gzip trailer, member header, or decoded text ending on a
  record boundary) is an error, and so is a `--readFilesCommand` that exits
  non-zero. A read whose quality line is shorter than its sequence, what plain
  text cut in the quality line looks like, gets STAR's error rather than a
  panic. `--twopassMode Basic` on a stream now stops at once with a message; it
  used to block forever or exit 0 with a second pass of 0 reads, as STAR 2.7.11b
  does (`DIVERGENCE.md` 4.6). FASTQ read errors name the file.
- `--readFilesCommand` takes what STAR takes. The value used to be a program
  name, so `'gzip -dc'`, `gunzip -c` and `-` all failed with `No such file or
  directory`. It is now a shell command line, in one value or several, run by
  `/bin/sh` on each read file, and a first value of `-` means no command
  (`DIVERGENCE.md` 4.7).
- `NH` of a single-end read counts every locus, also when `--outSAMmultNmax`
  writes fewer, as it already did for pairs. A read with 3 loci under
  `--outSAMmultNmax 2` had `NH:i:2`, STAR writes `NH:i:3`.
- A read whose FASTQ name has the Illumina filter flag (`@r1 1:Y:0:ACGT`) gets
  SAM flag 0x200 (not passing quality control) on all its records, mapped or
  unmapped, and on both mates (from mate 1's name), in SAM, BAM and
  `Aligned.toTranscriptome.out.bam`, as STAR does. It was never set.
- SEQ keeps the read's own letters, as STAR does: lowercase bases and IUPAC
  codes other than N (`R`, `y`, ...) were written as uppercase `ACGTN`. On
  the reverse strand they are reverse complemented with their case, as
  STAR's `revComplementNucleotides`. BAM keeps the IUPAC codes (its 4-bit
  code has no case). `Unmapped.out.mate*` has the read's letters too, for
  FASTQ and FASTA input. Reads in plain `ACGTN`, the usual case, take no
  extra work.
- A junction near the genome's start or end no longer stops the run. `sjdb flanking window ... donor underflows` was fatal, for a GTF at `genomeGenerate` and for a novel junction after pass 1 of a two-pass run, while the same flank on a later contig simply read spacers. A flank before the genome's start reads spacers, and one past its end reads what STAR reads there: the reverse strand at `genomeGenerate`, the index's own junction flanks and then spacers at mapping. A junction closer to the genome's start than `--sjdbOverhang` aligns at its own coordinates: the donor was placed `--sjdbOverhang` minus the start bases too far right. See `DIVERGENCE.md` §3.5.
- On-the-fly insertion that drops an old junction rebuilds the SAindex. It used to keep stale values, which misdirected seeds and could panic mid-alignment.
- A damaged index is refused at load. A short `SA` or `SAindex` used to read as zeros or panic mid-run, and garbage in `chrLength.txt` or `chrStart.txt` panicked. See `DIVERGENCE.md` §4.10.
- Two alignments of a read with the same score and span, such as a 1 bp
  insertion placed at either end of a homopolymer (`2S122M1I25M` and
  `2S123M1I24M`), come in STAR's order, so the same one is primary and `HI:i:1`.
  Seeds that start at the same read position stay in the order they reached
  the window, as in STAR's `assignAlignToWindow`; the stitcher re-sorted them
  longer first, which changed the order its recursion found the two
  alignments.

### Other changes

- Faster alignment, with unchanged output. The stitcher backtracks on one
  transcript instead of cloning it at each branch, and caches flank
  extensions in windows of 25 or more seeds. The junction scan copies its
  bases into buffers and stops once no later position can win. Transcript
  dedup compares CIGAR operations without formatting strings, and the
  splice-junction database uses `FxHashMap`. The PR (#346) has the
  measurements.
- MSRV raised from Rust 1.89 to 1.91.
- `test/parity_suite.sh` runs on macOS. It called GNU `time -f`, compared a
  padded `wc -l` count, and passed `zcat`, which on macOS reads only `.Z`
  files: both tools read 0 reads, exited 0, and every comparison came out
  "identical". It now times with Python, uses `gzcat` where it exists, and
  `parity_compare.py` warns when either tool read 0 reads.
- Dead code removed: the per-seed pre-extension scoring block in the stitcher,
  which ran for every window and whose result was discarded; the reverse-strand
  branches of the stitcher and junction scan, unreachable since windows are
  stitched in forward coordinates; and `BufferedBamRecords`,
  `SamWriter::write_alignment`, `Seed::find_paired_seeds`,
  `Seed::get_genome_positions`, `combined_transcript_for_projection`,
  `parse_gtf`, `extract_junctions_from_exons`,
  `AlignmentScorer::score_gap_with_strand`. **API removal.** The stdout writers
  are now the file writers on another output (`SamWriter<W>`, `BamWriter<W>`,
  `SortedBamWriter::create_stdout`), so `--outStd SAM` gets the file writer's
  `[SAM-MISMATCH]` check. Output is unchanged.
- The four read loops (single-end, paired-end, STARsolo, STARsolo paired) share
  their per-read output rules, statistics, pair records, decoder thread and solo
  consumer; single-end and paired-end share one writer stage. Output is unchanged.
- Third-party notices completed. `LICENSES/` gains the licences of code
  ported from DegNorm (MIT) and David Elworthy's `sgt.h` via STAR (BSD
  2-clause), and of libc++ (Apache 2.0 with LLVM Exceptions), whose random
  number behaviour `libcxx_rng.rs` reimplements; the files name them; `src/solo/sgt.rs` carries Elworthy's full notice, as his
  licence requires of source copies. The release archives and the Docker
  image now include `LICENSES/` (and the image `LICENSE`), since the notices
  of STAR and the others are required in binary distributions too. The
  crate's declared licence is now `MIT AND BSD-2-Clause`, since
  `src/solo/sgt.rs` is a port of BSD 2-clause code.

  The release archives and the Docker image also ship
  `THIRD_PARTY_LICENSES.md`, the licence notices of every crate linked into
  the binary (including the C libraries libdeflate and mimalloc that two of
  them compile in), generated by `scripts/third-party-licenses.sh` with a
  pinned, checksum-verified `cargo-about`. Only permissive licences are
  accepted (`about.toml`); a CI job runs the same generation, so a
  dependency under any other licence, or a changed licence file, fails on
  the pull request that brings it in.

- ruzstd 0.9.0 → 0.9.1 for RUSTSEC-2026-0344 (a small zstd input could
  exhaust memory). Only builds with the optional `zstd` or
  `compressed-input` feature contain ruzstd; the default build does not.

- noodles 0.113 → 0.116 and noodles-bgzf 0.49 → 0.51, bumped together. The
  direct `noodles-bgzf` dependency exists only to enable its `libdeflate`
  feature; bumping one without the other puts two copies in the tree, and
  noodles then writes BAM through the copy without libdeflate. BAM output is
  byte-identical before and after. (0.117 needs Rust 1.91.)

- Production genome indexing now enables caps-sa 0.7's bounded geometric LCP
  memoization through its stable policy API. On the complete ruSTAR-shaped
  GRCh38 plus GENCODE v50 fixture (6.56 billion symbols, 6.18 billion retained
  suffixes, 1.40 million segments, 32 physical cores), the final caps-sa 0.7
  implementation built the SA in 172.953 s versus 267.592 s for its original
  0.7 baseline: 35.4% faster, with peak RSS reduced from 10,512,408 to
  9,169,892 KiB. The complete output hash was unchanged.

- The splice-junction sorts that produce `SJ.out.tab`, the `SJ` solo-feature
  rows and the `BySJout` survivor set now order on the whole key (chromosome,
  start, end, strand, motif) rather than on coordinates alone. The counts come
  from a `DashMap`, whose iteration order varies with hashing and with
  concurrent insertion, so a tie left to that order would have been a file
  that differs between runs or thread counts. `tests/determinism.rs` locks it:
  the same reads at one and at eight threads, and two runs at eight threads,
  produce byte-identical output in single-pass and two-pass mode. Answers #210.

- `cluster_seeds` reuses its window-bin map across reads on a thread instead
  of rebuilding it per read. Merging two windows re-keys every bin in the
  merged span, so the per-read pre-sizing was only a floor and the map
  rehashed; profiling a human 10x run put that rehash at 2.1% of on-CPU time.
  Output-neutral, verified by an empty diff on 20 M read pairs.

### Features

- `--parametersFiles` and `--sysShell` are accepted, as in STAR 2.7.11b.
  Parameter files are read before the command line, which overrides them,
  with STAR's rules for comments, quoted values and errors
  (`Parameters.cpp:418-439`, `Parameters::scanOneLine`). `--sysShell` names
  the shell that runs `--readFilesCommand`. Words after a parameter beyond
  the values it takes are ignored with a warning, in a file as on the command
  line; STAR ignores them without one (`ParameterInfo.h:24-29, 70-72`). They
  were an error before.

- `--outFilterMismatchNoverReadLmax` is accepted (default 1.0), as in STAR
  2.7.11b. It caps the mismatches of a read at this fraction of its length
  (both mates, after clipping), together with `--outFilterMismatchNmax`, in
  the same places STAR does: while stitching and extending, in the mapped
  filter and for `--quantMode TranscriptomeSAM`. On 4 000 reads and 4 000
  pairs with 0 to 9 mismatches each, at 0.04, the SAM records are identical
  to STAR's.

- **`--clipAdapterType CellRanger4` now matches STAR exactly**, both halves of the
  clip (#198). The 5' TSO trim is an overlap alignment against the first 91 bases of the
  read, replicating `ClipCR4`'s Opal call (ACGTN alphabet; match +1, mismatch -2,
  any-vs-N -2, N-vs-N 0; gap open = gap extend = 2; overlap mode with end
  tracking), followed by STAR's acceptance gate
  `S<20 || (S==20 && L>26) || (S==21 && L>30)`. The 3' trim is STAR's scored
  `polyTail3p` scan, replacing a "trailing run of A >= 8" approximation that was
  wrong in both directions (a read ending in 10 A's was trimmed by 10 where STAR
  trims 0; `A*15 + C + A*15` was trimmed by 15 where STAR trims 31). The poly-A
  transcription is taken from Benjamin Demaille's #148 and moved onto the solo
  path, which is where `CellRanger4` is actually reached; #148's `clip_mate`
  wiring is not used and that PR is superseded.

  The overlap alignment comes from [`hyalite`](https://crates.io/crates/hyalite)
  0.4.0 (pinned exactly) — a new dependency, pure Rust with no dependencies of
  its own. Reads are
  scanned a batch at a time via `Database::scan_all`, mirroring STAR's
  `ClipMate::clipChunk`, which aligns the adapter against a chunk of reads in one
  Opal call.

  Both halves are gated against STAR's own C++: `tests/data/cr4_opal_oracle.cpp`
  links STAR's `opal.cpp` and reproduces `ClipCR4` + `ClipMate::clipChunk`
  verbatim, and the committed `cr4_opal_oracle.tsv` is its output over 938 reads
  chosen to straddle both decision boundaries. `cr4_tso_matches_star_opal_oracle`
  checks every one against the scalar path, a forced-SIMD path, and the
  production batch path.

  Measured on 10x mouse chr19 with both tools under `--clipAdapterType
  CellRanger4`: clip-amount differences against STARsolo drop from 154 to **0**,
  and the soft-clipped share moves from 39% (STAR 41%) to 34.9% (STAR 35.0%).
  Default SE/PE alignment is untouched, as `CellRanger4` is opt-in: SE 8788/8926
  and PE 8390 both-mapped / 0 half-mapped, both unchanged.

  The clips run in STAR's `ClipMate::clip` order (`clip::clip_mate_cr4`): fixed
  5' bases, then the TSO (found on the original read, capped at what is left),
  then on the 3' end the fixed bases and then `polyTail3p`. `CellRanger4` now
  also applies outside STARsolo, as in STAR; it was ignored there. As STAR, it
  is refused with two mates and with `--clip3pAdapterSeq`, and
  `--clipAdapterType` takes only `Hamming` or `CellRanger4` (`None` was
  accepted). Plain single-end alignment of the fixture's cDNA reads with
  `CellRanger4`: 21,732/21,732 records identical to STAR.

  With a non-zero `--clip5pNbases`, STAR counts the fixed 5' bases as
  clipped without removing them, so its records place SEQ `clip5pNbases`
  away from the bases it aligned (its own `nM` matches the record only
  after that shift). rustar-aligner removes them and its records describe
  the alignment made; see DIVERGENCE.md §1.7.
- **Bulk total RNA-seq: unspliced targets, splicing-status tag and
  spliced / unspliced gene counts** (rustar-aligner extensions, opt-in, see
  DIVERGENCE.md §1.4 and the "Bulk total RNA-seq" guide; from
  @BenjaminDEMAILLE's #283).
  - `--quantTranscriptomeUnspliced Intron|PreMRNA` adds one `<gene_id>-I`
    target per gene (merged introns plus `--quantTranscriptomeUnsplicedFlank`,
    or the gene body) after the transcripts of
    `Aligned.toTranscriptome.out.bam`; unspliced reads are projected onto
    every compatible target, spliced and unspliced, so a read in a retained
    intron is no longer forced onto the retained-intron isoform. Writes
    `Aligned.toTranscriptome.targets.tsv` and, on request, the unspliced
    sequences (`--quantTranscriptomeUnsplicedFasta Yes`).
  - `--outSAMsplicingStatus Yes` tags genomic alignments `sp:A:S|U|A`
    (spliced / unspliced / ambiguous).
  - `--quantGeneSplicing Yes` writes `ReadsPerGeneSplicing.out.tab` and
    `ReadsPerGeneSplicing.summary.tsv`, using STARsolo's spliced / unspliced
    classification on each read or pair.
  - These are separate rustar-aligner flags, not new values of STAR's
    `--quantMode` or `--outSAMattributes`, so a STAR command line keeps its
    STAR meaning.
  - `--quantGeneSplicing Yes`, `--outSAMsplicingStatus Yes` and
    `--quantTranscriptomeUnspliced` need transcript tables at mapping: an
    index built with a GTF, or `--sjdbGTFfile` at mapping.
- `--sjdbGTFfile` accepts a gzipped GTF, detected by its first bytes, at
  `genomeGenerate`, at mapping and in `--runMode liftOver` (from
  @BenjaminDEMAILLE's #319). STAR reads plain text only (DIVERGENCE.md §4.4);
  plain-text GTFs are read as before, and the outputs are the same either way.
- **DegNorm degradation normalization** (rustar-aligner extension, no STAR
  counterpart, from @BenjaminDEMAILLE's #232; DIVERGENCE.md §1.5).
  `--quantGeneCoverage Yes` records per-gene, per-exonic-base coverage during
  alignment and writes `GeneCoverage.out.bin`; `--degNormCoverageFiles`
  merges two or more samples' coverage files through a port of DegNorm's
  rank-one NMF over-approximation and writes `DegNorm.out/` with
  `DegradationIndex.tab`, `AdjustedCounts.tab`, `RawCounts.tab`,
  `ScaleFactors.tab` and `Summary.txt`. Parameters: `--degNormIter`,
  `--degNormNmfIter`, `--degNormDownsampleRate`, `--degNormMinimaxCoverage`,
  `--degNormSkipBaselineSelection`, `--degNormBins`,
  `--degNormMinHighCoverage`, `--degNormSampleId`. Off by default; alignment
  output is unchanged.
- **FASTQ compression is detected by content, and bzip2 / zstd / xz input is
  available behind features** (from @BenjaminDEMAILLE's #272, #218;
  DIVERGENCE.md §4.5). `--readFilesIn` is sniffed by magic bytes
  instead of by the `.gz` / `.gzip` extension, so a gzip file with any name is
  decoded and a plain file named `*.gz` is read as plain. gzip decoding is
  multi-member aware. New optional Cargo features, all pure Rust, none in the
  default build: `bz2` (`bzip2` with its `libbz2-rs-sys` backend), `zstd`
  (`ruzstd`, multi-frame and skippable-frame aware), `xz` (`lzma-rust2`,
  multi-stream), and `compressed-input` for all three. A build without the
  matching feature stops with an error naming the feature and the
  `--readFilesCommand` alternative. `--readFilesCommand` still takes
  precedence.
- **STARsolo SAM tags and `CB_samTagOut`, as STAR** (from
  @BenjaminDEMAILLE's #226). `--outSAMattributes` now takes
  `CR CY UR UY CB UB gx gn sM sS sQ sF` next to `GX GN`, written in BAM output
  only and in the order given.

  - The gene tags come from the first `--soloFeatures` entry, STAR's
    `samAttrFeature`: `classifyAlign`'s per-alignment gene sets for `Gene`,
    gene-body overlap for `GeneFull` (`ReadAlign_alignBAM.cpp:99-106,
    420-452`). `gx`/`gn` name every gene of their alignment; `sF` is
    `(ovType, genes of the read)`, which for `Gene` is 1 when the read has a
    gene and 0 otherwise, and always 0 for `GeneFull`.
  - `CB`/`UB` come from STAR's readInfo and are written in the
    coordinate-sorted BAM only. Counted reads get their cell and corrected
    UMI. Reads with a valid barcode that are not counted (unmapped, no gene,
    several genes) get the cell their barcode resolves to and the raw UMI, as
    STAR's no-feature records give them; reads with no valid barcode get `-`.
  - On unmapped records the barcode tags follow STAR's fixed order.
  - `--soloType CB_samTagOut` corrects the barcode into `CB` as each read is
    processed, with no counting and no matrices.
  - The refusals are STAR's, in STAR's order and with STAR's text: the
    barcode tags without BAM output, `CB`/`UB` without a sorted BAM or with a
    non-gene first feature, `UB` with `CB_samTagOut`, and `CB_samTagOut`
    with a match type other than `Exact`/`1MM` (so its `1MM_multi` default
    is refused, as in STAR) or with multimappers. `gx`, `gn` and `sF` with SAM
    output are refused too: STAR has no check for them but stops at the first
    SAM record.

  On the 10x v2 mouse chr19 fixture, every tag matches STARsolo on all
  104,045 records of the sorted BAM, unmapped reads included and in record
  order. That holds for the default run, for a scrambled tag order with both
  BAM outputs, for `GeneFull` first, `1MM_multi` with EM multimappers,
  `1MM_Directional`, `Unstranded` and `CB_samTagOut`, and the matrices are
  unchanged.

- **Paired-end cDNA with a separate barcode read.** `--readFilesIn` takes
  STAR's three-file solo layout (`cDNA_read1 cDNA_read2 barcode_read`); a
  third file without `--soloType` is refused with STAR's message. A mate pair
  is one alignment for the Gene feature, as in STAR: one transcript has to
  contain both mates. This also applies to `--soloBarcodeMate 1`, which
  scored each mate as an alignment of its own.

- **`--soloBarcodeReadLength` is honoured.** As in STAR, the default expects the
  barcode read to be exactly CB+UMI long and treats any other length as a fatal
  input error; `0` turns the check off and pads a short read with `N`
  (quality `H`).

- **CLI and output parity: SAM/SJ/read-input knobs and the STAR limit
  surface** — 30 further STAR 2.7.11b parameters. (`--outSAMorder` came from #145.)

  - Implemented: `--outSAMmode` (`Full`/`NoQS`/`None`), `--outSJtype None`,
    `--outSJfilterReads Unique`, `--outSAMheaderHD`, `--outSAMheaderPG`,
    `--outSAMheaderCommentFile`, `--readFilesPrefix`, `--readNameSeparator`,
    `--readQualityScoreBase`, `--outQSconversionAdd`.
  - Refused loudly rather than accepted and ignored:
    `--outSAMfilter KeepOnlyAddedReferences` / `KeepAllAddedReferences` and
    `--readFilesType SAM`, both of which need machinery this aligner does not
    have.
  - Accepted and documented as output-neutral: the `--limit*` family,
    `--outTmpDir`, `--outTmpKeep`, `--runDirPerm`, `--genomeFileSizes`,
    `--outBAMsorting*`, `--readMatesLengthsIn`.

  `tests/parameter_surface.rs` now checks every STAR 2.7.11b parameter name
  against the CLI, so the coverage figure is machine-checked and surface drift
  fails a test.

### Bug fixes

- **`ReadsPerGene.out.tab` stranded columns use each exon's strand.**
  Columns 3 and 4 took one strand per gene, from its first exon, so a gene
  ID with transcripts on both strands put every read in one column. Like
  STAR (`exG.str`, `Transcriptome_geneCountsAddAlign.cpp`), a read now
  counts for a gene in a stranded column when an exon it overlaps is on that
  strand. A transcript with strand `.` is strand 0 in `transcriptInfo.tab`
  and `exonGeTrInfo.tab` (it was 1), and its exons count in both stranded
  columns, as in STAR. STARsolo's `tr_strand == 1` test now treats such a
  transcript as reverse, also as STAR does.

- **STARsolo's stats files as STAR writes them.** `Solo.out/Barcodes.stats`,
  `<feature>/Features.stats` and `<feature>/UMIperCellSorted.txt` were not
  written, SJ and Velocyto had no `Summary.csv`, and the Gene/GeneFull
  `Summary.csv` lacked the Q30 and "Unique+Multiple" lines, printed fixed
  decimals, and computed several values its own way. They now come from
  STAR's counters (`SoloReadBarcodeStats`, `SoloReadFeatureStats`) and its
  `statsOutput`:
  - each read counts once in `Barcodes.stats`, under its final `cbMatch`
    code (a UMI rejection replaces the barcode's); a missing adapter or UMI
    is counted as STAR counts it;
  - the per-feature counts come from STAR's three stages: per read
    (`record`), at counting (oneExact and 1MM_multi rejections) and at UMI
    collapse; Velocyto keeps only the UMIs and cells, as `countVelocyto`
    never sums the rest;
  - "Reads With Valid Barcodes" subtracts both barcode and feature
    rejections; "Reads Mapped to <feature>: Unique" is the counted reads;
    means are integer, medians the element at `nCells/2`, the UMI median
    from every barcode's UMIs;
  - doubles, here and in `UniqueAndMult-*.mtx` (which printed `0.50000`
    for STAR's `0.5`), are written as C++'s `ostream` does;
  - `CB_samTagOut` writes `Barcodes.stats`, and so does a run with
    `--soloCBwhitelist None` (all zeros, as STAR's: it bins reads only
    against a whitelist). That mode still writes no matrices.

  Also: a barcode's exact-match count (used by oneExact and the 1MM_multi
  posterior) now counts only reads whose UMI passed too, as STAR's
  `addStats` does; it counted exact barcodes with a rejected UMI. Across 30
  STARsolo configurations of the 10x v2 mouse chr19 fixture, 453 of 457
  `Solo.out` files are byte-identical to STARsolo's; the other four are the
  `CB_UMI_Complex` homopolymer UMIs of DIVERGENCE.md §1.6.

  STAR's per-line SJ counts are ported too: a junction that is not a matrix
  row counts nowhere, a read with no junction is `noNoFeature` (a
  1MM_multi barcode with junctions was too), and 1MM_multi barcodes on SJ
  records, which were dropped, are resolved by the posterior as for Gene. `CB_UMI_Complex` reads rejected
  twice can land in a different `Barcodes.stats` bin from STAR's
  (DIVERGENCE.md §3.4).

  `CellRanger.summary.csv`, a rustar-aligner extension written whenever
  Gene and GeneFull both ran, is now opt-in: `--soloCellRangerSummary Yes`
  (DIVERGENCE.md §1.8). By default `Solo.out` holds only STARsolo's files.

- **`--soloCellFilter TopCells N` calls cells as STARsolo.** It took the N
  barcodes with the most UMIs. STAR keeps every barcode with at least the
  UMIs of the barcode at index N of the descending list, the (N+1)th, so
  ties are kept (`SoloFeature_cellFiltering.cpp:46-59`). With `TopCells 100`
  on the 10x v2 mouse chr19 fixture STAR calls 106 cells and rustar-aligner
  called 100; the filtered matrices are now identical.

- **`--soloFeatures Velocyto` counts as STARsolo.** It used its own rule (a
  junction means spliced, an intronic block unspliced, anything else
  ambiguous), read by read. It now ports STAR's:
  - each uniquely mapped read is compared with every transcript that
    contains it on the `--soloStrand` strand (`alignToTranscriptMinOverlap`,
    velocyto's 5-base flank, already ported for bulk use in
    `quant/splice_status.rs`);
  - a molecule (cell, UMI, taken from the Gene feature's readInfo) keeps the
    transcripts all its reads share; it is spliced, unspliced or ambiguous by
    STAR's model flags, and dropped if its transcripts span two genes
    (`SoloFeature_countVelocyto.cpp`);
  - all three matrices hold the same (cell, gene) rows, zeros included;
  - `Velocyto/filtered/` is written, for the Gene feature's called cells that
    Velocyto detected (`SoloFeature_cellFiltering.cpp:16-30`), unless there
    are none (`:106-108`).

  On the 10x v2 mouse chr19 fixture the raw and filtered matrices are now
  byte-identical to STARsolo's (spliced/unspliced/ambiguous UMIs 369/57/32,
  against 52/100/362 before), in 10 configurations: Unstranded, Reverse,
  `1MM_multi`, GeneFull listed first, with `CB`/`UB` tags, `1MM_Directional`
  and `Exact` dedup, EmptyDrops_CR, and paired-end cDNA. STAR keeps a readInfo
  per feature (`CB`/`UB` read the first feature's, Velocyto the Gene
  feature's), and so does rustar-aligner now. `--soloFeatures Velocyto`
  without `Gene`, on which STAR crashes, is refused; with `--soloType
  SmartSeq` it is refused with STAR's message.

  `--soloVelocytoAmbiguous` is removed. It was a rustar-aligner extension
  that folded ambiguous molecules into spliced, on the premise that exon-only
  reads land in ambiguous; under STAR's model they are spliced, and ambiguous
  means exonic in one isoform and intronic in another.

- **Paired-end reads with mates of 50 bases or fewer align as STAR.** STAR
  caps the spacing of its seed search starts by the whole read, both mates
  and the spacer (`ReadAlign_mapOneRead.cpp:41-42`); we capped each mate by
  its own length, so a mate of 50 bases or fewer got a second search start
  that STAR never makes, and with it seeds that paired mates STAR leaves
  unpaired (any mate length is affected with a non-default
  `--seedSearchStartLmaxOverLread`). Separately, the primary among equal-scoring pairs is now STAR's
  `trBest` length tie-break over the pair's span in transcript order
  (`stitchWindowAligns.cpp:94`), not over the mates' extent; the two differ
  when the mates overlap. On 100,000 45+45 pairs made from the 10x mouse
  chr19 fixture's cDNA reads, every one of 207,966 records now matches STAR
  (65,144 before; we mapped 16,033 pairs to STAR's 14,590). Yeast 10k SE/PE
  and the human chr21 clean pairs (75-base mates) are unchanged and
  identical to STAR.

- **Several read files per mate, as STAR** (from @BenjaminDEMAILLE's #318).
  `--readFilesIn a_1.fq,b_1.fq a_2.fq,b_2.fq` (e.g. 10x lanes) failed with
  "No such file or directory": the comma list was taken as one path. Each
  entry is now split on commas, `--readFilesPrefix` is prepended to every file
  by plain concatenation (it was joined as a directory), and the files of a
  mate are read in order (`Parameters_readFilesInit.cpp`). With one
  `--outSAMattrRGline` entry per file, each read gets its file's read group,
  in the genomic and transcriptome BAMs. A different file count per mate, or
  an RG count other than 1 or the file count, stops with STAR's message.
- **The gene model comes from the index tables when no `--sjdbGTFfile` is
  given at mapping** (from @BenjaminDEMAILLE's #308). STAR reads
  `geneInfo.tab` and the transcript tables from `--genomeDir`
  (`Transcriptome.cpp:13-18`) and only stops when they are missing;
  rustar-aligner required `--sjdbGTFfile` for `--quantMode GeneCounts` and
  STARsolo `Gene`/`GeneFull`/`Velocyto` even on an index built with a GTF. On
  the yeast 10k reads with the annotated index and no GTF, `ReadsPerGene.out.tab`
  is identical to STAR's, SE and PE. With no annotation at all the run stops
  with STAR's "could not open ... geneInfo.tab" message.
- **A GTF given at mapping gives STAR's transcript order** (from #313).
  Transcripts are sorted by start, then end, then GTF order
  (`GTF_transcriptGeneSJ.cpp`), as in `transcriptInfo.tab`, so the
  transcriptome BAM's `@SQ` lines now match STAR's; they were in GTF order.
  `exonGeTrInfo.tab` in `<prefix>_STARgenome/` keeps STAR's GTF-order
  transcript numbers (#313 as submitted wrote the sorted ones).
- **SAM/BAM records and headers match STAR's** (from @BenjaminDEMAILLE's #306,
  #309, #310, #314, #297 and #305). On the yeast 10k reads, SE and PE, every
  record and every header line other than the two that name the program
  (DIVERGENCE.md §3.3) is now identical to STAR's in all the configurations
  tried: default, `--outSAMunmapped Within` (and `KeepPairs`), a custom
  `--outSAMattributes` order, `All` in BAM, `intronMotif`, an explicit `XS`,
  read groups, `--chimOutType WithinBAM`, both BAM outputs, and user `@HD`,
  `@PG` and comment-file headers. Default records were already identical; the
  default header changes from `@HD VN:1.6` to STAR's `VN:1.4`.
  - Optional tags are written in `--outSAMattributes` order, then RG, XS, vW,
    then NM for WithinBAM (`Parameters_samAttributes.cpp`, `STAR.cpp:188`);
    tags outside the list, such as `SA`, follow them. Unmapped records always
    carry `NH HI AS nM uT` then `RG`, and the transcriptome BAM `NH HI` then
    `RG`. Unspliced alignments get `jM:B:c,-1` and `jI:B:i,-1`. (#306)
  - `MC` (mate CIGAR) and `ch` (WithinBAM chimeric records) are accepted, and
    `All` is STAR's `NH HI AS nM NM MD jM jI MC ch`. (#309)
  - Unmapped records take `AS` and `nM` from STAR's best transcript, MAPQ 0,
    `uT:A:4` for the unmapped mate of a half-mapped pair, and STAR's mate
    fields. (#310)
  - `XS` in `--outSAMattributes` turns on `--outSAMstrandField intronMotif`,
    as in STAR, instead of being dropped; a pair's XS comes from both mates'
    junctions, with the annotated strand for sjdb junctions. (#314)
  - The header follows STAR's layout and text (`samHeaders.cpp`), including
    the transcriptome BAM's `@SQ`/`@RG`-only header. (#297)
  - `--outSAMtype BAM Unsorted SortedByCoordinate` writes both files, and
    `--outStd` sends only the matching output to stdout. (#305)
- `NM:i` counts a base where the read or the genome is N as a mismatch, as
  STAR's `samAttrNM_MD` does (`ReadAlign_alignBAM.cpp:9-46`); it was built
  from `nM`, which leaves those out. MD now also writes an N read base on an
  N genome base as a mismatch.
- Options STAR refuses with SAM output are now refused too: `ch`, `vA`, `vG`,
  `vW`, `GX` and `GN` in `--outSAMattributes` (so `All`), and
  `--waspOutputMode SAMtag` (`Parameters_samAttributes.cpp:225-242`,
  `Parameters.cpp:882-887`). `vA`/`vG` without `--varVCFfile` and `vW` without
  `--waspOutputMode` are refused as in STAR (`:187-199`).
- **`SJ.out.tab` is filtered as STAR's `outputSJ` does** (from
  @BenjaminDEMAILLE's #316, `outputSJ.cpp:59-120`). The intron-length limit
  of `--outSJfilterIntronMaxVsReadN` was off by one and still applied above
  three reads, where STAR has none; a threshold of -1 passed everything, where STAR's
  unsigned cast lets nothing through; a junction's overhang did not end at an
  indel; and the distance filter looked at the previous junction's end rather
  than at the nearest other donor and the nearest other acceptor, with
  annotated junctions counted as neighbours but never dropped. On the yeast
  10k reads `SJ.out.tab` is now identical to STAR's, SE and PE, annotated and
  unannotated index (main kept 1 or 2 junctions STAR drops and missed 2 or 3
  it keeps). Two-pass mode inserts pass 1's `SJ.out.tab`, so its output now
  matches STAR's too.
- **`--outFilterType BySJout` works in STAR's two stages** (from #316). A read
  with an unannotated junction is held; once every read is mapped, the novel
  junctions that pass the `SJ.out.tab` filters (distance filter included) are
  collected from all reads, and the held reads are mapped again with only
  those junctions allowed (`stitchWindowAligns.cpp:169-177`) and written after
  the others. The final `SJ.out.tab` skips the distance filter, as STAR's
  second stage does. Main dropped a held read's alignments when one of its
  junctions failed, instead of mapping it again, and counted it unmapped. On
  the yeast 10k reads, SAM, `SJ.out.tab` and `Log.final.out` now match STAR's
  (SE 9,632/9,632 lines, main 9,523; PE 18,552/18,552, main 18,458). A held
  read's chimeric alignments are still written: STAR detects chimeras before
  the hold (`ReadAlign_oneRead.cpp:96,111`), and #316 as submitted lost them (SE
  `Chimeric.out.junction` 18 of STAR's 20 lines, now 20).
- **`Aligned.toTranscriptome.out.bam` matches STAR record for record** (from
  #315, which supersedes #293):
  - The primary is STAR's draw, `int(u * nAlignT)` from the `mt19937` seeded
    with `--runRNGseed` (`ReadAlign_quantTranscriptome.cpp:69`), made in
    STAR's read order. It equals STAR's `--runThreadN 1` output at any thread
    count (DIVERGENCE.md §1.1).
  - A pair is filtered as one alignment: the indel ban reads the CIGAR of both
    mates, and the soft-clip extension mismatches of both mates share the
    pair's budget (`min(outFilterMismatchNmaxTotal,
    outFilterMismatchNoverLmax * (Lread - 1))`).
  - MAPQ comes from the number of transcript alignments; the left segment of
    a pair is written first; the M blocks either side of a junction merge
    (`25M125M` becomes `150M`); a deletion no longer has to match a
    transcript junction; alignments follow STAR's `trMult` order.
  - With BySJout, the held reads' records come after all the others, from
    their second-stage alignments.

  On the yeast 10k reads (annotated index, `--quantMode TranscriptomeSAM`,
  with and without BySJout), every record matches STAR's `--runThreadN 1`
  output in order, apart from the optional tags: STAR writes only `NH HI`
  there, which comes with #306. Main matched 7,167 of 8,121 SE records and 4
  of 13,792 PE records in order.
- An index whose `genomeParameters.txt` has no `versionGenome`, or one other
  than `2.7.4a`, is refused with STAR's message; so is an annotated index
  without `sjdbInsertSave` when junctions are inserted at mapping
  (`Genome_genomeLoad.cpp:70-101`, from #322).
- A read with more than `--seedPerReadNmax` stored seeds stops the run with
  STAR's "too many pieces pere read" error (`ReadAlign_storeAligns.cpp:46-51`,
  from #322). rustar-aligner silently dropped the extra seeds, which changes
  that read's alignment where STAR refuses to go on.
- **Junctions given at mapping, and two-pass junctions, are inserted into the
  genome as STAR does.** With `--sjdbGTFfile` or `--sjdbFileChrStartEnd` at
  mapping, or `--twopassMode Basic`, STAR inserts the junctions into the loaded
  genome: their flanks are appended (Gsj), their suffixes are binary-searched
  into the suffix array, and the SAindex is updated (`sjdbInsertJunctions.cpp`,
  `sjdbBuildIndex.cpp`). rustar-aligner only added them to the stitch-time
  lookup, at their unshifted GTF coordinates, so seeds never crossed a new
  junction. It now ports STAR's insertion, taken from @BenjaminDEMAILLE's #322
  (`src/index/sjdb_otf.rs`), with plumbing from his #312 and #317:

  - Junctions are merged with the genome's own and deduplicated with STAR's
    source priorities (genome 30, GTF 20, `--sjdbFileChrStartEnd` 10, first
    pass 0; `sjdbPrepare.cpp:108-170`). Across strands the priority is compared
    with the previous sorted junction, as STAR does.
  - `<prefix>_STARgenome/` gets `sjdbInfo.txt`, `sjdbList.out.tab` and, for a
    GTF, the transcript tables; new `--sjdbInsertSave All` also writes Genome,
    SA, SAindex, `genomeParameters.txt` and the chromosome tables.
  - A GTF given at mapping is the source of transcript info even when the
    index has its own tables (`Transcriptome.cpp:13`).
  - Pass 1 runs with STAR's reduced settings (`twoPassRunPass1.cpp:17-49`),
    writes `_STARpass1/SJ.out.tab` and `_STARpass1/Log.final.out`, and all of
    its `SJ.out.tab` is inserted (`sjdbInsertJunctions.cpp:24-35`). The
    separate pass-1 junction filter is removed.
  - `--limitSjdbInsertNsj` and `--sjdbOverhang 0` are fatal as in STAR.

  Yeast 10k (`$DATA`, unannotated index, default options plus
  `--sjdbGTFfile`): Genome, SA, SAindex and every `_STARgenome` table are
  byte-identical to STAR's. Every SAM line matches, SE 9,724 and PE 18,600
  (main: 9,701 and 18,532). Human chr21 PE with the GENCODE chr21 GTF at
  mapping: 119,820 of 119,820 lines (STAR-mapped clean set, see
  CONTRIBUTING). Two-pass: given STAR's own pass-1 `SJ.out.tab`, the pass-2
  genome is byte-identical to STAR's, yeast and human. End to end, yeast SE
  two-pass matches 9,717 of 9,722 lines (main: 9,558) and PE 18,588 of
  18,596 (main: 18,142). The rest comes from the pass-1 `SJ.out.tab` filter,
  which still differs from STAR's `outputSJ` (yeast 70 of 72 junction lines).

- **Sparse annotated indexes match STAR's.** With `--genomeSAsparseD` above 1
  and annotation at `genomeGenerate`, STAR thins only the real genome's
  suffixes and inserts every junction suffix (`sjdbBuildIndex.cpp:47`). We
  applied the stride to the junction buffer too, and to reverse-strand
  positions shifted by it, so the SA and SAindex differed from STAR's. Yeast
  with `--genomeSAsparseD 3` and the GTF is now byte-identical. Unannotated and
  dense indexes are unchanged; sparse annotated indexes need regenerating.

- **Alignment matches STAR 2.7.11b record for record on the yeast benchmarks.**
  Against STAR on ERR12389696, every SAM line is identical, flags, `HI` order
  and tags included: 10k SE 9,723 and PE 18,604 lines, 100k SE 97,748 and PE
  188,260 (previously 9,377, 17,912, 93,889 and 180,541). On human chr21
  (chr21 + GENCODE, GEUVADIS ERR188021 pairs that STAR maps uniquely to chr21),
  59,885 of 59,910 pairs get STAR's alignment set (was 57,843) and single-end
  71,405 of 71,413 lines match (was 58,161). Chimeric `Chimeric.out.junction`
  and `WithinBAM` output match STAR line for line on yeast 10k SE and PE.
  Alignment is 20% (SE) to 39% (PE) faster. The changes:

  - **Seeding.** Padding sorts above every base in the suffix-array binary
    search (`SuffixArrayFuns.cpp:26-53`). An `N`-flagged SAindex prefix is not
    tight (`iSA1noN`, `ReadAlign_maxMappableLength2strands.cpp:73-98`). A
    chain is searched only while more than `seedMapMin` bases remain
    (`ReadAlign_mapOneRead.cpp:65`), and the reverse pass skips its first
    start when the forward pass mapped the whole piece (`flagDirMap`). Every
    MMP that maps at most `seedMultimapNmax` times is stored, however short
    (`ReadAlign_storeAligns.cpp`).
  - **`--genomeSAsparseD` indexes are searched as STAR searches them**: each
    seed position tries `min(pieceLength, sparseD)` shifted starts and keeps
    the longest (`ReadAlign_maxMappableLength2strands.cpp`). Only one start
    was tried, so reads went unmapped or misplaced on any sparse index. Yeast
    10k against a `--genomeSAsparseD 3` index: SE 8,668 → 8,926 of 8,926 reads
    with STAR's alignment set, PE 8,165 → 8,388 of 8,388.
  - **Windows.** Seeds are assigned to windows keyed on the junction index for
    annotated-junction halves (`WA_sjA`, `ReadAlign_assignAlignToWindow.cpp`),
    with overlaps resolved in STAR's order, and a seed with the same read start
    as an existing one placed after it. Window formation handles long splices
    with the default `alignIntronMax 0`; window flanks stop at the chromosome
    boundary and overwrite earlier windows' bins, as STAR's `winBin` does
    (`ReadAlign_stitchPieces.cpp:96-111`).
  - **Stitching.** Seeds on the same diagonal are never stitched
    (`stitchAlignToTranscript.cpp:315,350`); insertions are built between
    overlapping seeds; two halves of one annotated junction are stitched
    through it without a junction scan (`stitchAlignToTranscript.cpp:18-34`);
    a short second exon no longer ends the stitch before the junction scan,
    which can give it its bases back; a non-canonical or deletion flush that
    would empty an exon is rejected (`-1000005`); stitched mismatches are
    capped by `outFilterMismatchNmax` alone (the ratio is `mappedFilter`'s);
    and the recursion is no longer cut at 100,000 calls (a 10M guard remains).
  - **Recording transcripts in a window.** STAR's paired-end
    junction-consistency walk (`stitchWindowAligns.cpp:179-219`); the
    genomic-length penalty spans the first exon's start to the last exon's
    end (`:221-225`); STAR's score gate, which records a transcript only within
    `--outFilterMultimapScoreRange` of the window's best or of its mate's best
    for the read, or always with chimeric detection on (`:232-250`); then
    STAR's window dedup in discovery order (`:260-302`). Two older non-STAR
    dedups (single-end post-finalization, paired-end covered pairs) are
    removed; with STAR's rule in the stitcher they changed nothing.
  - **Multimapper order and primary.** Alignments are written in STAR's
    `trMult` (window) order, and the primary is STAR's `trBest`: best score,
    then shorter genomic span, then the earlier window
    (`ReadAlign_multMapSelect.cpp:58-91`, `ReadAlign_stitchPieces.cpp:328-329`).
    With `--outSAMmultNmax` set, the best-scoring alignments move to the top
    and the first is primary. We sorted by score and coordinate, so `HI`
    order and the primary differed from STAR on most multimappers.
  - **Chimeric detection takes the stitcher's windows as recorded.** It re-ran
    the window dedup in score order, which could evict a transcript STAR keeps
    (the dedup is order-dependent), including a chimeric partner.

- **SAindex lookups no longer truncate SA indices at 2^32.** An `SAindex`
  entry holds an SA index in `GstrandBit + 1` bits, with the N and absent
  marks above it (STAR `Genome_genomeLoad.cpp:161-167`); the seed lookup
  masked it to `GstrandBit` bits. A genome over 2^31 bases, i.e. every full
  human index, has more than 2^32 SA entries (`GstrandBit` stays 32), so
  k-mers whose SA range starts past 2^32 were searched in the wrong part of
  the suffix array. Index files were always written correctly and need no
  rebuild; genomes under 2^31 bases are unaffected (yeast and human chr21
  output byte-identical). Found by @BenjaminDEMAILLE in #322.

- **`--chimOutType WithinBAM` ported from STAR** (`chimericBAMoutput`,
  `alignBAM`). The chimera now replaces the read's normal alignment, as in
  STAR: one segment as a normal record and the other as a supplementary
  (`0x800`), hard-clipped on the junction side unless `SoftClip`, with `SA`
  tags built from the other record's final CIGAR. The representative segment
  is chosen as STAR chooses it; paired segments covering both mates are
  written as pairs, and mates on either side of the junction as two normal
  records. Records carry STAR's flags, MAPQ, mate fields, qualities and
  `NH`/`HI`/`AS`/`nM`/`NM`. Previously the normal alignment was kept and two
  incomplete records were appended, so no chimeric read matched STAR's
  output; on yeast 10k every chimeric read now does, apart from known ties.
  As in STAR, such reads are not counted as mapped in `Log.final.out` and
  feed neither `SJ.out.tab` nor gene counts.
  - `WithinBAM` requires `--outSAMtype BAM` and adds `NM` to the output
    attributes, as STAR does.
  - `--chimOutType` accepts up to three values (e.g. `Junctions WithinBAM
    HardClip`) and rejects unknown ones. `SeparateSAMold` is refused rather
    than silently ignored; it is not implemented.

- **Paired-end `nM` is the pair's mismatch count on both mates**, as STAR
  writes it (`trOut.nMM`, like `AS`). We wrote each mate's own count, which
  differed from STAR on 42% of yeast PE pairs; no comparison script checked
  tags.
- **`--quantMode TranscriptomeSAM` no longer aborts on reads soft-clipped at
  both ends of a single match block** (e.g. `1S97M2S`). With the default
  `--quantTranscriptomeSAMoutput BanSingleEnd_BanIndels_ExtendSoftclip`, the
  right clip was dropped when folding clips into the CIGAR, the record came out
  shorter than its sequence, and BAM encoding failed with "read
  length-sequence length mismatch", ending the run. Seen on human chr21
  paired-end data. From #283.

- **Unknown `--quantMode` values are rejected**, as STAR does
  (`Parameters.cpp:898-936`): only `TranscriptomeSAM`, `GeneCounts` or `-`. A
  typo such as `Genecounts` used to be ignored silently, producing no counts
  and no error. From #283.

- **`mappedFilter` ported as STAR has it** (`ReadAlign_mappedFilter.cpp`).
  The read is judged on its best alignment alone, in STAR's order: too short
  (score or matched bases), then too many mismatches, then too many loci; the
  whole set is kept or dropped together. Single-end filtered each alignment
  separately, so a secondary could be dropped on its own numbers.
  - Matched bases are STAR's `nMatch` (read equals genome), not the aligned
    length, which counted mismatches and `N` as matches and made
    `--outFilterMatchNminOverLread` looser than STAR's.
  - `--outFilterMismatchNoverLmax` divides by the mapped length (`rLength`),
    not the read length, in single-end and paired-end.
  - `--outFilterIntronMotifs` / `--outFilterIntronStrands` apply when a
    transcript is finalized and before the window's dedup, as in
    `stitchWindowAligns`, so a rejected transcript cannot evict one it covers,
    set the score range or become a chimeric segment. Paired-end did not apply
    them at all. `--outSAMstrandField intronMotif` also drops a spliced
    transcript whose strand is undefined, as STAR does.
  - Paired-end reads with more than `--outFilterMultimapNmax` loci are reported
    as "too many loci"; they were cleared inside the filter and fell through to
    "too short". A failing best pair now reports its own reason, and a pair
    with no transcript in any window is "other", as in single-end.

  Yeast 10k: alignments unchanged; PE unmapped types now match STAR read for
  read (`too many loci` 0 → 21, STAR 21). Human chr21 SE: multi / too many
  loci / too short 6051 / 221 / 2008 → 6114 / 234 / 1956 (STAR 6116 / 232 /
  1955). Supersedes #169 and #252.

- **Multi-member gzip input is no longer truncated.** Compressed input was
  decoded with `flate2::read::GzDecoder`, which stops at the end of the first
  gzip member; a `.gz` made of several concatenated members (bcl2fastq output,
  `cat a.fq.gz b.fq.gz`, any BGZF file) was read partially with no error and no
  warning. All four read paths now use `MultiGzDecoder`: FASTQ input, the solo
  barcode whitelist, solo counting, and the `emptydrops` binary.

- `Log.final.out` splits unmapped paired-end reads between `too short` and
  `other` again. STAR calls a read `other` when no good window was found at
  all and `too short` only when a window existed whose best transcript failed
  the score or length thresholds (`ReadAlign_mappedFilter.cpp`); the
  paired-end path reported every unmapped pair as `too short`, so the `other`
  bucket was permanently zero. On the nf-core/rnaseq test data (50 000 pairs,
  yeast chrI + GFP) this moves rustar from `too short 7374 / other 0` to
  `too short 3778 / other 3596`, against STAR's `3766 / 3609`. Closes #48.

- `--soloBarcodeMate 1` no longer runs without clipping. The flag says the
  barcode lives inside mate 1, and nothing else says how many bases that is,
  so STAR refuses the run unless the mate is clipped
  (`ParametersSolo.cpp:145-150`). Without the check the CB+UMI prefix was
  aligned as if it were cDNA (28 bases of it for 10x v3) and the run reported
  nothing. Closes #227.

- Read names are cut at `--readNameSeparator` (default `/`), as STAR does. A
  read named `foo/1` was previously emitted as `foo/1` where STAR emits `foo`.
- **STARsolo barcode options** (from @BenjaminDEMAILLE's #165): `--soloCBtype`
  (`Sequence`; `String` is refused), `--soloAdapterSequence` /
  `--soloAdapterMismatchesNmax` for adapter-anchored `CB_UMI_Complex`
  geometry, and `--soloOutFormatFeaturesGeneField3`. As in STAR
  (`SoloReadBarcode_getCBandUMI.cpp`, `SoloBarcode_extractBarcode.cpp`), a
  read whose adapter is not found within the budget gets no barcode whatever
  its anchors, and a barcode may end at the read length.

- **STARsolo `Gene` feature and GX/GN as STAR's `classifyAlign`.** A read
  counted for a gene only if each aligned block lay inside the union of the
  gene's exons; STAR requires the alignment to be concordant with one of the
  gene's transcripts, every junction one of its introns
  (`Transcriptome_classifyAlign.cpp`). A spliced read with an unannotated
  junction between two exons was counted here and not by STAR. GX/GN now come
  from each alignment's own genes (`fAlign`), written only when the read and
  the alignment each have exactly one gene (`ReadAlign_alignBAM.cpp:99-106`);
  the read's gene was written on every alignment. 10x v2 mouse chr19 fixture:
  Gene matrix (raw and filtered) and all 19,955 BAM records now identical to
  STARsolo (were 2 matrix entries, one filtered cell and 520 GX/GN records).
- **STARsolo `UniqueAndMult-*.mtx` include cells with multi-gene reads only.**
  Cells with no unique-gene read were skipped; STAR distributes their
  multi-gene molecules too.
- STARsolo cell-barcode correction (from @BenjaminDEMAILLE's #274) now applies
  STAR's `cbMinP` posterior threshold (0.975, single precision), caps the mismatch quality at `QSmax`
  (33), and enforces `oneExact`: under every `--soloCBmatchWLtype` except the
  pseudocount ones, a barcode corrected to a single whitelist entry counts
  only if some read matched that entry exactly. Without these,
  `1MM_multi_Nbase_pseudocounts` produced the same matrix as the default
  `1MM_multi` (#172).

- **STARsolo single-cell quantification (`--soloType`)** — the 10x
  Chromium / plate-based count-matrix pipeline, ported from STAR and
  verified against real STARsolo (#90).

  - Chemistries: `CB_UMI_Simple` (10x 3'/5'), `CB_UMI_Complex`
    (multi-segment CB), and `SmartSeq` (manifest-driven, SE read counts
    / PE fragment counts).
  - Features: `Gene`, `GeneFull` (pre-mRNA), `SJ` (splice-junction
    counts), and `Velocyto` (spliced/unspliced/ambiguous matrices for
    RNA velocity).
  - Barcode correction: all `--soloCBmatchWLtype` modes
    (`Exact`/`1MM`/`1MM_multi`/`1MM_multi_pseudocounts`/
    `1MM_multi_Nbase_pseudocounts`); all `--soloUMIdedup` and
    `--soloUMIfiltering` modes; real-valued `--soloMultiMappers`
    (`Uniform`/`PropUnique`/`Rescue`/`EM`).
  - Output: `raw/` + `filtered/` matrices, `EmptyDrops_CR` cell calling,
    CellRanger-style `Summary.csv`, and `--soloOutGzip`.

- **`--outSAMattributes GX GN`** — per-read gene-id / gene-name SAM tags
  for the solo `Gene` assignment.

- **`genomeGenerate` peak RSS cut from ~113 GB → ~11 GB** on the human
  genome (GRCh38, 32 threads). The construction pipeline no longer
  materialises three large intermediates that were dominating the peak:

  - The ACGT-only **kept-positions `Vec<u64>`** (~47 GB on the human
    genome) — caps-sa 0.5's `build_ext_mem_for_filter` API takes a
    predicate over text positions instead, and internally maintains
    only a ~770 MB bitmap + popcount prefix sum.
  - The **spacer-free copy of `genome.sequence`** (~6.3 GB) — the new
    `dispatch_caps_sa_segmented` hands the **original** spacer-bordered
    `&genome.sequence[..n2]` to caps-sa with a
    `SegmentedText::from_ends(spacer_positions)` limit provider, so
    LCP scans stop at the next spacer without a copy.
  - The **in-RAM SA `PackedArray`** (~25 GB) — the SA streams directly
    to `genome_dir/SA` via the new `PackedStreamWriter` as each caps-sa
    entry is emitted. `SuffixArray::build` (in-memory) is retained for
    tests; `sa_build::build_streaming` is the production path.

- **SAindex now parallelises across all rayon workers**. Previously
  every SAindex k-mer extraction sat on caps-sa's single-threaded
  phase-4 emit loop (~16 min of pure serial work). The new
  `SaIndex::build_parallel` reads the on-disk SA via chunked `pread`
  (so SA pages live in kernel page cache, **not** process RSS) and
  atomic-mins each k-mer's first-occurrence `sa_idx` into a
  `Vec<AtomicU64>` — the final pack into the SAindex's `PackedArray`
  is a single fast sequential pass.

- **SAindex inner loop now matches STAR's `isaStep + binary-search`
  skip algorithm** (`genomeSAindex.cpp::genomeSAindexChunk` /
  `funSAiFindNextIndex`). Consecutive SA entries share monotonically
  non-decreasing k-mer prefixes; rather than visit every entry, each
  rayon worker jumps forward by `isa_step = nSA / 4^nbases` (≈ 22 on
  human) and only stops to record k-mer boundaries — binary-searching
  inside the last `isa_step` window when `(indFull, iL4)` changes.
  Per-worker `ind0_local[il]` tracks the last-written k-mer index at
  each level so we skip writes inside a constant-prefix run; cross-
  chunk merge still uses `fetch_min` on the shared `Vec<AtomicU64>`.
  Drops the SAindex phase from ~10:50 to ~8 s on the human genome
  (~80× speedup), making rustar-aligner's full `genomeGenerate`
  **faster than upstream STAR 2.7.11b** (7:36 vs 11:26 wall, 32
  threads).

- **SAindex absent-slot encoding now matches STAR's** (`next_present
  _sa_idx | absent_mask` for between-present gaps, `n_entries
  | absent_mask` for tail-gaps). A single backward pass per SAindex
  level fills the gaps in place inside `firsts[]` before encoding
  into the output `PackedArray`. `hierarchical_lookup` is unchanged
  because it only consults the absent flag bit, not the slot's
  value; this change makes the on-disk SAindex bytes closer to
  STAR's (N flag bit is still not tracked — that's the only remaining
  divergence and a `hierarchical_lookup`-irrelevant one).

- **rayon thread pool now bound to `--runThreadN` at the
  run() dispatcher** rather than only inside `align_reads`. On a
  256-core machine this drops the rayon pool from 256 (the
  `num_cpus::get()` default) to whatever `--runThreadN` says,
  eliminating ~15 GB of glibc-arena-style allocator slack from
  256 worker-thread heaps.

- **mimalloc as the global allocator**. Lower per-allocation cost than
  glibc's malloc and per-thread heaps that return whole segments to
  the OS when abandoned, so allocator cache size stays bounded.

- **`--soloCellReadStats Standard`** writes `Solo.out/<feature>/CellReads.stats`:
  one row per cell barcode with fifteen counters describing what
  happened to its reads — barcode match quality, unique or multi
  genomic mapping, feature assignment, exonic/intronic and their
  antisense counterparts, mitochondrial, and whether the read reached
  the matrix — plus the per-cell UMI and gene totals. Reads whose
  barcode never resolved are summed into a `CBnotInPasslist` row rather
  than dropped, so the columns account for the whole input.
  `--genomeChrSetMitochondrial` names the chromosomes behind the `mito`
  column.
- **`--runMode soloCellFiltering <raw dir> <output prefix>`** cell-calls
  an existing raw count matrix without aligning anything. Cell calling
  is a decision about a matrix, not about reads: re-calling with
  different `--soloCellFilter` parameters should not mean re-aligning,
  and a matrix produced elsewhere should be callable too. It streams
  the matrix into the same form the align path produces, so the filters
  are the identical code rather than a second implementation.
- **`--soloCellFilter EmptyDrops_CR` now uses CellRanger's actual
  statistics.** The ambient profile is smoothed with Simple Good-Turing,
  as CellRanger and STAR do, instead of an approximation that reserved
  unseen mass from the singleton rate and spread the remainder in
  proportion to raw counts. The Monte-Carlo null is drawn with libc++'s
  `std::mt19937` and `std::discrete_distribution`, seeded
  `19760110 * (isim + 1)` per simulation as STAR seeds it, replacing a
  SplitMix64 stream that could not agree with STAR's over an arbitrary
  number of draws. Cell calls move as a result.

- **`--soloFeatures Transcript3p`** quantifies transcripts rather than
  genes, using how far each read's 3' end sits from each transcript's.
  In a 3'-biased assay that distance discriminates between isoforms: a
  read 200 bases from the end of one and 4000 from the end of another
  is evidence for the first. The distance distribution is estimated
  from the data, then used as the likelihood in an EM over UMIs. Output
  is per *cluster* rather than per cell — `--soloClusterCBfile` (new,
  and required for this feature) says which cell is in which cluster,
  because one cell has too few UMIs to resolve isoforms. Reads sharing
  a UMI contribute the intersection of their transcript sets, not the
  union: they came from one molecule. Writes `matrix.mtx`,
  `features.tsv` and `transcriptEndDistanceDistribution.txt` under
  `Solo.out/Transcript3p/raw/`.
- **Chimeric multimapping detection (`--chimMultimapNmax`)**, STAR's
  newer enumeration path. Instead of pinning the best transcript and
  looking for one partner, it walks every transcript pair, keeps those
  within `--chimMultimapScoreRange` of the best chimeric score, and
  reports them all. A read whose fusion partner maps equally well to two
  places yields two junctions rather than an arbitrary one.
  `--chimNonchimScoreDropMin` gates the search on the linear alignment
  leaving enough of the read unexplained, and a read with more surviving
  loci than the cap reports none at all, as STAR does. The default of 0
  keeps the old single-best path.

- **`--chimFilter banGenomicN`** (STAR's default) drops a chimeric
  junction whose flanking genomic bases are not real bases: sequence
  around an assembly gap yields junctions that look clean by score and
  mean nothing. `--chimFilter None` keeps everything.

### Bug fixes

- `--runThreadN 1` ran on every logical core instead of on one. The
  rayon pool was configured only above 1, and skipping it leaves rayon's
  default of one worker per core. Output is unchanged; the run now uses
  the thread count asked for.
- `--soloUMIfiltering MultiGeneUMI_CR` kept every gene tied at the
  highest read count; CellRanger gives a tied UMI to no gene at all.
  Since one read per gene is the ordinary shape of a multi-gene UMI, the
  flag removed nothing in practice. On a 20k-read 10x fixture the count
  matrix moves from 16 465 to 15 414 against STAR's 15 423.
- `--soloUMIfiltering MultiGeneUMI_All` was aliased to `MultiGeneUMI`,
  which is neither STAR's behaviour nor the documented one: in STAR
  2.7.11b the variant is a no-op. It now removes a UMI seen in two or
  more genes from **all** of them, the behaviour the option name
  describes. Recorded in `DIVERGENCE.md` (closes #144).
- The STARsolo adapter search took the leftmost match inside the
  mismatch budget; STAR's `localAlignHammingDist` takes the
  best-scoring one. Since `CB_UMI_Complex` measures barcode positions
  from the adapter, the wrong offset shifted the whole barcode. Ties now
  go to the leftmost of the best, and an `N` in the adapter is a
  wildcard rather than a mismatch.

- **STARsolo `Gene` assignment now requires exon concordance**, matching
  STARsolo: a read counts toward a gene only when every aligned block
  lies within the gene's exons, rather than merely overlapping one. This
  removes over-assignment of reads that extend past an exon boundary into
  an intron. On the mouse-chr19 differential test the `Gene` count matrix
  now matches STAR 2.7.11b (raw matrix identical apart from the
  multimapper tie-break tail that even a byte-faithful reimplementation
  cannot reproduce).
- **STARsolo `features.tsv` column 2 now emits the GTF `gene_name`**
  (symbol), with the STAR gene_id fallback, instead of duplicating the
  gene_id.
- **`--outSAMtype BAM SortedByCoordinate` no longer buffers the whole
  output in RAM.** The coordinate sort is now external: it fills a
  `--limitBAMsortRAM` buffer, spills sorted runs beside the output, and
  k-way merges them on finish. Peak memory is flat in output size
  (measured: 610 MB at a 64 MiB budget for 300 k through 2.4 M records,
  versus 648 MB → 2,132 MB before, a growth of 723 B/record that
  extrapolated to ~116 GB for a 160 M-record human sample). Output is
  byte-identical to the previous in-memory sort — coordinate ties still
  resolve to input order, since runs merge with the run index as
  tiebreak (verified at 2.4 M records through a 219-run multi-pass
  merge). `--limitBAMsortRAM N` now spills above `N` rather than
  aborting the run, and `--limitBAMsortRAM 0` means 512 MiB instead of
  "unlimited". Runs beyond 64 are merged in balanced passes so a small
  budget on a large run cannot exhaust file descriptors. Spill runs go to
  `--outTmpDir` when given (previously accepted and ignored), otherwise beside
  the output, and are always removed. See DIVERGENCE.md §4.3.

### Bumps

- `caps-sa` → `0.5` (adds `build_ext_mem_for_filter*`; see the caps-sa
  v0.5.0 release notes).

### Other

- New module `index::packed_stream` — bit-for-bit-compatible streaming
  writer for STAR's `PackedArray` format. Used by the streaming SA
  emit; documented to match `PackedArray::write` for `word_length ≤ 57`
  (the upper bound where the existing `PackedArray::write` is
  truncation-free; STAR's production widths are 32-37).

- New module-level `GenomeIndex::generate_streaming(params)` — the
  full `genomeGenerate` pipeline, used by the `genomeGenerate`
  run-mode dispatcher. The in-memory `GenomeIndex::build` +
  `GenomeIndex::write` flow remains for tests and any caller that
  needs random access to the SA in RAM.

- Removed `Transcript::read_seq`, a public field that was filled with a
  copy of the read at every finalised alignment and never read. **API
  removal.** Output is unchanged.

- The splice-motif check in the junction scan carries a sliding window
  and looks the motif up in a table, instead of re-reading four genome
  bases and matching on them at every position. Consecutive junction
  positions share two of the four bases, so the scan does two genome
  reads per position rather than four. Output is unchanged (SAM
  byte-identical on 200k reads); about 2.8% off the wall clock on a
  2M-read run, measured with `test/bench_ab.sh`.

Initial release of Rust rewrite of STAR.
