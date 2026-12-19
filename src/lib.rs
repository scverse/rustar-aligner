#![warn(clippy::pedantic)]
// TODO: enable these warnings eventually
#![allow(
    clippy::cast_lossless,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    clippy::doc_markdown,
    clippy::items_after_statements,
    clippy::missing_errors_doc,
    clippy::missing_panics_doc,
    clippy::must_use_candidate,
    clippy::similar_names,
    clippy::too_many_lines,
    // trailing comment because of https://github.com/rust-lang/rustfmt/issues/3277
)]
// These should stay disabled
#![allow(
    // we have a bunch of “`if !reverse`”
    clippy::if_not_else,
)]

pub mod error;
pub mod params;

pub mod align;
pub mod bam_dedup;
pub mod chimeric;
pub mod clip;
pub mod cpu;
pub mod degnorm;
pub mod genome;
pub mod index;
pub mod io;
pub mod junction;
pub mod liftover;
pub mod mapq;
pub mod quant;
pub mod rng;
pub mod signal;
pub mod solo;
pub mod stats;
pub mod wasp;

use log::info;
use noodles::sam::alignment::record::cigar;

use crate::params::{Parameters, RunMode};

/// Top-level dispatcher. Called from `main()` after CLI parsing.
pub fn run(params: &Parameters) -> anyhow::Result<()> {
    info!("rustar-aligner {}", env!("CARGO_PKG_VERSION"));
    info!("{}", env!("VERSION_BODY"));
    info!("{}", cpu::cpu_detected_line());
    if let Some(hint) = cpu::upgrade_hint() {
        info!("{hint}");
    }
    info!("runMode: {}", params.run_mode_in.join(" "));
    info!("runThreadN: {}", params.run_thread_n);

    // Configure the rayon global pool from `--runThreadN` **before**
    // dispatching to either run-mode. Without this, rayon falls back
    // to `num_cpus::get()` (= logical cores), which on big servers
    // (e.g. 256-core machines) spawns hundreds of worker threads
    // independent of `--runThreadN`. With a thread-caching allocator
    // (we use mimalloc) each thread retains some MB of per-thread
    // heap, adding ~64 MB × n_threads of allocator overhead to peak
    // RSS for nothing. `build_global` errors if called twice; we
    // ignore the error so the in-process tests that already
    // initialised the pool still work.
    //
    // Configured at every value, `1` included. Skipping the build at 1 does not
    // yield one thread: it leaves rayon's default of one worker per logical
    // core, so `--runThreadN 1` ran on the whole machine.
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(params.run_thread_n.into())
        .build_global();

    // rustar-aligner extension: the DegNorm merge of per-sample coverage files.
    if !params.deg_norm_coverage_files.is_empty() {
        return degnorm::run(params);
    }

    match params.run_mode() {
        RunMode::GenomeGenerate => genome_generate(params),
        RunMode::AlignReads => align_reads(params),
        RunMode::InputAlignmentsFromBAM => bam_dedup::run(params),
        RunMode::LiftOver => liftover::run(params),
        RunMode::SoloCellFiltering => crate::solo::count::run_cell_filtering(params),
    }
}

fn genome_generate(params: &Parameters) -> anyhow::Result<()> {
    use index::GenomeIndex;

    info!("genomeDir: {}", params.genome_dir.display());
    if let Some(temp_dir) = &params.temp_dir {
        info!("tempDir: {}", temp_dir.display());
    }
    info!(
        "genomeFastaFiles: {:?}",
        params
            .genome_fasta_files
            .iter()
            .map(|p| p.display().to_string())
            .collect::<Vec<_>>()
    );

    if params.limit_genome_generate_ram != 31_000_000_000 {
        log::warn!(
            "--limitGenomeGenerateRAM {} accepted but not enforced; rustar manages genome-generation memory independently",
            params.limit_genome_generate_ram
        );
    }

    let time_start = chrono::Local::now();

    info!("Building genome index (streaming SA + on-the-fly SAindex)...");
    // Streaming path: opens SA file early, packs each caps-sa emit
    // directly to disk + into the SAindex builder, never holding the
    // ~25 GB SA `PackedArray` in RAM. The in-memory `GenomeIndex::build`
    // + `write` remains for tests / random-access callers.
    GenomeIndex::generate_streaming(params)?;

    // --genomeTransformType Haploid/Diploid: also write the untransformed index to
    // `<genomeDir>/OriginalGenome/` (STAR's own layout), by re-running the same
    // build with the transform disabled and the output directory redirected.
    // `transformGenomeBlocks.tsv` (the reverse-conversion block map) was already
    // written into `genomeDir` above, as part of the transformed Genome's own
    // `write_index_files` call. One single original genome is written even for
    // Diploid (both haplotypes substitute the same shared reference).
    if params.genome_transform_type.eq_ignore_ascii_case("Haploid")
        || params.genome_transform_type.eq_ignore_ascii_case("Diploid")
    {
        let mut orig_params = params.clone();
        orig_params.genome_transform_type = "None".to_string();
        orig_params.genome_transform_vcf = None;
        orig_params.genome_dir = params.genome_dir.join("OriginalGenome");
        info!(
            "genomeTransformType {}: writing untransformed index to {}",
            params.genome_transform_type,
            orig_params.genome_dir.display()
        );
        GenomeIndex::generate_streaming(&orig_params)?;
    }

    // STAR writes `Log.out` to `<outFileNamePrefix>` during genomeGenerate
    // and copies it into the genome directory at the end, so a STAR-built
    // index directory always contains one; mirror that. The genomeDir copy
    // is a second independent write, not `fs::copy` from the prefix file:
    // concurrent genomeGenerate processes sharing a working directory (the
    // integration-test harness does this) race on `<prefix>Log.out`, and on
    // Windows `CopyFileEx` opens its source without write sharing, turning
    // that race into a sharing-violation error (os error 32). Two plain
    // creates use share-all flags and cannot collide.
    let time_finish = chrono::Local::now();
    crate::io::log::write_genome_generate_log(
        &params.output_path("Log.out"),
        params,
        time_start,
        time_finish,
    )?;
    crate::io::log::write_genome_generate_log(
        &params.genome_dir.join("Log.out"),
        params,
        time_start,
        time_finish,
    )?;

    info!("Genome generation complete!");
    Ok(())
}

/// Trait for alignment output writers (SAM or BAM).
/// `finish` flushes/sorts/closes the output; default is a no-op for streaming writers.
// `Send` supertrait so a `Box<dyn AlignmentWriter>` (and `&mut dyn AlignmentWriter`)
// can be moved onto the background writer thread in the align pipelines. Every impl
// wraps a `File`/`Stdout`/`Vec`, all of which are `Send`.
trait AlignmentWriter: Send {
    fn write_batch(
        &mut self,
        batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error>;
    fn finish(&mut self) -> Result<(), error::Error> {
        Ok(())
    }
    /// [`finish`](Self::finish), passing each record through `finalize` as it
    /// is written.
    ///
    /// Only the coordinate-sorted writers hold records until `finish`:
    /// STARsolo's `CB`/`UB` tags are filled this way, after the counting pass,
    /// which is exactly why STAR restricts them to sorted BAM output. The
    /// streaming writers have already written everything and ignore it.
    fn finish_with(
        &mut self,
        _finalize: &mut dyn FnMut(&mut noodles::sam::alignment::record_buf::RecordBuf),
    ) -> Result<(), error::Error> {
        self.finish()
    }
    /// True for the coordinate-sorted writers, which hold records until
    /// [`finish_with`](Self::finish_with).
    fn holds_records(&self) -> bool {
        false
    }
}

/// Drops quality strings on the way to the real writer (`--outSAMmode NoQS`).
///
/// A decorator rather than a change at every record-building site: the records
/// are built once and consumed by five different writer types, and only this
/// flag cares. The clone is paid only when the flag is set.
struct NoQsWriter(Box<dyn AlignmentWriter>);

impl AlignmentWriter for NoQsWriter {
    fn write_batch(
        &mut self,
        batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error> {
        let mut stripped: Vec<_> = batch.to_vec();
        for record in &mut stripped {
            *record.quality_scores_mut() =
                noodles::sam::alignment::record_buf::QualityScores::default();
        }
        self.0.write_batch(&stripped)
    }

    fn finish(&mut self) -> Result<(), error::Error> {
        self.0.finish()
    }

    fn finish_with(
        &mut self,
        finalize: &mut dyn FnMut(&mut noodles::sam::alignment::record_buf::RecordBuf),
    ) -> Result<(), error::Error> {
        self.0.finish_with(finalize)
    }
}

/// Feeds the same records to several writers (`--outSAMtype BAM Unsorted
/// SortedByCoordinate`: STAR writes every record to both BAM outputs).
struct TeeWriter(Vec<Box<dyn AlignmentWriter>>);

impl AlignmentWriter for TeeWriter {
    fn write_batch(
        &mut self,
        batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error> {
        // The STARsolo read index rides on the records only for the sorted
        // writer's `CB`/`UB` pass; a streaming writer gets them without it.
        let mut stripped: Option<Option<Vec<_>>> = None;
        for w in &mut self.0 {
            if w.holds_records() {
                w.write_batch(batch)?;
            } else {
                let plain =
                    stripped.get_or_insert_with(|| crate::io::sam::without_solo_read_index(batch));
                w.write_batch(plain.as_deref().unwrap_or(batch))?;
            }
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<(), error::Error> {
        for w in &mut self.0 {
            w.finish()?;
        }
        Ok(())
    }

    fn finish_with(
        &mut self,
        finalize: &mut dyn FnMut(&mut noodles::sam::alignment::record_buf::RecordBuf),
    ) -> Result<(), error::Error> {
        for w in &mut self.0 {
            w.finish_with(finalize)?;
        }
        Ok(())
    }
}

/// Null writer that discards all output (for two-pass mode pass 1)
struct NullWriter;

impl AlignmentWriter for NullWriter {
    fn write_batch(
        &mut self,
        _batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error> {
        Ok(()) // Discard all records
    }
}

impl<W: std::io::Write + Send> AlignmentWriter for crate::io::sam::SamWriter<W> {
    fn write_batch(
        &mut self,
        batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error> {
        self.write_batch(batch)
    }
    fn finish(&mut self) -> Result<(), error::Error> {
        self.finish()
    }
}

impl<W: std::io::Write + Send + 'static> AlignmentWriter for crate::io::bam::BamWriter<W> {
    fn write_batch(
        &mut self,
        batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error> {
        self.write_batch(batch)
    }
    fn finish(&mut self) -> Result<(), error::Error> {
        self.finish()
    }
}

impl AlignmentWriter for crate::io::bam::SortedBamWriter {
    fn write_batch(
        &mut self,
        batch: &[noodles::sam::alignment::record_buf::RecordBuf],
    ) -> Result<(), error::Error> {
        self.write_batch(batch)
    }
    fn finish(&mut self) -> Result<(), error::Error> {
        self.finish()
    }
    fn finish_with(
        &mut self,
        finalize: &mut dyn FnMut(&mut noodles::sam::alignment::record_buf::RecordBuf),
    ) -> Result<(), error::Error> {
        self.finish_with(finalize)
    }
    fn holds_records(&self) -> bool {
        true
    }
}

fn align_reads(params: &Parameters) -> anyhow::Result<()> {
    use crate::index::GenomeIndex;

    use crate::params::TwopassMode;

    use std::sync::Arc;

    let time_start = chrono::Local::now();

    info!("Starting read alignment...");

    // Rayon thread pool was already configured by `run()` from
    // `--runThreadN`; just log the choice here for parity with the
    // previous behaviour.
    if usize::from(params.run_thread_n) > 1 {
        info!("Using {} threads for alignment", params.run_thread_n);
    } else {
        info!("Using single-threaded mode");
    }

    // Validate read files (SmartSeq supplies reads via --readFilesManifest).
    if params.read_files_in.is_empty() && params.solo_type != params::SoloType::SmartSeq {
        anyhow::bail!("No read files specified (--readFilesIn)");
    }

    // 1. Load genome index
    info!("Loading genome index from {}", params.genome_dir.display());
    let index = Arc::new(GenomeIndex::load(&params.genome_dir, params)?);
    let time_genome_loaded = chrono::Local::now();
    info!(
        "Loaded {} chromosomes, {} bases",
        index.genome.n_chr_real, index.genome.n_genome
    );

    // Redefine window parameters based on genome size (STAR's Genome_genomeLoad.cpp)
    let mut params = params.clone();
    params.genome_chr_bin_nbits = crate::index::loaded_genome_params(&params).genome_chr_bin_nbits;
    params.redefine_window_params(index.genome.n_genome);

    // Use the transcriptome index loaded alongside the genome (populated
    // from transcriptInfo.tab / exonInfo.tab / geneInfo.tab at load time
    // — see GenomeIndex::load). Only wire it through to the pipeline when
    // `--quantMode TranscriptomeSAM`, `--quantGeneSplicing Yes` or
    // `--outSAMsplicingStatus Yes` is requested.
    let tr_idx_all: Option<std::sync::Arc<crate::quant::transcriptome::TranscriptomeIndex>> =
        if params.quant_transcriptome_sam()
            || params.quant_gene_splicing()
            || params.out_sam_splicing_status()
        {
            let tr = index.transcriptome.as_ref().ok_or_else(|| {
                anyhow::anyhow!(
                    "--quantMode TranscriptomeSAM, --quantGeneSplicing and --outSAMsplicingStatus \
                     require a GTF-aware index; \
                     re-run genomeGenerate with --sjdbGTFfile or pass --sjdbGTFfile \
                     at alignReads so transcriptInfo.tab can be (re)built"
                )
            })?;
            info!(
                "TranscriptomeSAM / GeneSplicing / sp tag: using {} transcripts from genome index",
                tr.n_transcripts()
            );
            Some(std::sync::Arc::new(tr.clone()))
        } else {
            None
        };
    let tr_idx = tr_idx_all
        .as_ref()
        .filter(|_| params.quant_transcriptome_sam())
        .map(std::sync::Arc::clone);

    // --quantTranscriptomeUnspliced: append one `<gene_id>-I` target per gene
    // to the TranscriptomeSAM index (the GeneSplicing classifier keeps using
    // the annotated transcripts only), and describe every target.
    let tr_idx = match tr_idx {
        Some(tr)
            if params.quant_transcriptome_unspliced
                != crate::quant::transcriptome::QuantTranscriptomeUnspliced::None =>
        {
            let flank = u64::try_from(params.quant_transcriptome_unspliced_flank)
                .unwrap_or(u64::from(index.sjdb_overhang));
            let ext = tr.with_unspliced_targets(params.quant_transcriptome_unspliced, flank);
            info!(
                "quantTranscriptomeUnspliced {:?}: {} unspliced targets (flank {flank})",
                params.quant_transcriptome_unspliced,
                ext.n_transcripts() - tr.n_transcripts()
            );
            let path = params.output_path("Aligned.toTranscriptome.targets.tsv");
            ext.write_targets_tsv(&path)?;
            info!("Wrote {}", path.display());
            if params.quant_transcriptome_unspliced_fasta == "Yes" {
                let path = params.output_path("Aligned.toTranscriptome.unspliced.fa");
                ext.write_unspliced_fasta(&path, &index.genome)?;
                info!("Wrote {}", path.display());
            }
            Some(std::sync::Arc::new(ext))
        }
        other => other,
    };

    // Build the per-read quantification context if --quantMode GeneCounts
    // and/or --quantGeneCoverage / --quantGeneSplicing / --outSAMsplicingStatus
    // was requested.
    let quant_ctx: Option<std::sync::Arc<crate::quant::QuantContext>> = if params
        .quant_gene_counts()
        || params.quant_gene_coverage()
        || params.quant_gene_splicing()
        || params.out_sam_splicing_status()
    {
        // GeneCounts' gene model: --sjdbGTFfile if given, else the index's
        // annotation tables.
        let gene = if params.quant_gene_counts() || params.quant_gene_coverage() {
            Some(crate::quant::GeneQuant::build(
                &params,
                &index.genome,
                index.transcriptome.as_ref(),
            )?)
        } else {
            None
        };
        let splicing = tr_idx_all
            .as_ref()
            .filter(|_| params.quant_gene_splicing())
            .map(|tr| crate::quant::SplicingQuant::new(std::sync::Arc::clone(tr)));
        let splice_tag = tr_idx_all
            .as_ref()
            .filter(|_| params.out_sam_splicing_status())
            .map(std::sync::Arc::clone);
        Some(std::sync::Arc::new(crate::quant::QuantContext {
            gene,
            splicing,
            splice_tag,
        }))
    } else {
        None
    };

    // SmartSeq has no barcodes/UMIs — a dedicated manifest-driven path.
    if params.solo_type == params::SoloType::SmartSeq {
        let stats = run_smartseq(&index, &params)?;
        let log_path = params.output_path("Log.final.out");
        if let Some(parent) = log_path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        stats.write_log_final(
            &log_path,
            time_start,
            chrono::Local::now(),
            chrono::Local::now(),
        )?;
        info!("Alignment complete!");
        return Ok(());
    }

    // Build the STARsolo context (whitelist + gene model) if a droplet solo run.
    let solo_ctx: Option<std::sync::Arc<crate::solo::SoloContext>> = if params.solo_enabled() {
        info!(
            "STARsolo: soloType={} — building barcode + gene context",
            params.solo_type
        );
        Some(std::sync::Arc::new(crate::solo::SoloContext::build(
            &params,
            &index.genome,
            index.transcriptome.as_ref(),
        )?))
    } else {
        None
    };

    let time_map_start = chrono::Local::now();

    // 2. Dispatch based on two-pass mode
    let stats = match params.twopass_mode {
        TwopassMode::None => {
            info!("Running single-pass alignment");
            run_single_pass(
                &index,
                &params,
                quant_ctx.as_ref(),
                tr_idx.as_ref(),
                solo_ctx.as_ref(),
            )?
        }
        TwopassMode::Basic => {
            info!("Running two-pass alignment mode");
            run_two_pass(
                &index,
                &params,
                quant_ctx.as_ref(),
                tr_idx.as_ref(),
                solo_ctx.as_ref(),
            )?
        }
    };

    let time_finish = chrono::Local::now();

    // Write Log.final.out
    let log_path = params.output_path("Log.final.out");
    if let Some(parent) = log_path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    stats.write_log_final(&log_path, time_start, time_map_start, time_finish)?;
    info!("Wrote {}", log_path.display());

    // Write Log.out and Log.progress.out
    let log_out_path = params.output_path("Log.out");
    crate::io::log::write_log_out(
        &log_out_path,
        &params,
        &index.genome,
        time_start,
        time_genome_loaded,
        time_finish,
    )?;
    info!("Wrote {}", log_out_path.display());

    let log_progress_path = params.output_path("Log.progress.out");
    crate::io::log::write_log_progress_out(&log_progress_path, &stats, time_start, time_finish)?;
    info!("Wrote {}", log_progress_path.display());

    // Write ReadsPerGene.out.tab, GeneCoverage.out.bin and
    // ReadsPerGeneSplicing.* as requested.
    if let Some(ref ctx) = quant_ctx {
        for path in ctx.write_outputs(|name| params.output_path(name))? {
            info!("Wrote {}", path.display());
        }
    }

    info!("Alignment complete!");
    Ok(())
}

/// Log STARsolo barcode/record stats and write the per-cell matrices (raw +
/// filtered), `Summary.csv`, and the SJ feature matrix. Called from the solo
/// branch of `run_single_pass`, where `sj_stats` is live.
fn write_solo_output(
    sctx: &std::sync::Arc<crate::solo::SoloContext>,
    params: &Parameters,
    stats: &std::sync::Arc<crate::stats::AlignmentStats>,
    sj_stats: &std::sync::Arc<crate::junction::SpliceJunctionStats>,
    index: &std::sync::Arc<crate::index::GenomeIndex>,
) -> anyhow::Result<()> {
    let barcode_counts = sctx.stats.values();
    info!(
        "STARsolo barcode stats: {}",
        crate::solo::BarcodeStats::NAMES
            .iter()
            .zip(barcode_counts)
            .map(|(n, v)| format!("{n}={v}"))
            .collect::<Vec<_>>()
            .join(" ")
    );
    for (feature, recorder) in sctx.features.iter().zip(&sctx.recorders) {
        info!(
            "STARsolo {}: collected {} resolved (CB,UMI,gene) records ({} deferred 1MM_multi)",
            feature.dir_name(),
            recorder.n_records(),
            recorder.n_multi_records(),
        );
    }
    crate::solo::write_gene_matrix(sctx, params, stats, Some(&**sj_stats), &index.genome)?;
    Ok(())
}

/// `--soloType SmartSeq`: align each manifest cell's reads and count reads per
/// gene (no barcodes, no UMIs). Writes `Solo.out/Gene/raw/` (genes × cells) and
/// returns the alignment stats.
fn run_smartseq(
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    params: &Parameters,
) -> anyhow::Result<std::sync::Arc<crate::stats::AlignmentStats>> {
    use crate::align::read_align::{PairedAlignmentResult, align_paired_read, align_read};
    use crate::solo::{GeneAssignment, SoloStrand, classify_read};
    use rayon::prelude::*;
    use std::sync::Arc;

    let manifest = params
        .read_files_manifest
        .as_ref()
        .ok_or_else(|| anyhow::anyhow!("--soloType SmartSeq requires --readFilesManifest"))?;
    let cells = crate::solo::smartseq::parse_manifest(manifest)?;
    info!(
        "STARsolo SmartSeq: {} cells from {}",
        cells.len(),
        manifest.display()
    );

    let gene_ann =
        crate::quant::resolve_gene_annotation(params, &index.genome, index.transcriptome.as_ref())?;
    info!("STARsolo SmartSeq: {} genes", gene_ann.n_genes());
    let gene_model = crate::solo::GeneModel::new(
        index.transcriptome.clone().ok_or_else(|| {
            anyhow::anyhow!(
                "STARsolo needs transcript models: the index's transcriptInfo.tab or --sjdbGTFfile"
            )
        })?,
        &gene_ann,
    );
    let strand: SoloStrand = params.solo_strand.parse().unwrap_or_default();
    let max_multimaps = params.out_filter_multimap_nmax as usize;

    let stats = Arc::new(crate::stats::AlignmentStats::new());
    let cell_ids: Vec<String> = cells.iter().map(|c| c.cell_id.clone()).collect();
    let counts = crate::solo::smartseq::SmartSeqCounts::new(cell_ids, gene_ann.gene_ids.len());

    // Assign a (possibly multi-locus) read/fragment to a gene and count it.
    let assign_count = |ci: usize, transcripts: &[crate::align::transcript::Transcript]| {
        if let GeneAssignment::Gene(g) = classify_read(
            transcripts,
            &gene_ann,
            &gene_model,
            strand,
            true,
            false,
            false,
            false,
        )
        .gene
        {
            counts.add(ci, g);
        }
    };
    let cmd = params.read_files_command.as_deref();

    for (ci, cell) in cells.iter().enumerate() {
        match &cell.read2 {
            // Single-end: count reads.
            None => {
                let mut reader =
                    crate::io::fastq::FastqReader::open(&cell.read1, cmd)?.with_params(params);
                loop {
                    let batch = reader.read_batch(10_000)?;
                    if batch.is_empty() {
                        break;
                    }
                    batch.par_iter().for_each(|read| {
                        stats.record_read_bases(read.sequence.len() as u64);
                        let Ok((transcripts, _chim, n_for_mapq, reason, _best)) =
                            align_read(&read.sequence, &read.name, index, params)
                        else {
                            return;
                        };
                        let n = if transcripts.is_empty() && n_for_mapq > 0 {
                            n_for_mapq
                        } else {
                            transcripts.len()
                        };
                        stats.record_alignment(n, max_multimaps);
                        if transcripts.is_empty() {
                            stats.record_unmapped_reason(
                                reason.unwrap_or(crate::stats::UnmappedReason::Other),
                            );
                        } else if transcripts.len() == 1 {
                            stats.record_transcript_stats(&transcripts[0]);
                        }
                        assign_count(ci, &transcripts);
                    });
                }
            }
            // Paired-end: align both mates as a fragment, count the fragment once
            // (gene from the union of both mates' overlaps).
            Some(r2) => {
                let mut reader = crate::io::fastq::PairedFastqReader::open(&cell.read1, r2, cmd)?
                    .with_params(params);
                loop {
                    let mut batch = Vec::with_capacity(10_000);
                    while batch.len() < 10_000 {
                        match reader.next_paired()? {
                            Some(p) => batch.push(p),
                            None => break,
                        }
                    }
                    if batch.is_empty() {
                        break;
                    }
                    batch.par_iter().for_each(|pr| {
                        stats.record_read_bases(
                            (pr.mate1.sequence.len() + pr.mate2.sequence.len()) as u64,
                        );
                        let Ok((results, _chim, n_for_mapq, reason, _best)) = align_paired_read(
                            &pr.mate1.sequence,
                            &pr.mate2.sequence,
                            &pr.name,
                            index,
                            params,
                        ) else {
                            return;
                        };
                        let n_pairs = results.len();
                        let mut trs = Vec::with_capacity(n_pairs * 2);
                        for r in results {
                            match r {
                                PairedAlignmentResult::BothMapped(pa) => {
                                    trs.push(pa.mate1_transcript);
                                    trs.push(pa.mate2_transcript);
                                }
                                PairedAlignmentResult::HalfMapped {
                                    mapped_transcript, ..
                                } => trs.push(mapped_transcript),
                            }
                        }
                        let n = if trs.is_empty() && n_for_mapq > 0 {
                            n_for_mapq
                        } else {
                            n_pairs
                        };
                        stats.record_alignment(n, max_multimaps);
                        if trs.is_empty() {
                            stats.record_unmapped_reason(
                                reason.unwrap_or(crate::stats::UnmappedReason::Other),
                            );
                        }
                        assign_count(ci, &trs);
                    });
                }
            }
        }
    }

    let solo_dir = params
        .solo_out_file_names
        .first()
        .cloned()
        .unwrap_or_else(|| "Solo.out/".to_string());
    let raw_dir = params.output_path(&format!("{solo_dir}Gene/raw/"));
    let gzip = matches!(params.solo_out_gzip.as_str(), "yes" | "Yes" | "true");
    let nnz = counts.write_matrix(&raw_dir, &gene_ann.gene_ids, &gene_ann.gene_names, gzip)?;
    info!(
        "STARsolo SmartSeq: wrote Gene/raw matrix ({} genes × {} cells, {} entries)",
        gene_ann.n_genes(),
        cells.len(),
        nnz,
    );
    stats.print_summary();
    Ok(stats)
}

/// Give records of a read from file `file_index` that file's read group
/// (`--outSAMattrRGline` with one entry per `--readFilesIn` file; STAR's
/// `outSAMattrRG.at(readFilesIndex)`, `ReadAlign_alignBAM.cpp:332-333`). The
/// writers stamp the first RG ID, so only files after the first need the tag
/// replaced, in place.
fn apply_rg_per_file(
    records: &mut [noodles::sam::alignment::record_buf::RecordBuf],
    rg_ids: &[String],
    file_index: u32,
) {
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::data::field::Value;
    let Some(id) = rg_ids.get(file_index as usize).filter(|_| file_index > 0) else {
        return;
    };
    for rec in records {
        if rec.data().get(&Tag::READ_GROUP).is_some() {
            rec.data_mut()
                .insert(Tag::READ_GROUP, Value::String(id.as_str().into()));
        }
    }
}

/// [`crate::io::sam::restore_read_letters`] over a batch's genomic and
/// transcriptome records; `letters(i)` are the `i`-th read's mates' raw letters.
fn restore_letters_batch<'a>(
    out: &mut BatchOut<AlignmentBatchResults>,
    letters: impl Fn(usize) -> (Option<&'a [u8]>, Option<&'a [u8]>),
) {
    for (i, res) in out.iter_mut().enumerate() {
        let (m1, m2) = letters(i);
        if let Ok(o) = res
            && (m1.is_some() || m2.is_some())
        {
            crate::io::sam::restore_read_letters(&mut o.sam_records.records, m1, m2);
            crate::io::sam::restore_read_letters(&mut o.transcriptome_records.records, m1, m2);
        }
    }
}

/// Flag every record of a read whose FASTQ name has the Illumina filter flag
/// `n:Y:` as not passing quality control (0x200), mapped or not, as STAR does
/// (`ReadAlign_outputTranscriptSAM.cpp:27,91`, `ReadAlign_alignBAM.cpp:146,198`).
/// STAR applies `--outSAMflagAND/OR` after setting the bit, on mapped records
/// only, so they are applied again here.
fn apply_qc_fail(
    records: &mut [noodles::sam::alignment::record_buf::RecordBuf],
    filter_flag: u8,
    params: &Parameters,
    and_or: bool,
) {
    if filter_flag != b'Y' {
        return;
    }
    for rec in records {
        rec.flags_mut()
            .insert(noodles::sam::alignment::record::Flags::QC_FAIL);
        if and_or && !rec.flags().is_unmapped() {
            crate::io::sam::apply_sam_flag_or_and(rec, params);
        }
    }
}

/// [`apply_qc_fail`] over a batch: `apply` is given the filter flag of each
/// read's result; `filter_flag(i)` is the flag of the batch's `i`-th read (mate 1
/// for pairs).
fn apply_qc_fail_batch<T>(
    params: &Parameters,
    out: &mut BatchOut<T>,
    filter_flag: impl Fn(usize) -> u8,
    apply: impl Fn(&mut T, u8, &Parameters),
) {
    for (i, res) in out.iter_mut().enumerate() {
        if let Ok(o) = res {
            apply(o, filter_flag(i), params);
        }
    }
}

/// [`apply_rg_per_file`] over a batch: `apply` is given the read groups and the
/// file of each read's result; `file_index(i)` is the file of the batch's `i`-th read.
fn apply_rg_per_file_batch<T>(
    params: &Parameters,
    out: &mut BatchOut<T>,
    file_index: impl Fn(usize) -> u32,
    apply: impl Fn(&mut T, &[String], u32),
) {
    if params.read_files_n() <= 1 {
        return;
    }
    let rg_ids = params.rg_id_per_file();
    if rg_ids.is_empty() {
        return;
    }
    for (i, res) in out.iter_mut().enumerate() {
        if let Ok(o) = res {
            apply(o, &rg_ids, file_index(i));
        }
    }
}

/// Comma-joined display of a mate's read files, for log messages.
fn join_paths(paths: &[std::path::PathBuf]) -> String {
    paths
        .iter()
        .map(|p| p.display().to_string())
        .collect::<Vec<_>>()
        .join(",")
}

/// Run single-pass alignment (original logic)
fn run_single_pass(
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    params: &Parameters,
    quant_ctx: Option<&std::sync::Arc<crate::quant::QuantContext>>,
    tr_idx: Option<&std::sync::Arc<crate::quant::transcriptome::TranscriptomeIndex>>,
    solo_ctx: Option<&std::sync::Arc<crate::solo::SoloContext>>,
) -> anyhow::Result<std::sync::Arc<crate::stats::AlignmentStats>> {
    use crate::io::bam::{BamWriter, SortedBamWriter};
    use crate::io::sam::SamWriter;
    use crate::params::OutSamFormat;
    use std::sync::Arc;

    // Initialize statistics collectors
    let stats = Arc::new(crate::stats::AlignmentStats::new());
    let sj_stats = Arc::new(crate::junction::SpliceJunctionStats::with_params(params));

    // Clone the quant Arc so each dispatch call can own a reference.
    let quant = quant_ctx.map(Arc::clone);
    let tr = tr_idx.map(Arc::clone);

    // Open transcriptome BAM writer if requested.
    let mut tr_writer: Option<BamWriter> = if let Some(tidx) = tr.as_ref() {
        let path = params.output_path("Aligned.toTranscriptome.out.bam");
        info!("Writing transcriptome BAM to {}", path.display());
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        Some(BamWriter::create_transcriptome(&path, tidx, params)?)
    } else {
        None
    };

    // Create unmapped FASTQ writers if --outReadsUnmapped Fastx
    use crate::io::fastq::UnmappedFastqWriter;
    use crate::params::OutReadsUnmapped;

    let is_paired = params.read_files_in.len() == 2 && !params.solo_enabled();
    let mut unmapped_w1: Option<UnmappedFastqWriter> =
        if params.out_reads_unmapped == OutReadsUnmapped::Fastx {
            let path = params.output_path("Unmapped.out.mate1");
            info!("Writing unmapped reads to {}", path.display());
            Some(UnmappedFastqWriter::create(&path)?)
        } else {
            None
        };
    let mut unmapped_w2: Option<UnmappedFastqWriter> =
        if params.out_reads_unmapped == OutReadsUnmapped::Fastx && is_paired {
            let path = params.output_path("Unmapped.out.mate2");
            info!("Writing unmapped mate2 reads to {}", path.display());
            Some(UnmappedFastqWriter::create(&path)?)
        } else {
            None
        };

    // 4. Route to SAM or BAM output based on --outSAMtype / --outStd
    use crate::params::OutStd;

    let out_type = &params.out_sam_type;

    // Build the boxed writer. As in STAR (Parameters.cpp), `--outStd` redirects
    // only the output of the matching kind (SAM, BAM_Unsorted or
    // BAM_SortedByCoordinate) to stdout; every other requested output still goes
    // to its file. `BAM Unsorted SortedByCoordinate` opens both BAM outputs and
    // feeds them the same records through a tee.
    // `--outSAMmode None` asks for no alignment output at all; everything else
    // (SJ.out.tab, Log.final.out, counts) is still produced, so the alignment
    // is still run and only the records are dropped.
    let mut writer: Box<dyn AlignmentWriter> = if params.out_sam_mode == "None" {
        info!("--outSAMmode None: no alignment records will be written");
        Box::new(NullWriter)
    } else {
        match out_type.format {
            OutSamFormat::Sam => {
                if params.out_std == OutStd::Sam {
                    info!("Writing SAM to stdout (--outStd SAM)");
                    Box::new(SamWriter::with_output(
                        std::io::BufWriter::new(std::io::stdout()),
                        &index.genome,
                        params,
                    )?)
                } else {
                    let output_path = params.output_path("Aligned.out.sam");
                    info!("Writing SAM to {}", output_path.display());
                    if let Some(parent) = output_path.parent() {
                        std::fs::create_dir_all(parent)?;
                    }
                    Box::new(SamWriter::create(&output_path, &index.genome, params)?)
                }
            }
            OutSamFormat::Bam => {
                let mut outputs: Vec<Box<dyn AlignmentWriter>> = Vec::new();
                if out_type.bam_unsorted {
                    outputs.push(if params.out_std == OutStd::BamUnsorted {
                        info!("Writing unsorted BAM to stdout (--outStd BAM_Unsorted)");
                        Box::new(BamWriter::with_output(
                            std::io::BufWriter::new(std::io::stdout()),
                            &index.genome,
                            params,
                        )?)
                    } else {
                        let output_path = params.output_path("Aligned.out.bam");
                        info!("Writing BAM to {}", output_path.display());
                        if let Some(parent) = output_path.parent() {
                            std::fs::create_dir_all(parent)?;
                        }
                        Box::new(BamWriter::create(&output_path, &index.genome, params)?)
                    });
                }
                if out_type.bam_sorted {
                    outputs.push(if params.out_std == OutStd::BamSortedByCoordinate {
                        info!(
                            "Writing coordinate-sorted BAM to stdout (--outStd BAM_SortedByCoordinate)"
                        );
                        Box::new(SortedBamWriter::create_stdout(&index.genome, params)?)
                    } else {
                        let output_path = params.output_path("Aligned.sortedByCoord.out.bam");
                        info!("Writing BAM to {}", output_path.display());
                        if let Some(parent) = output_path.parent() {
                            std::fs::create_dir_all(parent)?;
                        }
                        Box::new(SortedBamWriter::create(
                            &output_path,
                            &index.genome,
                            params,
                        )?)
                    });
                }
                if outputs.len() == 1 {
                    outputs.remove(0)
                } else {
                    Box::new(TeeWriter(outputs))
                }
            }
            OutSamFormat::None => {
                info!("--outSAMtype None: skipping alignment output (count/quant only)");
                Box::new(NullWriter)
            }
        }
    };

    // `--outSAMmode NoQS`: emit records without their quality strings.
    if params.out_sam_mode == "NoQS" {
        writer = Box::new(NoQsWriter(writer));
    }

    // Align reads through the boxed writer.
    //
    // Solo runs supply two `--readFilesIn` files (cDNA read + barcode read) but
    // are single-end *alignment* runs: only the cDNA read (file 0) is aligned.
    // The dedicated solo loop reads the barcode read in lockstep, quantifies
    // per cell, and otherwise emits the cDNA alignments like the SE path.
    if let Some(sctx) = solo_ctx {
        // Paired-end cDNA: either `--soloBarcodeMate 1` (5' 10x, barcode on mate
        // 1) or a third `--readFilesIn` barcode file. Otherwise the single-end
        // solo path (one cDNA read + a barcode read).
        if params.solo_paired_cdna() {
            align_reads_solo_pe(params, index, writer.as_mut(), &stats, &sj_stats, sctx)?;
        } else {
            align_reads_solo(params, index, writer.as_mut(), &stats, &sj_stats, sctx)?;
        }
        if let Some(ref mut w) = tr_writer {
            w.finish()?;
        }
        let sj_output_path = params.output_path("SJ.out.tab");
        // `--outSJtype None` suppresses SJ.out.tab entirely.
        if params.out_sj_type != "None" {
            sj_stats.write_output(&sj_output_path, &index.genome, params)?;
        }
        // Per-cell count matrices (raw + filtered), Summary.csv, and the SJ
        // feature matrix — written here where sj_stats is available.
        //
        // With `CB`/`UB` requested this has to precede the alignment output:
        // both tags come out of the readInfo that UMI collapsing fills, which is
        // why STAR only offers them for the (post-counting) sorted BAM.
        sctx.reserve_read_info(stats.total_reads() as usize);
        // `CB_samTagOut` produces no Solo.out matrices at all (`Solo.cpp:13`).
        if params.solo_type != params::SoloType::CbSamTagOut {
            write_solo_output(sctx, params, &stats, &sj_stats, index)?;
        } else {
            // STAR still writes Barcodes.stats (`Solo::processAndOutput`).
            crate::solo::write_barcode_stats(sctx, params)?;
        }
        if let Some(info) = sctx.tag_read_info() {
            let info = info.lock().unwrap();
            let umi_len = params.solo_umi_len as usize;
            writer.finish_with(&mut |record| {
                crate::io::sam::apply_solo_read_info(record, &info, &sctx.whitelist, umi_len);
            })?;
        } else {
            writer.finish()?;
        }
        stats.print_summary();
        return Ok(stats);
    }

    let n_align_files = params.read_files_in.len();
    match n_align_files {
        1 => align_reads_single_end(
            params,
            index,
            writer.as_mut(),
            &stats,
            &sj_stats,
            quant.as_ref(),
            tr.as_ref(),
            tr_writer.as_mut(),
            unmapped_w1.as_mut(),
        ),
        2 => align_reads_paired_end(
            params,
            index,
            writer.as_mut(),
            &stats,
            &sj_stats,
            quant.as_ref(),
            tr.as_ref(),
            tr_writer.as_mut(),
            unmapped_w1.as_mut(),
            unmapped_w2.as_mut(),
        ),
        n => anyhow::bail!("Invalid number of read files: {n} (expected 1 or 2)"),
    }?;

    writer.finish()?;

    // Flush transcriptome BAM.
    if let Some(ref mut w) = tr_writer {
        w.finish()?;
    }

    // 5. Write SJ.out.tab file
    let sj_output_path = params.output_path("SJ.out.tab");
    // `--outSJtype None` suppresses SJ.out.tab entirely.
    if params.out_sj_type != "None" {
        info!(
            "Writing splice junction statistics to {}",
            sj_output_path.display()
        );
        sj_stats.write_output(&sj_output_path, &index.genome, params)?;
    }

    // 6. Print summary
    stats.print_summary();

    Ok(stats)
}

/// Run two-pass alignment mode (`twoPassRunPass1.cpp`, `sjdbInsertJunctions.cpp`).
fn run_two_pass(
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    params: &Parameters,
    quant_ctx: Option<&std::sync::Arc<crate::quant::QuantContext>>,
    tr_idx: Option<&std::sync::Arc<crate::quant::transcriptome::TranscriptomeIndex>>,
    solo_ctx: Option<&std::sync::Arc<crate::solo::SoloContext>>,
) -> anyhow::Result<std::sync::Arc<crate::stats::AlignmentStats>> {
    use std::sync::Arc;

    // PASS 1: junction discovery (no quant counting in pass 1)
    info!("Two-pass mode: Pass 1 - Junction discovery");
    let pass1_dir = params.output_path("_STARpass1");
    std::fs::create_dir_all(&pass1_dir)?;
    let pass1_path = pass1_dir.join("SJ.out.tab");
    run_pass1(index, params, &pass1_dir)?;

    // Insert the first pass's junctions (all of SJ.out.tab, priority 0,
    // `sjdbInsertJunctions.cpp:24-35`) into the genome, Gsj and suffix array.
    // In pass 2 they are sjdb junctions like annotated ones.
    let mut pass2_index = (**index).clone();
    let pass1_raw = crate::junction::chr_start_end::parse_sjdb_chr_start_end(
        std::slice::from_ref(&pass1_path),
        &pass2_index.genome,
    )?;
    let prepared = pass2_index.prepare_raw_junctions(&pass1_raw, 0);
    let n_new = crate::index::sjdb_otf::insert_junctions(&mut pass2_index, prepared, params)?;
    info!(
        "Inserted {} new junctions from pass 1; {} sjdb junctions in total",
        n_new,
        pass2_index.prepared_junctions.len()
    );
    pass2_index.write_inserted_genome(params, false)?;

    // PASS 2: re-alignment with the extended genome (quant counts happen here)
    info!("Two-pass mode: Pass 2 - Re-alignment");
    run_single_pass(&Arc::new(pass2_index), params, quant_ctx, tr_idx, solo_ctx)
}

/// Run pass 1 of two-pass mode: align (up to `--twopass1readsN` reads) with
/// everything but the junction statistics switched off, as `twoPassRunPass1.cpp`
/// does, and write `SJ.out.tab` and `Log.final.out` into `_STARpass1/`.
fn run_pass1(
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    params: &Parameters,
    pass1_dir: &std::path::Path,
) -> anyhow::Result<()> {
    use std::sync::Arc;

    let time_start = chrono::Local::now();

    // P1 = P with the unnecessary calculations turned off (twoPassRunPass1.cpp:17-49).
    let mut params_pass1 = params.clone();
    params_pass1.out_filter_type = params::OutFilterType::Normal;
    params_pass1.out_sam_unmapped = params::OutSamUnmapped::None;
    params_pass1.out_reads_unmapped = params::OutReadsUnmapped::None;
    params_pass1.chim_segment_min = 0;
    params_pass1.wasp_output_mode = params::WaspOutputMode::None;
    // readMapNumber = min(pass1readsN, readMapNumber), both unsigned in STAR,
    // so -1 is "all".
    let limit = |n: i64| if n < 0 { u64::MAX } else { n as u64 };
    let n = limit(params.twopass1_reads_n).min(limit(params.read_map_number));
    if n != u64::MAX {
        params_pass1.read_map_number = n as i64;
        info!("Pass 1 will align {n} reads");
    } else {
        info!("Pass 1 will align all reads");
    }

    let stats = Arc::new(crate::stats::AlignmentStats::new());
    let sj_stats = Arc::new(crate::junction::SpliceJunctionStats::with_params(
        &params_pass1,
    ));

    // Create NullWriter (discard SAM/BAM output in pass 1)
    let mut null_writer = NullWriter;

    // Align reads (single-end or paired-end); no quant counting in pass 1.
    // Solo runs align only the cDNA read (file 0), so route to the SE path.
    let n_align_files = if params.solo_enabled() {
        1
    } else {
        params.read_files_in.len()
    };
    let time_map_start = chrono::Local::now();
    match n_align_files {
        1 => align_reads_single_end(
            &params_pass1,
            index,
            &mut null_writer,
            &stats,
            &sj_stats,
            None,
            None,
            None,
            None,
        )?,
        2 => align_reads_paired_end(
            &params_pass1,
            index,
            &mut null_writer,
            &stats,
            &sj_stats,
            None,
            None,
            None,
            None,
            None,
        )?,
        n => anyhow::bail!("Invalid number of read files: {n} (expected 1 or 2)"),
    }
    info!("Pass 1 aligned {} reads", stats.total_reads());

    // outputSJ(RAchunk1, P1): always written, whatever --outSJtype says
    // (twoPassRunPass1.cpp:74); then the pass's Log.final.out (:86-87).
    let sj_path = pass1_dir.join("SJ.out.tab");
    info!("Writing pass 1 junctions to {}", sj_path.display());
    sj_stats.write_output(&sj_path, &index.genome, &params_pass1)?;
    stats.write_log_final(
        &pass1_dir.join("Log.final.out"),
        time_start,
        time_map_start,
        chrono::Local::now(),
    )?;
    Ok(())
}

/// Reverse-complement an encoded read (A=0,C=1,G=2,T=3,N=4).  Shared by the
/// SE and PE transcriptome builders for the STAR `Read1[2]` soft-clip path.
fn rc_encode(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| crate::io::fastq::complement_base(b))
        .collect()
}

/// MAPQ of a transcriptome-space record set, from the number of transcript
/// alignments of the read (`alignBAM` is given `nTrOut = nAlignT`), not from
/// the genomic multimapper count. Shared by the SE and PE builders.
fn transcriptome_mapq(n_alignments: usize, params: &Parameters) -> u8 {
    crate::mapq::calculate_mapq(n_alignments, params.out_sam_mapq_unique)
}

/// Transcriptome-space records of one read plus what the writer needs to pick
/// the primary one. STAR draws the primary of a read's transcript alignments
/// from the per-thread generator that also serves the genomic multimapper
/// order (`ReadAlign_quantTranscriptome.cpp`: `rngUniformReal0to1(rngMultOrder)`),
/// so the draw has to happen in read order, in the single writer stage, and
/// the workers hand over every record flagged secondary.
#[derive(Default)]
struct TrRecords {
    records: Vec<noodles::sam::alignment::record_buf::RecordBuf>,
    /// Records per alignment (1 SE, 2 PE); 0 when the read is not mapped, in
    /// which case STAR does not call the generator for it.
    mates: usize,
}

impl TrRecords {
    /// Draw the primary alignment (`int(u * nAlignT)`, also when `nAlignT` is 0,
    /// where the draw is consumed and nothing is written) and clear its
    /// SECONDARY flag.
    fn finalize(
        mut self,
        rng: &mut crate::solo::libcxx_rng::Mt19937,
    ) -> Vec<noodles::sam::alignment::record_buf::RecordBuf> {
        if self.mates == 0 {
            return self.records;
        }
        let n = self.records.len() / self.mates;
        let pick = (rng.canonical_f64() * n as f64) as usize;
        if pick < n {
            for r in &mut self.records[pick * self.mates..(pick + 1) * self.mates] {
                let f = r.flags();
                *r.flags_mut() = f - noodles::sam::alignment::record::Flags::SECONDARY;
            }
        }
        self.records
    }
}

/// STAR's per-thread generator, `rngMultOrder.seed(runRNGseed*(iChunk+1))`,
/// for chunk 0: what a `--runThreadN 1` run uses. With more threads STAR hands
/// chunks to threads in a scheduling-dependent order, so its choice is not
/// reproducible; the single ordered stream here is the 1-thread result.
fn tr_primary_rng(params: &Parameters) -> crate::solo::libcxx_rng::Mt19937 {
    crate::solo::libcxx_rng::Mt19937::new(params.run_rng_seed as u32)
}

/// A read held for the second stage of `--outFilterType BySJout`, with its
/// 0-based index in the input (`--outSAMreadID Number`).
enum HeldRead {
    Se(u64, crate::io::fastq::EncodedRead),
    Pe(u64, crate::io::fastq::PairedRead),
}

/// What the second stage of BySJout maps a held read with.
struct Stage2 {
    /// The unannotated junctions (first and last intron base, absolute) that
    /// passed `outSJfilter*` in the first stage.
    novel: std::sync::Arc<std::collections::HashSet<(u64, u64)>>,
    /// Input index of each read of the batch (for `--outSAMreadID Number`).
    read_idx: Vec<u64>,
}

/// Count a mapped pair: by its number of alignments, as half-mapped when the primary
/// has one mate, and with its transcripts' statistics when it is unique.
fn record_pair_alignment_stats(
    stats: &crate::stats::AlignmentStats,
    results: &[crate::align::read_align::PairedAlignmentResult],
    max_multimaps: usize,
) {
    use crate::align::read_align::PairedAlignmentResult;
    stats.record_alignment(results.len(), max_multimaps);
    if matches!(
        results.first(),
        Some(PairedAlignmentResult::HalfMapped { .. })
    ) {
        stats.record_half_mapped();
    }
    if results.len() == 1 {
        for t in pair_result_transcripts(results) {
            stats.record_transcript_stats(t);
        }
    }
}

/// Every transcript (one per mate) of the alignments of a pair, in order.
fn pair_result_transcripts(
    results: &[crate::align::read_align::PairedAlignmentResult],
) -> Vec<&crate::align::transcript::Transcript> {
    use crate::align::read_align::PairedAlignmentResult;
    let mut trs = Vec::new();
    for result in results {
        match result {
            PairedAlignmentResult::BothMapped(pair) => {
                trs.push(&pair.mate1_transcript);
                trs.push(&pair.mate2_transcript);
            }
            PairedAlignmentResult::HalfMapped {
                mapped_transcript, ..
            } => trs.push(mapped_transcript),
        }
    }
    trs
}

/// Helper struct to hold alignment results from parallel processing
struct AlignmentBatchResults {
    sam_records: crate::io::sam::BufferedSamRecords,
    chimeric_alns: Vec<crate::chimeric::ChimericAlignment>,
    /// `--outFilterType BySJout`: the read has an unannotated junction, so STAR
    /// holds it (its output is empty here) and maps it again after all the other
    /// reads, with the novel junctions that passed `outSJfilter*` (the second
    /// stage). The read is kept to do that.
    held: Option<HeldRead>,
    /// Transcriptome-space SAM records for `--quantMode TranscriptomeSAM`.
    /// Empty unless that mode is enabled.
    transcriptome_records: TrRecords,
    /// Unmapped reads for `--outReadsUnmapped Fastx` (name, letters, qual).
    /// mate1 file (also used for SE). Empty unless that mode is enabled.
    unmapped_mate1: Vec<(String, Vec<u8>, Vec<u8>)>,
    /// Unmapped mate2 reads (PE only). Empty unless outReadsUnmapped=Fastx.
    unmapped_mate2: Vec<(String, Vec<u8>, Vec<u8>)>,
    /// `--outWigType bedGraph` signal contributions: (transcript, is_second_mate)
    /// per reported alignment. Empty unless enabled and the read/pair mapped within
    /// the multimap limit. `signal_n_tr` is the shared NH for all of them
    /// (transcripts.len() for SE, both_mapped.len() for PE).
    signal_contrib: Vec<(crate::align::transcript::Transcript, bool)>,
    signal_n_tr: usize,
}

impl AlignmentBatchResults {
    fn apply_rg(&mut self, rg_ids: &[String], file_index: u32) {
        apply_rg_per_file(&mut self.sam_records.records, rg_ids, file_index);
        apply_rg_per_file(&mut self.transcriptome_records.records, rg_ids, file_index);
    }

    /// 0x200 on the genomic and transcriptome records; `--outSAMflagAND/OR` is
    /// applied again to the genomic ones only.
    fn apply_qc_fail(&mut self, filter_flag: u8, params: &Parameters) {
        apply_qc_fail(&mut self.sam_records.records, filter_flag, params, true);
        apply_qc_fail(
            &mut self.transcriptome_records.records,
            filter_flag,
            params,
            false,
        );
    }
}

/// Reads per alignment batch, chosen so a batch's result vector stays an
/// ordinary-sized allocation.
///
/// [`run_batch_pipeline`] allocates a fresh `Vec<Result<T, Error>>` for every
/// batch and drops it once consumed. mimalloc serves anything past its
/// large-object threshold from the arena path rather than a thread-local page,
/// so once that vector crosses roughly 512 KB each batch pays a fresh mapping
/// and — with `arena_eager_commit` off, which `main` sets deliberately to keep
/// RSS down — faults every page back in. At the previous fixed 10,000 reads the
/// vector was 1.7 MB and that path accounted for ~38% of the samples in a solo
/// run.
///
/// The ceiling is the measured one. Sweeping batch size on a 2M-read solo run
/// (8 threads) put the optimum on a plateau from roughly 1000 to 2000 reads:
/// 10,000 took 3.46s, 3000 2.29s, 2000 2.15s, 1500 2.13s, 1000 2.17s, 250 2.58s.
/// Below the plateau per-batch dispatch starts to dominate, which is what the
/// floor guards. Some of the per-batch cost tracks the read count rather than
/// the result vector — sizing purely by bytes picked 4096 for the solo product
/// and left time on the table — so the count is capped as well.
///
/// The byte rule still earns its place as the other half: it keeps the
/// allocation under the threshold if the result struct grows later, rather than
/// leaving a tuned constant to rot.
fn batch_size_for<T>() -> usize {
    const TARGET_BYTES: usize = 384 * 1024;
    const MAX_READS: usize = 2048;
    (TARGET_BYTES / std::mem::size_of::<Result<T, error::Error>>().max(1)).clamp(512, MAX_READS)
}

/// One `Result` per read/pair in an aligned batch.
type BatchOut<T> = Vec<Result<T, error::Error>>;

/// Batches in flight beyond the one being consumed. 2 keeps the pool fed across
/// a batch's slow-tail read while bounding in-flight memory to a few batches.
const PIPELINE_DEPTH: usize = 2;

/// Fewest reads/pairs per rayon job when aligning a batch of `n`.
///
/// Splitting a batch down to single reads makes every split wake an idle worker
/// that finds little to do and spins in rayon's yield loop before sleeping, CPU
/// burnt for nothing. Jobs of up to 64 reads cut that churn; the `2n / threads`
/// bound keeps at least about `threads / 2` jobs per batch (three batches are in
/// flight) so a larger pool still has work for every thread.
/// Solo reads whose seed chains run interleaved in one call (see `align_reads_solo`).
const SOLO_SEED_READS: usize = 8;
/// Pairs whose seed chains run interleaved in one call (see `align_reads_paired_end`).
/// Timed on 2x75 pairs: 4 beat 1, 2 and 8 at 16 threads and the parent at 8 threads.
const PE_SEED_PAIRS: usize = 4;

fn par_min_len(n: usize) -> usize {
    (2 * n / rayon::current_num_threads()).clamp(1, 64)
}

/// Drive an ordered, bounded cross-batch alignment pipeline (shared by the SE,
/// PE, and solo read loops).
///
/// Decoded input batches arrive on `read_rx`. Each is aligned on the rayon pool
/// via `align`, with up to `depth + 1` batches in flight at once, so when one
/// batch is down to a single slow (dense-repeat) read the pool's idle workers
/// steal reads from the next batch instead of stalling at a per-batch barrier.
/// Finished batches are handed to `consume` strictly in input order; `consume`
/// returns `Ok(false)` to stop early (e.g. the downstream writer has gone away).
/// A panic inside `align` becomes an error batch rather than aborting the process
/// (rayon's default). `progress` is called with the running read count per batch.
fn run_batch_pipeline<In, Out>(
    read_rx: std::sync::mpsc::Receiver<Result<Vec<In>, error::Error>>,
    max_reads: u64,
    depth: usize,
    progress: impl Fn(u64),
    align: impl Fn(u64, Vec<In>) -> BatchOut<Out> + Clone + Send + 'static,
    mut consume: impl FnMut(BatchOut<Out>) -> anyhow::Result<bool>,
) -> anyhow::Result<()>
where
    In: Send + 'static,
    Out: Send + 'static,
{
    let mut inflight: std::collections::VecDeque<std::sync::mpsc::Receiver<BatchOut<Out>>> =
        std::collections::VecDeque::new();
    let mut read_count = 0u64;
    for msg in &read_rx {
        let mut batch = msg?;
        if batch.is_empty() {
            break;
        }
        let take = ((max_reads - read_count) as usize).min(batch.len());
        batch.truncate(take);

        // Batch base offset in input (FASTQ) order — threaded to `align` so per-read
        // indices (e.g. --outSAMreadID Number) are deterministic regardless of pool
        // scheduling: dispatch is sequential here, so `read_count` is this batch's base.
        let base = read_count;
        let align = align.clone();
        let (tx, rx) = std::sync::mpsc::sync_channel::<BatchOut<Out>>(1);
        rayon::spawn(move || {
            let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| align(base, batch)))
                .unwrap_or_else(|_| {
                    vec![Err(error::Error::Alignment(
                        "alignment task panicked".to_string(),
                    ))]
                });
            let _ = tx.send(out);
        });
        inflight.push_back(rx);

        read_count += take as u64;
        progress(read_count);

        // Forward completed batches (oldest first) once enough are in flight.
        // Blocks only this dispatcher, never the pool.
        while inflight.len() > depth {
            match inflight.pop_front().unwrap().recv() {
                Ok(done) => {
                    if !consume(done)? {
                        return Ok(());
                    }
                }
                Err(_) => return Ok(()),
            }
        }
        if read_count >= max_reads {
            break;
        }
    }
    // Owned so it is dropped here: closes the decode channel, so a producer blocked
    // on `--readMapNumber` early-exit unblocks and the caller's scope can join.
    drop(read_rx);
    // Drain the remaining in-flight batches in input order.
    while let Some(rx) = inflight.pop_front() {
        match rx.recv() {
            Ok(done) => {
                if !consume(done)? {
                    break;
                }
            }
            Err(_) => break,
        }
    }
    Ok(())
}

/// Build transcriptome-space records for a single-end read.  Projects every
/// surviving genome-space alignment onto all compatible transcripts, picks one
/// projected alignment at random as the primary (seeded by `per_read_seed`),
/// and emits SAM records with the transcriptome header.
#[allow(clippy::too_many_arguments)]
fn build_transcriptome_records_se(
    transcripts: &[crate::align::transcript::Transcript],
    read_name: &str,
    read_seq: &[u8],
    read_qual: &[u8],
    genome: &crate::genome::Genome,
    tr_idx: &crate::quant::transcriptome::TranscriptomeIndex,
    params: &Parameters,
    mapped: bool,
) -> Result<TrRecords, error::Error> {
    use crate::io::sam::SamWriter;
    use crate::quant::transcriptome::filter_and_project;

    let mates = usize::from(mapped);
    if transcripts.is_empty() || tr_idx.n_transcripts() == 0 {
        return Ok(TrRecords {
            records: Vec::new(),
            mates,
        });
    }

    let mode = params.quant_transcriptome_sam_output;
    let lread = read_seq.len() as u32;
    // STAR passes the RC read to soft-clip extension on reverse-strand
    // alignments (`Read1[2]`); we mirror that here.
    let rc = rc_encode(read_seq);

    let mut projected_all: Vec<crate::align::transcript::Transcript> = Vec::new();
    // STAR walks its alignments in `trMult` (window) order; the genomic output
    // sorts by score and position.
    let mut ordered: Vec<&crate::align::transcript::Transcript> = transcripts.iter().collect();
    ordered.sort_by_key(|t| t.output_rank);
    for aln in ordered {
        let bases: &[u8] = if aln.is_reverse { &rc } else { read_seq };
        projected_all.extend(filter_and_project(
            aln,
            bases,
            genome,
            tr_idx,
            lread,
            mode,
            params,
            aln.n_junction > 0,
        ));
    }

    if projected_all.is_empty() {
        return Ok(TrRecords {
            records: Vec::new(),
            mates,
        });
    }

    let mapq = transcriptome_mapq(projected_all.len(), params);

    let records = SamWriter::build_transcriptome_records(
        read_name,
        read_seq,
        read_qual,
        &projected_all,
        mapq,
        params,
        usize::MAX,
    )?;
    Ok(TrRecords { records, mates })
}

/// Paired-end version of `build_transcriptome_records_se`.
///
/// For each `PairedAlignment`, project mate1 and mate2 onto all transcripts
/// and keep only transcripts where both mates project successfully.  Emit one
/// SAM record per projected pair per mate (2 records per projected hit, in
/// mate1-then-mate2 order).
#[allow(clippy::too_many_arguments)]
fn build_transcriptome_records_pe<'a, I>(
    both_mapped: I,
    read_name: &str,
    m1_seq: &[u8],
    m1_qual: &[u8],
    m2_seq: &[u8],
    m2_qual: &[u8],
    genome: &crate::genome::Genome,
    tr_idx: &crate::quant::transcriptome::TranscriptomeIndex,
    params: &Parameters,
    mapped: bool,
) -> Result<TrRecords, error::Error>
where
    I: IntoIterator<Item = &'a crate::align::read_align::PairedAlignment>,
{
    use crate::io::sam::SamWriter;
    use crate::quant::transcriptome::filter_and_project_pair;

    let mates = if mapped { 2 } else { 0 };
    if tr_idx.n_transcripts() == 0 {
        return Ok(TrRecords {
            records: Vec::new(),
            mates,
        });
    }

    let mode = params.quant_transcriptome_sam_output;
    let lread1 = m1_seq.len() as u32;
    let lread2 = m2_seq.len() as u32;
    let m1_rc = rc_encode(m1_seq);
    let m2_rc = rc_encode(m2_seq);

    // For each both-mapped pair, project the pair onto the transcripts that
    // contain both mates (STAR's single-`Transcript` pair projection).
    let mut all_projected: Vec<(
        crate::align::transcript::Transcript,
        crate::align::transcript::Transcript,
    )> = Vec::new();
    // STAR walks its alignments in `trMult` order, which the genomic output
    // does not keep (it sorts by score and position).
    let mut both_mapped: Vec<&crate::align::read_align::PairedAlignment> =
        both_mapped.into_iter().collect();
    both_mapped.sort_by_key(|p| p.output_rank);
    for pair in both_mapped {
        let m1 = &pair.mate1_transcript;
        let m2 = &pair.mate2_transcript;
        let m1_bases: &[u8] = if m1.is_reverse { &m1_rc } else { m1_seq };
        let m2_bases: &[u8] = if m2.is_reverse { &m2_rc } else { m2_seq };
        let spliced = m1.n_junction + m2.n_junction > 0;
        all_projected.extend(filter_and_project_pair(
            m1, m2, m1_bases, m2_bases, genome, tr_idx, lread1, lread2, mode, params, spliced,
        ));
    }

    if all_projected.is_empty() {
        return Ok(TrRecords {
            records: Vec::new(),
            mates,
        });
    }

    let n_alignments = all_projected.len();
    let mapq = transcriptome_mapq(n_alignments, params);
    let primary_hit = usize::MAX;

    // Build one record per mate per projected pair in a single call each,
    // then stamp paired flags and interleave as mate1, mate2, mate1, mate2…
    let (p1s, p2s): (Vec<_>, Vec<_>) = all_projected.into_iter().unzip();
    let mut rec1s = SamWriter::build_transcriptome_records(
        read_name,
        m1_seq,
        m1_qual,
        &p1s,
        mapq,
        params,
        primary_hit,
    )?;
    let mut rec2s = SamWriter::build_transcriptome_records(
        read_name,
        m2_seq,
        m2_qual,
        &p2s,
        mapq,
        params,
        primary_hit,
    )?;

    use noodles::sam::alignment::record::Flags;
    for r in &mut rec1s {
        *r.flags_mut() |= Flags::SEGMENTED | Flags::FIRST_SEGMENT;
    }
    for r in &mut rec2s {
        *r.flags_mut() |= Flags::SEGMENTED | Flags::LAST_SEGMENT;
    }

    for (((r1, r2), p1), p2) in rec1s
        .iter_mut()
        .zip(rec2s.iter_mut())
        .zip(p1s.iter())
        .zip(p2s.iter())
    {
        crate::io::sam::apply_pe_transcriptome_mate_fields(r1, r2, p1, p2)?;
    }

    let mut out: Vec<noodles::sam::alignment::record_buf::RecordBuf> =
        Vec::with_capacity(n_alignments * 2);
    // STAR writes the segment on the left of the transcript-space alignment
    // first (`alignBAM`: imate 0 is the first block group), which is mate2
    // when the projected mate1 is on the reverse strand.
    for ((r1, r2), p1) in rec1s.into_iter().zip(rec2s).zip(p1s.iter()) {
        if p1.is_reverse {
            out.push(r2);
            out.push(r1);
        } else {
            out.push(r1);
            out.push(r2);
        }
    }
    Ok(TrRecords {
        records: out,
        mates,
    })
}

/// STAR's BySJout hold test for one alignment: some junction of it is not
/// in the sjdb (`canonSJ >= 0 && sjAnnot == 0`). A junction counts as
/// annotated when the stitcher flagged it or its CIGAR coordinates are in the
/// junction database (the flag is missing for an annotated junction reached by
/// extension, the coordinates for one that sits in a repeat).
fn has_unannotated_junction(
    transcript: &crate::align::transcript::Transcript,
    index: &crate::index::GenomeIndex,
) -> bool {
    use cigar::op::Kind;
    let mut pos = transcript.genome_start;
    let mut n_skip = 0usize;
    let flags_match = transcript.junction_annotated.len()
        == transcript
            .cigar
            .iter()
            .filter(|op| op.kind() == Kind::Skip)
            .count();
    for op in &transcript.cigar {
        match op.kind() {
            Kind::Skip => {
                let (start, end) = (pos, pos + op.len() as u64 - 1);
                let flagged = flags_match && transcript.junction_annotated[n_skip];
                if !flagged
                    && !(0..=2u8).any(|st| {
                        index
                            .junction_db
                            .is_annotated(transcript.chr_idx, start, end, st)
                    })
                {
                    return true;
                }
                n_skip += 1;
                pos += op.len() as u64;
            }
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion => {
                pos += op.len() as u64;
            }
            _ => {}
        }
    }
    false
}

/// Extract SjKey junction identifiers from a transcript's CIGAR.
/// Used to check if a read's junctions survive outSJfilter* for BySJout mode.
fn extract_junction_keys(
    transcript: &crate::align::transcript::Transcript,
    index: &crate::index::GenomeIndex,
) -> Vec<crate::junction::SjKey> {
    use crate::align::score::AlignmentScorer;
    use cigar::op::Kind;

    let scorer = AlignmentScorer::from_params_minimal();
    let mut keys = Vec::new();
    let mut genome_pos = transcript.genome_start;

    for op in &transcript.cigar {
        match op.kind() {
            Kind::Skip => {
                let intron_len = op.len();
                let intron_start = genome_pos;
                let intron_end = genome_pos + intron_len as u64 - 1;

                let motif =
                    scorer.detect_splice_motif(genome_pos, intron_len as u32, &index.genome);
                let strand = match motif.implied_strand() {
                    Some('+') => 1u8,
                    Some('-') => 2u8,
                    _ => 0u8,
                };
                let encoded_motif = crate::junction::encode_motif(motif);

                keys.push(crate::junction::SjKey {
                    chr_idx: transcript.chr_idx,
                    intron_start,
                    intron_end,
                    strand,
                    motif: encoded_motif,
                });

                genome_pos += intron_len as u64;
            }
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion => {
                genome_pos += op.len() as u64;
            }
            Kind::Insertion | Kind::SoftClip | Kind::HardClip | Kind::Pad => {}
        }
    }

    keys
}

/// Write the four `--outWigType bedGraph` stranded tracks (STAR's `Signal.{Unique,
/// UniqueMultiple}.str{1,2}.out.bg`). No-op if `signal` is `None` (feature disabled).
/// RPM scales the `Unique` tracks by `1e6/nUniq` and `UniqueMultiple` by
/// `1e6/(nUniq+nMult)` (STAR `signalFromBAM` `normFactor[0]` vs `[1]`); one norm
/// for both would double `UniqueMultiple` when multimappers exist.
fn write_signal_tracks(
    signal: Option<&crate::signal::Signal>,
    sig_n_uniq: u64,
    sig_n_mult: u64,
    params: &Parameters,
) -> anyhow::Result<()> {
    let Some(sig) = signal else {
        return Ok(());
    };
    let norm_unique = if sig_n_uniq > 0 {
        1.0e6 / sig_n_uniq as f64
    } else {
        0.0
    };
    let norm_mult = if sig_n_uniq + sig_n_mult > 0 {
        1.0e6 / (sig_n_uniq + sig_n_mult) as f64
    } else {
        0.0
    };
    for (unique, strand, file) in [
        (true, 0, "Signal.Unique.str1.out.bg"),
        (false, 0, "Signal.UniqueMultiple.str1.out.bg"),
        (true, 1, "Signal.Unique.str2.out.bg"),
        (false, 1, "Signal.UniqueMultiple.str2.out.bg"),
    ] {
        let body = if params.out_wig_rpm() {
            let norm = if unique { norm_unique } else { norm_mult };
            sig.bedgraph_rpm(unique, strand, norm)
        } else {
            sig.bedgraph(unique, strand)
        };
        std::fs::write(params.output_path(file), body)?;
    }
    Ok(())
}

/// `--readMapNumber` as a read count.
fn read_limit(params: &Parameters) -> u64 {
    if params.read_map_number < 0 {
        u64::MAX
    } else {
        params.read_map_number as u64
    }
}

/// First stage of every read loop: decode batches on their own thread, so inflate
/// overlaps alignment. The bounded channel (depth 2) is the backpressure; dropping
/// the receiver stops the thread.
fn spawn_decoder<'scope, T: Send + 'scope>(
    scope: &'scope std::thread::Scope<'scope, '_>,
    mut read_batch: impl FnMut() -> Result<Vec<T>, error::Error> + Send + 'scope,
) -> std::sync::mpsc::Receiver<Result<Vec<T>, error::Error>> {
    let (tx, rx) = std::sync::mpsc::sync_channel(2);
    scope.spawn(move || {
        loop {
            match read_batch() {
                Ok(batch) => {
                    let last = batch.is_empty();
                    if tx.send(Ok(batch)).is_err() || last {
                        break;
                    }
                }
                Err(e) => {
                    let _ = tx.send(Err(e));
                    break;
                }
            }
        }
    });
    rx
}

/// `Chimeric.out.junction` writer, when `--chimSegmentMin` and `--chimOutType` ask for it.
fn open_chimeric_writer(
    params: &Parameters,
) -> anyhow::Result<Option<crate::chimeric::ChimericJunctionWriter>> {
    if params.chim_segment_min == 0 || !params.chim_out_junctions() {
        return Ok(None);
    }
    info!(
        "Chimeric detection enabled (chimSegmentMin={})",
        params.chim_segment_min
    );
    Ok(Some(
        crate::chimeric::ChimericJunctionWriter::new_with_multimap(
            &params.out_file_name_prefix,
            params.chim_multimap_nmax > 0,
        )?,
    ))
}

/// WASP allele-specific filtering: load the VCF once (shared read-only across the
/// parallel per-read closures). `None` unless --waspOutputMode SAMtag.
fn load_wasp_context(
    params: &Parameters,
    index: &crate::index::GenomeIndex,
) -> anyhow::Result<std::sync::Arc<Option<crate::wasp::WaspContext>>> {
    if params.wasp_output_mode != params::WaspOutputMode::SAMtag {
        return Ok(std::sync::Arc::new(None));
    }
    let vcf = params
        .var_vcf_file
        .as_ref()
        .expect("validated: SAMtag requires --varVCFfile");
    let ctx = crate::wasp::WaspContext::load(
        vcf,
        &index.genome.chr_name,
        &index.genome.chr_start,
        params,
    )
    .map_err(|source| error::Error::Io {
        source,
        path: vcf.clone(),
    })?;
    info!(
        "WASP: loaded {} heterozygous SNVs from {}",
        ctx.snps.len(),
        vcf.display()
    );
    Ok(std::sync::Arc::new(Some(ctx)))
}

/// Which records a read may produce; the same rules for all four read loops.
#[derive(Clone, Copy)]
struct OutputRules {
    /// `--outSAMtype None` (quant or count only) builds no SAM records at all.
    emit_sam: bool,
    output_unmapped: bool,
    max_multimaps: usize,
}

impl OutputRules {
    fn new(params: &Parameters) -> Self {
        let emit_sam = params.emits_alignments();
        Self {
            emit_sam,
            output_unmapped: emit_sam && params.out_sam_unmapped != params::OutSamUnmapped::None,
            max_multimaps: params.out_filter_multimap_nmax as usize,
        }
    }

    /// Build the SAM records of one read or pair, by its mapping outcome.
    /// `within_limit`: it is reported rather than dropped for too many loci.
    fn build_records(
        &self,
        buffer: &mut crate::io::sam::BufferedSamRecords,
        unmapped: bool,
        within_limit: bool,
        build_unmapped: impl FnOnce(&mut crate::io::sam::BufferedSamRecords) -> Result<(), error::Error>,
        build_mapped: impl FnOnce(&mut crate::io::sam::BufferedSamRecords) -> Result<(), error::Error>,
    ) -> Result<(), error::Error> {
        if !self.emit_sam {
            Ok(())
        } else if unmapped {
            if self.output_unmapped {
                build_unmapped(buffer)
            } else {
                Ok(())
            }
        } else if within_limit {
            build_mapped(buffer)
        } else {
            Ok(())
        }
    }
}

/// The output QNAME of a read: its 1-based input index under
/// `--outSAMreadID Number` (from the input order, not the execution order).
fn output_read_name(params: &Parameters, read_no: u64, name: &str) -> String {
    if params.out_sam_read_id == crate::params::OutSamReadId::Number {
        (read_no + 1).to_string()
    } else {
        name.to_string()
    }
}

/// `Log.final.out` accounting of a single read.
fn record_single_stats(
    stats: &crate::stats::AlignmentStats,
    transcripts: &[crate::align::transcript::Transcript],
    n_for_mapq: usize,
    unmapped_reason: Option<crate::stats::UnmappedReason>,
    max_multimaps: usize,
) {
    // For too-many-loci, n_for_mapq carries the true loci count while
    // transcripts is empty.
    let n_for_stats = if transcripts.is_empty() && n_for_mapq > 0 {
        n_for_mapq
    } else {
        transcripts.len()
    };
    stats.record_alignment(n_for_stats, max_multimaps);
    if transcripts.is_empty() && unmapped_reason.is_some() {
        stats
            .record_unmapped_reason(unmapped_reason.unwrap_or(crate::stats::UnmappedReason::Other));
    } else if transcripts.len() == 1 {
        stats.record_transcript_stats(&transcripts[0]);
    }
}

/// A pair's alignments by kind.
struct PairOutcome<'a> {
    has_half_mapped: bool,
    both_mapped: Vec<&'a crate::align::read_align::PairedAlignment>,
    is_unique: bool,
}

impl<'a> PairOutcome<'a> {
    fn new(results: &'a [crate::align::read_align::PairedAlignmentResult]) -> Self {
        use crate::align::read_align::PairedAlignmentResult;
        let has_half_mapped = results
            .iter()
            .any(|r| matches!(r, PairedAlignmentResult::HalfMapped { .. }));
        let both_mapped: Vec<_> = results
            .iter()
            .filter_map(|r| match r {
                PairedAlignmentResult::BothMapped(pa) => Some(pa.as_ref()),
                PairedAlignmentResult::HalfMapped { .. } => None,
            })
            .collect();
        let is_unique = results.len() == 1;
        Self {
            has_half_mapped,
            both_mapped,
            is_unique,
        }
    }
}

/// `Log.final.out` accounting of a pair.
fn record_pair_stats(
    stats: &crate::stats::AlignmentStats,
    results: &[crate::align::read_align::PairedAlignmentResult],
    n_for_mapq: usize,
    unmapped_reason: Option<crate::stats::UnmappedReason>,
    max_multimaps: usize,
) {
    if results.is_empty() {
        stats.record_alignment(n_for_mapq, max_multimaps);
        stats
            .record_unmapped_reason(unmapped_reason.unwrap_or(crate::stats::UnmappedReason::Other));
    } else {
        record_pair_alignment_stats(stats, results, max_multimaps);
    }
}

/// SAM records of a pair with at least one mapped mate; `annotate` adds what only
/// its read loop knows (WASP and splicing tags, STARsolo gene tags).
#[allow(clippy::too_many_arguments)]
fn build_aligned_pair_records(
    buffer: &mut crate::io::sam::BufferedSamRecords,
    read_name: &str,
    mates: [&crate::io::fastq::EncodedRead; 2],
    clips: [[usize; 2]; 2],
    results: &[crate::align::read_align::PairedAlignmentResult],
    outcome: &PairOutcome<'_>,
    genome: &crate::genome::Genome,
    params: &Parameters,
    n_for_mapq: usize,
    annotate: impl FnOnce(
        &mut Vec<noodles::sam::alignment::record_buf::RecordBuf>,
        &[crate::align::read_align::PairedAlignment],
    ) -> Result<(), error::Error>,
) -> Result<(), error::Error> {
    use crate::align::read_align::PairedAlignment;
    use crate::io::sam::SamWriter;
    let [m1, m2] = mates;
    let [[m1_clip5p, m1_clip3p], [m2_clip5p, m2_clip3p]] = clips;
    let mut records = SamWriter::build_paired_records(
        read_name,
        &m1.sequence,
        &m1.quality,
        &m2.sequence,
        &m2.quality,
        m1_clip5p,
        m1_clip3p,
        m2_clip5p,
        m2_clip3p,
        results,
        genome,
        params,
        n_for_mapq,
    )?;
    // shortcut: a read with a single-mate alignment gets none of the `annotate`
    // tags, upgrade when they take such a read.
    if !outcome.has_half_mapped {
        let paired_alns: Vec<PairedAlignment> =
            outcome.both_mapped.iter().copied().cloned().collect();
        annotate(&mut records, &paired_alns)?;
    }
    for record in records {
        buffer.push(record);
    }
    Ok(())
}

/// The output handles of the single-end and paired-end loops, owned by
/// [`run_writer_stage`]. The second unmapped writer is `Unmapped.out.mate2`.
struct ReadWriters<'a, W: ?Sized> {
    writer: &'a mut W,
    tr_writer: Option<&'a mut crate::io::bam::BamWriter>,
    unmapped: [Option<&'a mut crate::io::fastq::UnmappedFastqWriter>; 2],
    chimeric: Option<crate::chimeric::ChimericJunctionWriter>,
}

/// The writer stage of the single-end and paired-end loops, on its own thread:
/// writes the aligned batches in input order, then maps the reads BySJout held
/// and writes those. `process` aligns a batch; `records_per_read` is what one
/// read adds to the RPM counters (STAR `signalFromBAM` counts BAM records: 1 for
/// a read, 2 for a pair).
#[allow(clippy::too_many_arguments)]
fn run_writer_stage<W: AlignmentWriter + ?Sized, R>(
    params: &Parameters,
    index: &crate::index::GenomeIndex,
    stats: &crate::stats::AlignmentStats,
    sj_stats1: &crate::junction::SpliceJunctionStats,
    batch_size: usize,
    records_per_read: u64,
    mut outputs: ReadWriters<'_, W>,
    results: std::sync::mpsc::Receiver<BatchOut<AlignmentBatchResults>>,
    process: impl Fn(u64, &[R], Option<&Stage2>) -> BatchOut<AlignmentBatchResults>,
    unhold: impl Fn(HeldRead) -> (u64, R),
) -> anyhow::Result<()> {
    let mut tr_rng = tr_primary_rng(params);
    // --outWigType bedGraph: the coverage signal + RPM counters are folded here
    // (sequential, in chunk order): the Vec<f64> accumulator isn't safe to update
    // from the parallel per-read closures.
    let mut signal = params
        .out_wig_bedgraph()
        .then(|| crate::signal::Signal::new(&index.genome.chr_name, &index.genome.chr_length));
    let (mut sig_n_uniq, mut sig_n_mult) = (0u64, 0u64);
    // Writes one read's results; a held read is handed back instead.
    let mut emit = |batch: AlignmentBatchResults| -> anyhow::Result<Option<HeldRead>> {
        // Chimeric alignments first, also for a held read: STAR detects
        // chimeras before the BySJout hold (`ReadAlign_oneRead.cpp:96,111`) and
        // not in the second stage (`ReadAlign_chimericDetection.cpp:23`).
        if let Some(chim_writer) = outputs.chimeric.as_mut() {
            for chim_aln in &batch.chimeric_alns {
                chim_writer.write_alignment(
                    chim_aln,
                    &index.genome.chr_name,
                    &index.genome.chr_start,
                    &chim_aln.read_name,
                )?;
            }
        }
        if batch.held.is_some() {
            return Ok(batch.held);
        }

        // --outWigType bedGraph: fold this read's contribution.
        if let Some(sig) = signal.as_mut()
            && !batch.signal_contrib.is_empty()
        {
            if batch.signal_n_tr == 1 {
                sig_n_uniq += records_per_read;
            } else {
                sig_n_mult += records_per_read;
            }
            for (tr, second_mate) in &batch.signal_contrib {
                sig.add_transcript(&index.genome, tr, batch.signal_n_tr, *second_mate);
            }
        }

        // Write SAM/BAM records
        outputs.writer.write_batch(&batch.sam_records.records)?;

        // Write transcriptome-space records (if enabled)
        if let Some(tw) = outputs.tr_writer.as_mut() {
            tw.write_batch(&batch.transcriptome_records.finalize(&mut tr_rng))?;
        }

        // Write unmapped FASTQ records
        for (uw, reads) in outputs
            .unmapped
            .iter_mut()
            .zip([&batch.unmapped_mate1, &batch.unmapped_mate2])
        {
            if let Some(uw) = uw {
                for (name, seq, qual) in reads {
                    uw.write_record(name, seq, qual)?;
                }
            }
        }
        Ok(None)
    };
    let mut held: Vec<HeldRead> = Vec::new();
    for batch_results in results {
        for result in batch_results {
            if let Some(h) = emit(result?)? {
                held.push(h);
            }
        }
    }

    // Second stage of BySJout: the held reads, mapped again after all the
    // others (STAR `ReadAlignChunk_processChunks.cpp`) with the novel
    // junctions that passed `outSJfilter*` in the first stage.
    if params.out_filter_type == params::OutFilterType::BySJout {
        let novel = std::sync::Arc::new(sj_stats1.bysjout_novel_junctions(params));
        info!(
            "BySJout: {} novel junctions passed filtering, mapping {} held reads again",
            novel.len(),
            held.len()
        );
        let mut pending = std::mem::take(&mut held);
        while !pending.is_empty() {
            let rest = pending.split_off(batch_size.min(pending.len()));
            let (idx, reads): (Vec<u64>, Vec<R>) = pending.into_iter().map(&unhold).unzip();
            let stage2 = Stage2 {
                novel: std::sync::Arc::clone(&novel),
                read_idx: idx,
            };
            for result in process(0, &reads, Some(&stage2)) {
                emit(result?)?;
            }
            pending = rest;
        }
    }

    // --outWigType bedGraph: write the four Signal.*.out.bg tracks.
    write_signal_tracks(signal.as_ref(), sig_n_uniq, sig_n_mult, params)?;

    // Flush chimeric output if enabled
    if let Some(chim_writer) = outputs.chimeric.as_mut() {
        // --chimOutJunctionFormat 1: STAR-Fusion comment trailer with read counts
        // (# Nreads <total>\tNreadsUnique <uniquely_mapped>\tNreadsMulti <multi_mapped>).
        if params.chim_out_junction_format == 1 {
            use std::sync::atomic::Ordering;
            let command_line = params.command_line.as_deref().unwrap_or("");
            let n_reads = stats.total_reads.load(Ordering::Relaxed);
            let n_unique = stats.uniquely_mapped.load(Ordering::Relaxed);
            let n_multi = stats.multi_mapped.load(Ordering::Relaxed);
            chim_writer.write_format1_trailer(command_line, n_reads, n_unique, n_multi)?;
        }
        chim_writer.flush()?;
        info!("Chimeric junction output complete");
    }

    // Flush unmapped FASTQ writers
    for uw in outputs.unmapped.iter_mut().flatten() {
        uw.flush()?;
    }
    Ok(())
}

/// Per-read result of the solo loops (one outcome per quantified feature).
struct SoloReadProduct {
    sam_records: crate::io::sam::BufferedSamRecords,
    per_feature: Vec<crate::solo::FeatureOutcome>,
    sj: crate::solo::SjRecords,
    velocyto: Option<crate::solo::VelocytoRecord>,
}

impl SoloReadProduct {
    fn new(
        sam_records: crate::io::sam::BufferedSamRecords,
        outcome: crate::solo::SoloReadOutcome,
    ) -> Self {
        Self {
            sam_records,
            per_feature: outcome.per_feature,
            sj: outcome.sj,
            velocyto: outcome.velocyto,
        }
    }
}

/// Run-wide switches of the solo loops.
#[derive(Clone, Copy)]
struct SoloRules {
    /// STARsolo barcode tags requested for this run (BAM output only, as in STAR).
    tags: crate::params::SamAttributes,
    /// Read indices for STAR's readInfo (the CB/UB tags, Velocyto).
    track_read_info: bool,
    /// The private tag that carries the read index to the sorted BAM's CB/UB pass.
    stamp_read_index: bool,
    /// `--soloType CB_samTagOut`: barcodes become SAM tags, nothing is counted.
    tag_out_only: bool,
}

impl SoloRules {
    fn new(params: &Parameters, solo: &crate::solo::SoloContext) -> Self {
        let emit_sam = params.emits_alignments();
        Self {
            tags: if emit_sam {
                params.solo_sam_tags()
            } else {
                crate::params::SamAttributes::empty()
            },
            track_read_info: solo.read_info_enabled(),
            stamp_read_index: emit_sam && solo.tag_read_info().is_some(),
            tag_out_only: params.solo_type == params::SoloType::CbSamTagOut,
        }
    }
}

/// `CB_samTagOut` skips all quantification: the barcode is corrected for the CB
/// tag and nothing is counted.
fn solo_tag_out(
    solo: &crate::solo::SoloContext,
    barcode: &Result<crate::solo::CellBarcode, crate::solo::BarcodeMiss>,
) -> (crate::solo::SoloReadOutcome, Option<String>) {
    let mut outcome = crate::solo::SoloReadOutcome::default();
    let corrected = barcode
        .as_ref()
        .map_err(|m| solo.record_barcode_miss(*m))
        .ok()
        .map(|bc| {
            let (tags, corrected) = solo.tag_barcode(bc);
            outcome.barcode = Some(tags);
            corrected
        });
    (outcome, corrected)
}

/// STARsolo gene tags on a read's records, one set per alignment in output order.
fn add_gene_tags_in_output_order(
    records: &mut [noodles::sam::alignment::record_buf::RecordBuf],
    mut tags: Vec<crate::solo::AlignGeneTag>,
    output_rank: impl Fn(usize) -> u32,
    records_per_align: usize,
    attrs: crate::params::SamAttributes,
) {
    let mut order: Vec<usize> = (0..tags.len()).collect();
    order.sort_by_key(|&i| output_rank(i));
    let tags: Vec<_> = order
        .iter()
        .map(|&i| std::mem::take(&mut tags[i]))
        .collect();
    crate::io::sam::add_align_gene_tags(records, &tags, records_per_align, attrs);
}

/// STARsolo per-read tags: the barcode tags (CR/CY/UR/UY/sM/sS/sQ, plus CB for a
/// CB_samTagOut run) go on every record of the read, mapped or unmapped, as in
/// STAR, and so does the private read index.
#[allow(clippy::too_many_arguments)]
fn add_solo_read_tags(
    buffer: &mut crate::io::sam::BufferedSamRecords,
    params: &Parameters,
    rules: &SoloRules,
    barcode: Option<&crate::solo::CellBarcode>,
    barcode_read: Option<&crate::io::fastq::EncodedRead>,
    outcome_tags: Option<crate::solo::SoloBarcodeTags>,
    cb_corrected: Option<String>,
    read_index: u32,
) {
    if !rules.tags.is_empty() {
        let values =
            crate::solo::SoloTagStrings::build(barcode, barcode_read, outcome_tags, cb_corrected);
        crate::io::sam::add_solo_barcode_tags(&mut buffer.records, &values.as_values(), rules.tags);
        // The barcode tags arrive after the buffer put the
        // record's tags in `--outSAMattributes` order.
        for record in &mut buffer.records {
            crate::io::sam::order_record_tags(record, &params.out_sam_attributes);
        }
    }
    if rules.stamp_read_index {
        crate::io::sam::add_solo_read_index(&mut buffer.records, read_index);
    }
}

/// Consumer stage of the solo loops, on the dispatcher thread (which owns `writer`),
/// so SAM output and matrix order follow the input.
fn consume_solo_products<W: AlignmentWriter + ?Sized>(
    solo: &crate::solo::SoloContext,
    writer: &mut W,
    products: BatchOut<SoloReadProduct>,
) -> anyhow::Result<bool> {
    use crate::solo::{SoloCountRecord, SoloMultiRecord};
    let n_feat = solo.features.len();
    let mut feat_records: Vec<Vec<SoloCountRecord>> = (0..n_feat).map(|_| Vec::new()).collect();
    let mut feat_multi: Vec<Vec<SoloMultiRecord>> = (0..n_feat).map(|_| Vec::new()).collect();
    let mut feat_multi_gene: Vec<Vec<crate::solo::MultiGeneRecord>> =
        (0..n_feat).map(|_| Vec::new()).collect();
    let mut sj_batch = crate::solo::SjRecords::default();
    let mut velo_batch: Vec<crate::solo::VelocytoRecord> = Vec::new();
    // STAR's no-feature records, per feature (readInfo is per feature).
    let mut no_feature: Vec<Vec<SoloCountRecord>> = (0..n_feat).map(|_| Vec::new()).collect();
    let mut no_feature_multi: Vec<Vec<SoloMultiRecord>> = (0..n_feat).map(|_| Vec::new()).collect();
    for result in products {
        let product = result?;
        writer.write_batch(&product.sam_records.records)?;
        for (fi, fo) in product.per_feature.into_iter().enumerate() {
            if let Some(r) = fo.record {
                feat_records[fi].push(r);
            }
            if let Some(m) = fo.multi {
                feat_multi[fi].push(m);
            }
            if let Some(mg) = fo.multi_gene {
                feat_multi_gene[fi].push(mg);
            }
            if let Some(r) = fo.no_feature {
                no_feature[fi].push(r);
            }
            if let Some(m) = fo.no_feature_multi {
                no_feature_multi[fi].push(m);
            }
        }
        sj_batch.append(product.sj);
        velo_batch.extend(product.velocyto);
    }
    for (fi, recorder) in solo.recorders.iter().enumerate() {
        recorder.extend(
            std::mem::take(&mut feat_records[fi]),
            std::mem::take(&mut feat_multi[fi]),
        );
        let mg = std::mem::take(&mut feat_multi_gene[fi]);
        if !mg.is_empty() {
            recorder.multi_gene.lock().unwrap().extend(mg);
        }
        let nf = std::mem::take(&mut no_feature[fi]);
        if !nf.is_empty() {
            recorder.no_feature.lock().unwrap().extend(nf);
        }
        let nfm = std::mem::take(&mut no_feature_multi[fi]);
        if !nfm.is_empty() {
            recorder.no_feature_multi.lock().unwrap().extend(nfm);
        }
    }
    if !sj_batch.is_empty() {
        solo.sj_records.lock().unwrap().append(sj_batch);
    }
    if !velo_batch.is_empty() {
        let mut store = solo.velocyto_records.lock().unwrap();
        for r in &velo_batch {
            store.push(r);
        }
    }
    Ok(true)
}

/// Align single-end reads
#[allow(clippy::too_many_arguments)]
fn align_reads_single_end<W: AlignmentWriter + ?Sized>(
    params: &Parameters,
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    writer: &mut W,
    stats: &std::sync::Arc<crate::stats::AlignmentStats>,
    sj_stats: &std::sync::Arc<crate::junction::SpliceJunctionStats>,
    quant_ctx: Option<&std::sync::Arc<crate::quant::QuantContext>>,
    tr_idx: Option<&std::sync::Arc<crate::quant::transcriptome::TranscriptomeIndex>>,
    tr_writer: Option<&mut crate::io::bam::BamWriter>,
    unmapped_writer: Option<&mut crate::io::fastq::UnmappedFastqWriter>,
) -> anyhow::Result<()> {
    use crate::align::read_align::align_read;
    use crate::io::fastq::{FastqReader, clip_read};
    use crate::io::sam::{BufferedSamRecords, SamWriter};
    use crate::params::OutFilterType;
    use rayon::prelude::*;
    use std::sync::Arc;

    let quant = quant_ctx.map(Arc::clone);
    let tr = tr_idx.map(Arc::clone);

    let read_files = params.mate_files(0);
    info!("Reading single-end from {}", join_paths(read_files));

    let mut reader = FastqReader::open_files(read_files, params.read_files_command.as_deref())?
        .with_params(params);

    let chimeric_writer = open_chimeric_writer(params)?;

    let stats = Arc::clone(stats);
    let sj_stats = Arc::clone(sj_stats);
    let max_reads = read_limit(params);

    let batch_size = batch_size_for::<AlignmentBatchResults>();
    let rules = OutputRules::new(params);
    let max_multimaps = rules.max_multimaps;
    let write_unmapped_fastq = params.out_reads_unmapped == params::OutReadsUnmapped::Fastx;
    let by_sjout = params.out_filter_type == OutFilterType::BySJout;

    // The first stage of BySJout sees the junctions of every read (STAR
    // `chunkOutSJ1`); `sj_stats` only gets the reads that are output.
    let sj_stats1 = Arc::new(crate::junction::SpliceJunctionStats::first_stage(params));

    info!("Aligning reads...");
    // Three-stage pipeline: a producer thread decodes the next FASTQ batch, rayon
    // aligns the current batch in parallel, and a dedicated writer thread serializes
    // SAM/BAM output — so gzip inflate, alignment, and record encoding all overlap
    // instead of running one-after-another per batch. Bounded channels (depth 2) give
    // backpressure. Output order is preserved: aligned batches flow through the
    // channel in input order and the writer consumes them in that order.
    let stats_writer = Arc::clone(&stats);
    let index_writer = Arc::clone(index);
    let sj_stats1_writer = Arc::clone(&sj_stats1);
    // Shared, 'static parameters for the per-batch aligner tasks spawned below.
    let params_arc = Arc::new(params.clone());
    let wasp_ctx = load_wasp_context(params, index)?;
    // With TranscriptomeSAM the writer thread sets the pace and finished batches
    // queue behind it: coarser jobs (half as many) let idle workers sleep instead
    // of spinning, at the same wall time.
    let job_shift = u32::from(tr_writer.is_some());

    let process = {
        let index = Arc::clone(index);
        let stats = Arc::clone(&stats);
        let sj_stats = Arc::clone(&sj_stats);
        let quant = quant.as_ref().map(Arc::clone);
        let tr = tr.as_ref().map(Arc::clone);
        let params_arc = Arc::clone(&params_arc);
        let wasp_ctx = Arc::clone(&wasp_ctx);
        let sj_stats1 = Arc::clone(&sj_stats1);
        let process = move |base: u64,
                            batch: &[crate::io::fastq::EncodedRead],
                            stage2: Option<&Stage2>|
              -> BatchOut<AlignmentBatchResults> {
            let params: &Parameters = &params_arc;
            // Adapter-aware clip params (fixed 5'/3' Nbases + 3' adapter Hamming
            // scan); built once per batch, applied per read via clip_mate.
            let clip_params = crate::clip::clip_params_from(params, 0);
            // --clipAdapterType CellRanger4: the 5' TSO clip of every read in
            // one pass, as STAR's `ClipMate::clipChunk` does per read chunk.
            let cr4_tso: Vec<usize> = if params.clip_adapter_type == "CellRanger4" {
                let seqs: Vec<&[u8]> = batch.iter().map(|r| r.sequence.as_slice()).collect();
                crate::solo::tso_clip_lens_cr4_batch(&seqs)
            } else {
                Vec::new()
            };
            let mut out: BatchOut<AlignmentBatchResults> = batch
                .par_iter()
                .with_min_len(par_min_len(batch.len()) << job_shift)
                .enumerate()
                .map(|(read_idx, read)| {
                    // --outSAMreadID Number: replace the output QNAME with the
                    // read's 1-based input index (deterministic — from the FASTQ
                    // order via `base`, not parallel execution order). The seed
                    // name passed to align_read is left as the real read name.
                    let read_no = stage2.map_or(base + read_idx as u64, |s| s.read_idx[read_idx]);
                    let out_read_name = output_read_name(params, read_no, &read.name);
                    #[allow(clippy::needless_borrow)]
                    let index = &index;
                    #[allow(clippy::needless_borrow)]
                    let stats = &stats;
                    #[allow(clippy::needless_borrow)]
                    let sj_stats = &sj_stats;
                    let quant = quant.as_ref();

                    // Apply clipping: fixed Nbases + 3' adapter (clip_mate), or
                    // CellRanger4's TSO and poly-A (clip_mate_cr4), then trim.
                    let (clip5p, clip3p) = match cr4_tso.get(read_idx) {
                        Some(&tso) => crate::clip::clip_mate_cr4(&read.sequence, &clip_params, tso),
                        None => crate::clip::clip_mate(&read.sequence, &clip_params),
                    };
                    let (clipped_seq, clipped_qual) =
                        clip_read(&read.sequence, &read.quality, clip5p, clip3p);

                    let mut buffer = BufferedSamRecords::new(params.out_sam_attributes);
                    let mut chimeric_alns = Vec::new();
                    let tr_local = tr.as_ref();

                    // Record read bases for Log.final.out
                    if stage2.is_none() {
                        stats.record_read_bases(clipped_seq.len() as u64);
                    }

                    // Skip if read is too short after clipping
                    if clipped_seq.is_empty() {
                        stats.record_alignment(0, max_multimaps);
                        stats.record_unmapped_reason(crate::stats::UnmappedReason::Other);
                        if let Some(q) = quant {
                            q.count_se_read(&[], 0);
                        }
                        if rules.output_unmapped {
                            // Unmapped reads keep the full original read (STAR: clipped
                            // bases are never removed from an unmapped record's SEQ).
                            let record = SamWriter::build_unmapped_record(
                                &out_read_name,
                                &read.sequence,
                                &read.quality,
                                params,
                                crate::stats::UnmappedReason::Other,
                                crate::stats::BestTr::default(),
                            )?;
                            buffer.push(record);
                        }
                        let unmapped_m1 = if write_unmapped_fastq {
                            vec![(
                                crate::io::fastq::unmapped_name(
                                    &out_read_name,
                                    0,
                                    read.filter_flag,
                                    "",
                                ),
                                read.letters(),
                                read.quality.clone(),
                            )]
                        } else {
                            Vec::new()
                        };
                        return Ok(AlignmentBatchResults {
                            sam_records: buffer,
                            chimeric_alns,
                            held: None,
                            transcriptome_records: TrRecords::default(),
                            unmapped_mate1: unmapped_m1,
                            unmapped_mate2: Vec::new(),
                            signal_contrib: Vec::new(),
                            signal_n_tr: 0,
                        });
                    }

                    // Align read (CPU-intensive, pure function)
                    let (transcripts, chimeric_results, n_for_mapq, unmapped_reason, best_tr) =
                        match stage2 {
                            Some(s) => crate::align::stitch::with_bysj_novel_filter(
                                Arc::clone(&s.novel),
                                || align_read(&clipped_seq, &read.name, index, params),
                            ),
                            None => align_read(&clipped_seq, &read.name, index, params),
                        }?;

                    // Collect chimeric alignments if enabled
                    if params.chim_segment_min > 0 && stage2.is_none() {
                        chimeric_alns.extend(chimeric_results);
                        if !chimeric_alns.is_empty() {
                            stats.record_chimeric();
                        }
                    }

                    // --chimOutType WithinBAM: STAR writes the chimera in place of
                    // the read's alignments and returns before outputAlignments
                    // (`ReadAlign_oneRead.cpp:99`), so the read gets none of the
                    // mapped-read accounting: no mapped stats, junctions, counts,
                    // transcriptome or unmapped output. Unmapped reasons were
                    // already counted by mappedFilter, which runs first.
                    if params.chim_out_within_bam() && !chimeric_alns.is_empty() {
                        if transcripts.is_empty() {
                            stats.record_alignment(n_for_mapq, max_multimaps);
                            if let Some(reason) = unmapped_reason {
                                stats.record_unmapped_reason(reason);
                            }
                        } else {
                            stats.record_input_read();
                        }
                        let input = crate::chimeric::ChimReadInput {
                            name: &out_read_name,
                            seq: [&read.sequence, &[]],
                            qual: [&read.quality, &[]],
                            clip: [[clip5p, clip3p], [0, 0]],
                        };
                        for record in crate::chimeric::build_chimeric_bam_records(
                            &chimeric_alns,
                            &input,
                            &index.genome,
                            params,
                        )? {
                            buffer.push(record);
                        }
                        return Ok(AlignmentBatchResults {
                            sam_records: buffer,
                            chimeric_alns,
                            held: None,
                            transcriptome_records: TrRecords::default(),
                            unmapped_mate1: Vec::new(),
                            unmapped_mate2: Vec::new(),
                            signal_contrib: Vec::new(),
                            signal_n_tr: 0,
                        });
                    }

                    // BySJout, first stage: the junctions of every read count
                    // towards the novel junction list, and a read with an
                    // unannotated junction is held (STAR `outFilterBySJout`).
                    let is_unique = transcripts.len() == 1;
                    if by_sjout && stage2.is_none() {
                        record_read_junctions(&transcripts, index, &sj_stats1, is_unique);
                        if transcripts
                            .iter()
                            .any(|t| has_unannotated_junction(t, index))
                        {
                            return Ok(AlignmentBatchResults {
                                sam_records: buffer,
                                chimeric_alns,
                                held: Some(HeldRead::Se(read_no, read.clone())),
                                transcriptome_records: TrRecords::default(),
                                unmapped_mate1: Vec::new(),
                                unmapped_mate2: Vec::new(),
                                signal_contrib: Vec::new(),
                                signal_n_tr: 0,
                            });
                        }
                    }

                    // Record stats (atomic, lock-free)
                    record_single_stats(
                        stats,
                        &transcripts,
                        n_for_mapq,
                        unmapped_reason,
                        max_multimaps,
                    );

                    // Gene-level quantification (lock-free atomic counts)
                    if let Some(q) = quant {
                        q.count_se_read(&transcripts, n_for_mapq);
                    }

                    // Record junction statistics (per-read dedup, fix A)
                    record_read_junctions(&transcripts, index, sj_stats, is_unique);

                    // --outWigType bedGraph: this read's coverage contribution is
                    // its reported alignments (same set written to SAM: mapped and
                    // within the multimap limit). signal_n_tr is the shared NH.
                    let signal_n_tr = transcripts.len();
                    let signal_contrib: Vec<(crate::align::transcript::Transcript, bool)> =
                        if params.out_wig_bedgraph()
                            && !transcripts.is_empty()
                            && transcripts.len() <= max_multimaps
                        {
                            transcripts.iter().cloned().map(|t| (t, false)).collect()
                        } else {
                            Vec::new()
                        };

                    // Build SAM records (no I/O, just construction).
                    let is_unmapped_se = transcripts.is_empty();
                    rules.build_records(
                        &mut buffer,
                        is_unmapped_se,
                        transcripts.len() <= max_multimaps,
                        |buffer| {
                            // Full original read for unmapped (STAR convention).
                            buffer.push(SamWriter::build_unmapped_record(
                                &out_read_name,
                                &read.sequence,
                                &read.quality,
                                params,
                                unmapped_reason.unwrap_or(crate::stats::UnmappedReason::Other),
                                best_tr,
                            )?);
                            Ok(())
                        },
                        |buffer| {
                            let mut records = SamWriter::build_alignment_records(
                                &out_read_name,
                                &read.sequence,
                                &read.quality,
                                clip5p,
                                clip3p,
                                &transcripts,
                                &index.genome,
                                params,
                                n_for_mapq,
                            )?;
                            // WASP allele-specific filtering: stamp vW/vA/vG by
                            // re-mapping the allele-swapped read (STAR waspMap).
                            if let Some(ctx) = &*wasp_ctx {
                                crate::wasp::annotate_records_se(
                                    &mut records,
                                    &transcripts,
                                    &clipped_seq,
                                    &read.name,
                                    index,
                                    ctx,
                                    params.out_sam_attributes,
                                )?;
                            }
                            // --outSAMsplicingStatus Yes: splicing status tag.
                            if let Some(tx) = quant.as_ref().and_then(|q| q.splice_tag.as_ref()) {
                                crate::quant::splice_status::tag_records_se(
                                    &mut records,
                                    &transcripts,
                                    tx,
                                );
                            }
                            for record in records {
                                buffer.push(record);
                            }
                            Ok(())
                        },
                    )?;

                    // Transcriptome SAM projection for --quantMode TranscriptomeSAM.
                    let transcriptome_records: TrRecords = if let Some(tidx) = tr_local {
                        build_transcriptome_records_se(
                            &transcripts,
                            &out_read_name,
                            &clipped_seq,
                            &clipped_qual,
                            &index.genome,
                            tidx,
                            params,
                            !is_unmapped_se && transcripts.len() <= max_multimaps,
                        )?
                    } else {
                        TrRecords::default()
                    };
                    let unmapped_m1 = if write_unmapped_fastq && is_unmapped_se {
                        vec![(
                            crate::io::fastq::unmapped_name(
                                &out_read_name,
                                0,
                                read.filter_flag,
                                "",
                            ),
                            read.letters(),
                            read.quality.clone(),
                        )]
                    } else {
                        Vec::new()
                    };

                    Ok(AlignmentBatchResults {
                        sam_records: buffer,
                        chimeric_alns,
                        held: None,
                        transcriptome_records,
                        unmapped_mate1: unmapped_m1,
                        unmapped_mate2: Vec::new(),
                        signal_contrib,
                        signal_n_tr,
                    })
                })
                .collect();
            restore_letters_batch(&mut out, |i| (batch[i].raw_letters.as_deref(), None));
            apply_qc_fail_batch(
                params,
                &mut out,
                |i| batch[i].filter_flag,
                AlignmentBatchResults::apply_qc_fail,
            );
            apply_rg_per_file_batch(
                params,
                &mut out,
                |i| batch[i].file_index,
                AlignmentBatchResults::apply_rg,
            );
            out
        };
        Arc::new(process)
    };
    std::thread::scope(|scope| -> anyhow::Result<()> {
        #[allow(clippy::type_complexity)]
        let (res_tx, res_rx) =
            std::sync::mpsc::sync_channel::<Vec<Result<AlignmentBatchResults, error::Error>>>(2);

        // Stage 1: decode.
        let read_rx = spawn_decoder(scope, move || reader.read_batch(batch_size));

        // Stage 3: writer. Owns every output-side handle for its whole lifetime so
        // the main thread never touches the writers.
        let process_writer = Arc::clone(&process);
        let writer_handle = scope.spawn(move || -> anyhow::Result<()> {
            run_writer_stage(
                params,
                &index_writer,
                &stats_writer,
                &sj_stats1_writer,
                batch_size,
                1,
                ReadWriters {
                    writer,
                    tr_writer,
                    unmapped: [unmapped_writer, None],
                    chimeric: chimeric_writer,
                },
                res_rx,
                &*process_writer,
                |h| match h {
                    HeldRead::Se(i, r) => (i, r),
                    HeldRead::Pe(..) => unreachable!("single-end run holds single reads"),
                },
            )
        });

        // Stage 2: align each decoded batch on the rayon pool via run_batch_pipeline,
        // forwarding finished batches to the writer thread in input order.
        let align_result = {
            let process = Arc::clone(&process);
            let align = move |base: u64, batch: Vec<crate::io::fastq::EncodedRead>| {
                process(base, &batch, None)
            };
            run_batch_pipeline(
                read_rx,
                max_reads,
                PIPELINE_DEPTH,
                |n: u64| {
                    if n % 100_000 < batch_size as u64 {
                        info!("Processed {n} reads...");
                    }
                },
                align,
                |done| Ok(res_tx.send(done).is_ok()),
            )
        };
        // Disconnect the writer channel so the writer thread can finish and join.
        drop(res_tx);
        let writer_result = writer_handle
            .join()
            .map_err(|_| anyhow::anyhow!("SE writer thread panicked"))?;
        align_result?;
        writer_result?;
        Ok(())
    })?;

    Ok(())
}

/// Align a STARsolo single-cell run: the cDNA read (file 0) is aligned exactly
/// like the SE path, while the barcode read (file 1) is read in lockstep and
/// quantified per cell. Mapped cDNA alignments are written to the SAM/BAM output
/// just like a normal SE run; the per-cell (CB, UMI, gene) records are collected
/// into `solo_ctx.recorder` for the matrix output that follows in Phase 14.4.
///
/// Solo runs are single-pass and (for now) do not support BySJout / chimeric /
/// transcriptome-SAM side outputs — those are not part of the STARsolo MVP.
fn align_reads_solo<W: AlignmentWriter + ?Sized>(
    params: &Parameters,
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    writer: &mut W,
    stats: &std::sync::Arc<crate::stats::AlignmentStats>,
    sj_stats: &std::sync::Arc<crate::junction::SpliceJunctionStats>,
    solo_ctx: &std::sync::Arc<crate::solo::SoloContext>,
) -> anyhow::Result<()> {
    use crate::align::read_align::align_read_seeded;
    use crate::io::fastq::clip_read;
    use crate::io::sam::{BufferedSamRecords, SamWriter};
    use rayon::prelude::*;
    use std::sync::Arc;

    info!(
        "STARsolo: cDNA reads from {}, barcode reads from {}",
        join_paths(params.mate_files(0)),
        join_paths(params.mate_files(1))
    );
    let mut reader = crate::solo::open_reader(params)?;

    let stats = Arc::clone(stats);
    let sj_stats = Arc::clone(sj_stats);
    let solo = Arc::clone(solo_ctx);

    let max_reads = read_limit(params);
    let batch_size = batch_size_for::<SoloReadProduct>();
    let clip5p = params.clip5p(0);
    let clip3p = params.clip3p(0);
    let cr4_clip = params.clip_adapter_type == "CellRanger4";
    let cr4_params = crate::clip::clip_params_from(params, 0);
    let rules = OutputRules::new(params);
    let max_multimaps = rules.max_multimaps;
    let solo_rules = SoloRules::new(params, solo_ctx);
    // Shared, 'static parameters for the per-batch aligner tasks spawned below.
    let params_arc = Arc::new(params.clone());

    info!("STARsolo: aligning cDNA reads and quantifying barcodes...");
    // Decode the next batch on a background thread while the current batch is
    // aligning — overlaps the single-threaded gzip inflate (the per-batch serial
    // section that otherwise stalls every rayon worker) with the parallel work.
    // A bounded channel (depth 2) supplies backpressure so the reader stays at
    // most one batch ahead.
    std::thread::scope(|scope| -> anyhow::Result<()> {
        let rx = spawn_decoder(scope, move || reader.read_batch(batch_size));

        // Run the consumer in an IIFE so that on ANY exit path (EOF, a
        // `--readMapNumber` early break, or a `?` error) we still reach the
        // `drop(rx)` below. Disconnecting the receiver wakes a producer that is
        // blocked on the full bounded channel (its `send` returns Err, so it
        // breaks) — otherwise an early exit would deadlock joining the scope.
        // The in-order consumer (SAM write + recorder accumulation) runs on this
        // dispatcher thread — which owns `writer` — so SAM output and matrix order
        // are identical to the serial version.
        {
            let consume = |products: BatchOut<SoloReadProduct>| {
                consume_solo_products(&solo, writer, products)
            };
            // Cloned into a fresh nested scope so the outer `solo` stays available to
            // `consume` above; the align body clones from `&Arc` (fn-param style).
            let align = {
                let index = Arc::clone(index);
                let stats = Arc::clone(&stats);
                let sj_stats = Arc::clone(&sj_stats);
                let solo = Arc::clone(&solo);
                let params_arc = Arc::clone(&params_arc);
                move |base: u64, batch: Vec<crate::solo::SoloRead>| -> BatchOut<SoloReadProduct> {
                    let params: &Parameters = &params_arc;
                    let index = &index;
                    // CellRanger4 5' TSO clip: resolved for the whole batch in one
                    // SIMD pass (hyalite `Database::scan_all`), mirroring STAR's
                    // `ClipMate::clipChunk`, which aligns the adapter against a
                    // chunk of reads in a single Opal call. Bit-identical to the
                    // per-read path, ~7x faster on AVX2.
                    let cr4_tso: Vec<usize> = if cr4_clip {
                        let seqs: Vec<&[u8]> =
                            batch.iter().map(|s| s.cdna.sequence.as_slice()).collect();
                        crate::solo::tso_clip_lens_cr4_batch(&seqs)
                    } else {
                        Vec::new()
                    };
                    // Seed SOLO_SEED_READS consecutive reads together, so their seed
                    // chains interleave and more genome loads are in flight per yield
                    // round; jobs keep their size in reads (min_len scaled down).
                    let mut out: BatchOut<SoloReadProduct> = batch
                        .par_chunks(SOLO_SEED_READS)
                        .with_min_len(par_min_len(batch.len()).div_ceil(SOLO_SEED_READS))
                        .enumerate()
                        .flat_map_iter(|(chunk_idx, chunk)| {
                            let base_idx = chunk_idx * SOLO_SEED_READS;
                            // Clip amounts against the original read; the clipped bases
                            // are soft-clipped in the output (STARsolo convention).
                            // CellRanger4 follows STAR's `ClipMate::clip` order: fixed
                            // 5' bases, TSO, then fixed 3' bases and the poly-A tail.
                            let clips: Vec<_> = chunk
                                .iter()
                                .enumerate()
                                .map(|(j, sread)| {
                                    let read = &sread.cdna;
                                    let (total_clip5p, total_clip3p) = if cr4_clip {
                                        crate::clip::clip_mate_cr4(
                                            &read.sequence,
                                            &cr4_params,
                                            cr4_tso[base_idx + j],
                                        )
                                    } else {
                                        (clip5p, clip3p)
                                    };
                                    let (clipped_seq, clipped_qual) = clip_read(
                                        &read.sequence,
                                        &read.quality,
                                        total_clip5p,
                                        total_clip3p,
                                    );
                                    (total_clip5p, total_clip3p, clipped_seq, clipped_qual)
                                })
                                .collect();
                            // Each read is its own fragment, seeded exactly as `align_read` would.
                            let frags: Vec<(&[u8], usize, &str, usize)> = chunk
                                .iter()
                                .zip(&clips)
                                .map(|(sread, c)| {
                                    let name = sread.cdna.name.as_str();
                                    let debug = !params.read_name_filter.is_empty()
                                        && name == params.read_name_filter;
                                    (c.2.as_slice(), 0, if debug { name } else { "" }, c.2.len())
                                })
                                .collect();
                            let seeds = crate::align::seed::Seed::find_seeds_frags(
                                &frags,
                                index,
                                params.seed_map_min,
                                params,
                            );
                            chunk
                                .iter()
                                .zip(clips)
                                .zip(seeds)
                                .enumerate()
                                .map(
                                    |(
                                        j,
                                        (
                                            (
                                                sread,
                                                (
                                                    total_clip5p,
                                                    total_clip3p,
                                                    clipped_seq,
                                                    clipped_qual,
                                                ),
                                            ),
                                            seeds,
                                        ),
                                    )| {
                                        let read_idx = base_idx + j;
                                        let stats = &stats;
                                        let sj_stats = &sj_stats;
                                        let solo = &solo;

                                        let read = &sread.cdna;
                                        // --outSAMreadID Number: numeric output QNAME (1-based input order).
                                        let out_read_name = output_read_name(
                                            params,
                                            base + read_idx as u64,
                                            &read.name,
                                        );
                                        let mut buffer =
                                            BufferedSamRecords::new(params.out_sam_attributes);
                                        stats.record_read_bases(clipped_seq.len() as u64);
                                        solo.record_qualities(sread.barcode_q30, &[&clipped_qual]);

                                        if clipped_seq.is_empty() {
                                            stats.record_alignment(0, max_multimaps);
                                            stats.record_unmapped_reason(
                                                crate::stats::UnmappedReason::Other,
                                            );
                                            // No alignment → barcode still counts toward stats (unmapped → no gene).
                                            let outcome = solo.process_read(
                                                &[],
                                                0,
                                                sread.barcode.as_ref().map_err(|m| *m),
                                                &[],
                                            );
                                            return Ok(SoloReadProduct::new(buffer, outcome));
                                        }

                                        let (
                                            transcripts,
                                            _chimeric,
                                            n_for_mapq,
                                            unmapped_reason,
                                            best_tr,
                                        ) = align_read_seeded(
                                            &clipped_seq,
                                            &read.name,
                                            index,
                                            params,
                                            seeds?,
                                        )?;

                                        record_single_stats(
                                            stats,
                                            &transcripts,
                                            n_for_mapq,
                                            unmapped_reason,
                                            max_multimaps,
                                        );

                                        let is_unique = transcripts.len() == 1;
                                        record_read_junctions(
                                            &transcripts,
                                            index,
                                            sj_stats,
                                            is_unique,
                                        );

                                        // SJ feature: the junctions crossed by a uniquely-mapped read
                                        // (absolute intron coords), mapped to SJ.out.tab rows at output.
                                        let junctions: Vec<(u64, u64)> = if solo.sj_enabled
                                            && is_unique
                                            && transcripts[0].n_junction > 0
                                        {
                                            extract_junction_keys(&transcripts[0], index)
                                                .into_iter()
                                                .map(|k| (k.intron_start, k.intron_end))
                                                .collect()
                                        } else {
                                            Vec::new()
                                        };

                                        // Solo quantification (CB match + UMI check + gene
                                        // assignment).
                                        let (mut outcome, cb_corrected) = if solo_rules.tag_out_only
                                        {
                                            solo_tag_out(solo, &sread.barcode)
                                        } else {
                                            (
                                                solo.process_read(
                                                    &transcripts,
                                                    transcripts.len(),
                                                    sread.barcode.as_ref().map_err(|m| *m),
                                                    &junctions,
                                                ),
                                                None,
                                            )
                                        };
                                        // CB/UB: tie this read's count records to its input
                                        // index so collapsing can fill STAR's readInfo.
                                        let read_index = (base + read_idx as u64) as u32;
                                        if solo_rules.track_read_info {
                                            outcome.set_read_index(read_index);
                                        }

                                        // Build SAM records for the cDNA alignment.
                                        rules.build_records(
                                            &mut buffer,
                                            transcripts.is_empty(),
                                            transcripts.len() <= max_multimaps,
                                            |buffer| {
                                                buffer.push(SamWriter::build_unmapped_record(
                                                    &out_read_name,
                                                    &clipped_seq,
                                                    &clipped_qual,
                                                    params,
                                                    unmapped_reason.unwrap_or(
                                                        crate::stats::UnmappedReason::Other,
                                                    ),
                                                    best_tr,
                                                )?);
                                                Ok(())
                                            },
                                            |buffer| {
                                                // Soft-clip ALL trimmed bases (CR4 TSO/polyA + fixed
                                                // clip5p/clip3p) against the original read, matching
                                                // STARsolo (e.g. 60M30S). Inert at default 10x.
                                                let mut records =
                                                    SamWriter::build_alignment_records(
                                                        &out_read_name,
                                                        &read.sequence,
                                                        &read.quality,
                                                        total_clip5p,
                                                        total_clip3p,
                                                        &transcripts,
                                                        &index.genome,
                                                        params,
                                                        n_for_mapq,
                                                    )?;
                                                if solo_rules.tags.intersects(
                                                    crate::params::SamAttributes::SOLO_GENE_TAGS,
                                                ) {
                                                    add_gene_tags_in_output_order(
                                                        &mut records,
                                                        solo.gene_tag_values(&transcripts),
                                                        |i| transcripts[i].output_rank,
                                                        1,
                                                        solo_rules.tags,
                                                    );
                                                }
                                                for record in records {
                                                    buffer.push(record);
                                                }
                                                Ok(())
                                            },
                                        )?;

                                        add_solo_read_tags(
                                            &mut buffer,
                                            params,
                                            &solo_rules,
                                            sread.barcode.as_ref().ok(),
                                            sread.barcode_read.as_ref(),
                                            outcome.barcode.take(),
                                            cb_corrected,
                                            read_index,
                                        );

                                        Ok(SoloReadProduct::new(buffer, outcome))
                                    },
                                )
                                .collect::<Vec<_>>()
                        })
                        .collect();
                    for (i, res) in out.iter_mut().enumerate() {
                        if let Ok(o) = res {
                            crate::io::sam::restore_read_letters(
                                &mut o.sam_records.records,
                                batch[i].cdna.raw_letters.as_deref(),
                                None,
                            );
                        }
                    }
                    apply_qc_fail_batch(
                        params,
                        &mut out,
                        |i| batch[i].cdna.filter_flag,
                        |o: &mut SoloReadProduct, f, p| {
                            apply_qc_fail(&mut o.sam_records.records, f, p, true);
                        },
                    );
                    apply_rg_per_file_batch(
                        params,
                        &mut out,
                        |i| batch[i].cdna.file_index,
                        |o: &mut SoloReadProduct, rg_ids, fi| {
                            apply_rg_per_file(&mut o.sam_records.records, rg_ids, fi);
                        },
                    );
                    out
                }
            };
            run_batch_pipeline(
                rx,
                max_reads,
                PIPELINE_DEPTH,
                |n: u64| {
                    if n % 100_000 < batch_size as u64 {
                        info!("STARsolo: processed {n} reads...");
                    }
                },
                align,
                consume,
            )
        }
    })?;

    Ok(())
}

/// Align a 5' paired-end STARsolo run (`--soloBarcodeMate 1`): the cell barcode +
/// UMI are read from mate 1, and both mates (mate 1's cDNA after the clipped
/// barcode region + mate 2) are aligned as a pair, then quantified per cell.
/// Mirrors [`align_reads_solo`] (same cross-batch pipeline) but drives the paired
/// aligner and `SoloContext::process_read_pe`.
fn align_reads_solo_pe<W: AlignmentWriter + ?Sized>(
    params: &Parameters,
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    writer: &mut W,
    stats: &std::sync::Arc<crate::stats::AlignmentStats>,
    sj_stats: &std::sync::Arc<crate::junction::SpliceJunctionStats>,
    solo_ctx: &std::sync::Arc<crate::solo::SoloContext>,
) -> anyhow::Result<()> {
    use crate::align::read_align::align_paired_read;
    use crate::io::fastq::clip_read;
    use crate::io::sam::{BufferedSamRecords, SamWriter};
    use rayon::prelude::*;
    use std::sync::Arc;

    let (m1_file, m2_file) = params.solo_cdna_mate_files().ok_or_else(|| {
        anyhow::anyhow!("solo: --soloBarcodeMate 1 requires two --readFilesIn cDNA mate files")
    })?;
    info!(
        "STARsolo (5' paired-end): mate 1 (barcode + cDNA) from {}, mate 2 (cDNA) from {}",
        join_paths(m1_file),
        join_paths(m2_file)
    );
    let mut reader = crate::solo::open_paired_reader(params)?;

    let stats = Arc::clone(stats);
    let sj_stats = Arc::clone(sj_stats);
    let solo = Arc::clone(solo_ctx);

    let max_reads = read_limit(params);
    let batch_size = batch_size_for::<SoloReadProduct>();
    // Per-mate clip: mate 1 (--clip5pNbases[0], e.g. 39 to strip the 5' barcode
    // region) and mate 2 ([1], e.g. 0). CellRanger4 adapter clipping is not used
    // by the cellgeni 5' path (it uses clip5pNbases instead), so it is not applied.
    let (clip5p_m1, clip3p_m1) = (params.clip5p(0), params.clip3p(0));
    let (clip5p_m2, clip3p_m2) = (params.clip5p(1), params.clip3p(1));
    let rules = OutputRules::new(params);
    let max_multimaps = rules.max_multimaps;
    let solo_rules = SoloRules::new(params, solo_ctx);
    let keep_barcode_read = params.solo_keeps_barcode_read();
    let params_arc = Arc::new(params.clone());

    info!("STARsolo: aligning 5' paired-end reads and quantifying barcodes...");
    std::thread::scope(|scope| -> anyhow::Result<()> {
        let rx = spawn_decoder(scope, move || reader.read_batch(batch_size));

        {
            let consume = |products: BatchOut<SoloReadProduct>| {
                consume_solo_products(&solo, writer, products)
            };
            let align = {
                let index = Arc::clone(index);
                let stats = Arc::clone(&stats);
                let sj_stats = Arc::clone(&sj_stats);
                let solo = Arc::clone(&solo);
                let params_arc = Arc::clone(&params_arc);
                move |base: u64,
                      batch: Vec<crate::solo::SoloPairedRead>|
                      -> BatchOut<SoloReadProduct> {
                    let params: &Parameters = &params_arc;
                    let index = &index;
                    let mut out: BatchOut<SoloReadProduct> = batch
                        .par_iter()
                        .with_min_len(par_min_len(batch.len()))
                        .enumerate()
                        .map(|(pair_idx, pread)| {
                            let stats = &stats;
                            let sj_stats = &sj_stats;
                            let solo = &solo;
                            // --outSAMreadID Number: numeric output QNAME (1-based input order).
                            let out_read_name =
                                output_read_name(params, base + pair_idx as u64, &pread.mate1.name);

                            let (m1_seq, m1_qual) = clip_read(
                                &pread.mate1.sequence,
                                &pread.mate1.quality,
                                clip5p_m1,
                                clip3p_m1,
                            );
                            let (m2_seq, m2_qual) = clip_read(
                                &pread.mate2.sequence,
                                &pread.mate2.quality,
                                clip5p_m2,
                                clip3p_m2,
                            );
                            let mut buffer = BufferedSamRecords::new(params.out_sam_attributes);
                            stats.record_read_bases((m1_seq.len() + m2_seq.len()) as u64);
                            solo.record_qualities(pread.barcode_q30, &[&m1_qual, &m2_qual]);

                            let (results, _pe_chimeric, n_for_mapq, unmapped_reason, best_tr) =
                                align_paired_read(
                                    &m1_seq,
                                    &m2_seq,
                                    &pread.mate1.name,
                                    index,
                                    params,
                                )?;

                            let pair = PairOutcome::new(&results);
                            record_pair_stats(
                                stats,
                                &results,
                                n_for_mapq,
                                unmapped_reason,
                                max_multimaps,
                            );

                            // Per-read junction dedup (fix A): a junction crossed by
                            // both mates / several loci counts once.
                            record_read_junctions(
                                pair_result_transcripts(&results),
                                index,
                                sj_stats,
                                pair.is_unique,
                            );

                            // SJ feature: junctions crossed by the unique pair (both mates).
                            let junctions: Vec<(u64, u64)> =
                                if solo.sj_enabled && pair.both_mapped.len() == 1 && pair.is_unique
                                {
                                    let aln = pair.both_mapped[0];
                                    let mut js = Vec::new();
                                    for tr in [&aln.mate1_transcript, &aln.mate2_transcript] {
                                        if tr.n_junction > 0 {
                                            js.extend(
                                                extract_junction_keys(tr, index)
                                                    .into_iter()
                                                    .map(|k| (k.intron_start, k.intron_end)),
                                            );
                                        }
                                    }
                                    js
                                } else {
                                    Vec::new()
                                };

                            // Solo quantification: union both mates (strand from mate 1)
                            // for a both-mapped pair; the mapped mate for a single-mate
                            // alignment.
                            let (mut outcome, cb_corrected) = if solo_rules.tag_out_only {
                                solo_tag_out(solo, &pread.barcode)
                            } else if !results.is_empty() {
                                (
                                    solo.process_read_pe(
                                        &results,
                                        pread.barcode.as_ref().map_err(|m| *m),
                                        &junctions,
                                    ),
                                    None,
                                )
                            } else {
                                (
                                    solo.process_read(
                                        &[],
                                        0,
                                        pread.barcode.as_ref().map_err(|m| *m),
                                        &[],
                                    ),
                                    None,
                                )
                            };
                            let read_index = (base + pair_idx as u64) as u32;
                            if solo_rules.track_read_info {
                                outcome.set_read_index(read_index);
                            }

                            // SAM records.
                            rules.build_records(
                                &mut buffer,
                                results.is_empty(),
                                results.len() <= max_multimaps,
                                |buffer| {
                                    for record in SamWriter::build_paired_unmapped_records(
                                        &out_read_name,
                                        &m1_seq,
                                        &m1_qual,
                                        &m2_seq,
                                        &m2_qual,
                                        params,
                                        unmapped_reason
                                            .unwrap_or(crate::stats::UnmappedReason::Other),
                                        best_tr,
                                    )? {
                                        buffer.push(record);
                                    }
                                    Ok(())
                                },
                                |buffer| {
                                    // Soft-clip the fixed per-mate clips against the original
                                    // mate reads (matching SE/PE non-solo). Inert at default 10x.
                                    build_aligned_pair_records(
                                        buffer,
                                        &out_read_name,
                                        [&pread.mate1, &pread.mate2],
                                        [[clip5p_m1, clip3p_m1], [clip5p_m2, clip3p_m2]],
                                        &results,
                                        &pair,
                                        &index.genome,
                                        params,
                                        n_for_mapq,
                                        |records, _| {
                                            // STARsolo gene tags: a pair is one alignment, so
                                            // both mates carry the pair's tags; pairs in output
                                            // order, as `build_paired_records` writes them.
                                            if solo_rules.tags.intersects(
                                                crate::params::SamAttributes::SOLO_GENE_TAGS,
                                            ) {
                                                let alns: Vec<_> = pair
                                                    .both_mapped
                                                    .iter()
                                                    .map(|pa| {
                                                        crate::solo::pair_alignment(
                                                            &pa.mate1_transcript,
                                                            &pa.mate2_transcript,
                                                        )
                                                    })
                                                    .collect();
                                                add_gene_tags_in_output_order(
                                                    records,
                                                    solo.gene_tag_values(&alns),
                                                    |i| pair.both_mapped[i].output_rank,
                                                    2,
                                                    solo_rules.tags,
                                                );
                                            }
                                            Ok(())
                                        },
                                    )
                                },
                            )?;

                            // sS/sQ come from the separate barcode read when there is
                            // one, else from the unclipped mate 1 (`--soloBarcodeMate 1`).
                            add_solo_read_tags(
                                &mut buffer,
                                params,
                                &solo_rules,
                                pread.barcode.as_ref().ok(),
                                pread
                                    .barcode_read
                                    .as_ref()
                                    .or_else(|| keep_barcode_read.then_some(&pread.mate1)),
                                outcome.barcode.take(),
                                cb_corrected,
                                read_index,
                            );

                            Ok(SoloReadProduct::new(buffer, outcome))
                        })
                        .collect();
                    for (i, res) in out.iter_mut().enumerate() {
                        if let Ok(o) = res {
                            crate::io::sam::restore_read_letters(
                                &mut o.sam_records.records,
                                batch[i].mate1.raw_letters.as_deref(),
                                batch[i].mate2.raw_letters.as_deref(),
                            );
                        }
                    }
                    apply_qc_fail_batch(
                        params,
                        &mut out,
                        |i| batch[i].mate1.filter_flag,
                        |o: &mut SoloReadProduct, f, p| {
                            apply_qc_fail(&mut o.sam_records.records, f, p, true);
                        },
                    );
                    apply_rg_per_file_batch(
                        params,
                        &mut out,
                        |i| batch[i].mate1.file_index,
                        |o: &mut SoloReadProduct, rg_ids, fi| {
                            apply_rg_per_file(&mut o.sam_records.records, rg_ids, fi);
                        },
                    );
                    out
                }
            };
            run_batch_pipeline(
                rx,
                max_reads,
                PIPELINE_DEPTH,
                |n: u64| {
                    if n % 100_000 < batch_size as u64 {
                        info!("STARsolo: processed {n} read pairs...");
                    }
                },
                align,
                consume,
            )
        }
    })?;

    Ok(())
}

/// Align paired-end reads
#[allow(clippy::too_many_arguments)]
fn align_reads_paired_end<W: AlignmentWriter + ?Sized>(
    params: &Parameters,
    index: &std::sync::Arc<crate::index::GenomeIndex>,
    writer: &mut W,
    stats: &std::sync::Arc<crate::stats::AlignmentStats>,
    sj_stats: &std::sync::Arc<crate::junction::SpliceJunctionStats>,
    quant_ctx: Option<&std::sync::Arc<crate::quant::QuantContext>>,
    tr_idx: Option<&std::sync::Arc<crate::quant::transcriptome::TranscriptomeIndex>>,
    tr_writer: Option<&mut crate::io::bam::BamWriter>,
    unmapped_writer1: Option<&mut crate::io::fastq::UnmappedFastqWriter>,
    unmapped_writer2: Option<&mut crate::io::fastq::UnmappedFastqWriter>,
) -> anyhow::Result<()> {
    use crate::align::read_align::{align_paired_read_seeded, combined_pe_read, pe_seed_frags};
    use crate::io::fastq::{PairedFastqReader, clip_read};
    use crate::io::sam::{BufferedSamRecords, SamWriter};
    use crate::params::OutFilterType;
    use rayon::prelude::*;
    use std::sync::Arc;

    let quant = quant_ctx.map(Arc::clone);
    let tr = tr_idx.map(Arc::clone);

    info!(
        "Reading paired-end from {} and {}",
        join_paths(params.mate_files(0)),
        join_paths(params.mate_files(1))
    );

    let mut reader = PairedFastqReader::open_files(
        params.mate_files(0),
        params.mate_files(1),
        params.read_files_command.as_deref(),
    )?
    .with_params(params);

    let chimeric_writer = open_chimeric_writer(params)?;

    let stats = Arc::clone(stats);
    let sj_stats = Arc::clone(sj_stats);
    let max_reads = read_limit(params);

    let batch_size = batch_size_for::<AlignmentBatchResults>();
    let rules = OutputRules::new(params);
    let max_multimaps = rules.max_multimaps;
    let write_unmapped_fastq = params.out_reads_unmapped == params::OutReadsUnmapped::Fastx;
    let by_sjout = params.out_filter_type == OutFilterType::BySJout;

    // The first stage of BySJout sees the junctions of every read (STAR
    // `chunkOutSJ1`); `sj_stats` only gets the reads that are output.
    let sj_stats1 = Arc::new(crate::junction::SpliceJunctionStats::first_stage(params));

    info!("Aligning paired-end reads...");
    // Three-stage pipeline: producer decodes the next pair batch, rayon aligns the
    // current batch, and a dedicated writer thread serializes output — overlapping
    // gzip inflate of both mate files, alignment, and record encoding. Bounded
    // channels (depth 2) give backpressure; output order is preserved.
    let stats_writer = Arc::clone(&stats);
    let index_writer = Arc::clone(index);
    let sj_stats1_writer = Arc::clone(&sj_stats1);
    // Shared, 'static parameters for the per-batch aligner tasks spawned below.
    let params_arc = Arc::new(params.clone());
    let wasp_ctx = load_wasp_context(params, index)?;
    // With TranscriptomeSAM the writer thread sets the pace and finished batches
    // queue behind it: coarser jobs (half as many) let idle workers sleep instead
    // of spinning, at the same wall time.
    let job_shift = u32::from(tr_writer.is_some());

    let process = {
        let index = Arc::clone(index);
        let stats = Arc::clone(&stats);
        let sj_stats = Arc::clone(&sj_stats);
        let quant = quant.as_ref().map(Arc::clone);
        let tr = tr.as_ref().map(Arc::clone);
        let params_arc = Arc::clone(&params_arc);
        let wasp_ctx = Arc::clone(&wasp_ctx);
        let sj_stats1 = Arc::clone(&sj_stats1);
        let process = move |base: u64,
                            batch: &[crate::io::fastq::PairedRead],
                            stage2: Option<&Stage2>|
              -> BatchOut<AlignmentBatchResults> {
            let params: &Parameters = &params_arc;
            // Adapter-aware clip params per mate (fixed Nbases are per-mate; the
            // adapter is shared). Applied via clip_mate below.
            let clip_params_m1 = crate::clip::clip_params_from(params, 0);
            let clip_params_m2 = crate::clip::clip_params_from(params, 1);
            let mut out: BatchOut<AlignmentBatchResults> = batch
                .par_chunks(PE_SEED_PAIRS)
                .with_min_len((par_min_len(batch.len()) << job_shift).div_ceil(PE_SEED_PAIRS))
                .enumerate()
                .flat_map_iter(|(chunk_idx, chunk)| {
                    let clipped: Vec<_> = chunk
                        .iter()
                        .map(|paired_read| {
                            // Apply clipping to both mates: each mate's adapter position is
                            // scanned independently (fixed Nbases + 3' adapter Hamming), then trim.
                            let (m1_clip5p, m1_clip3p) = crate::clip::clip_mate(
                                &paired_read.mate1.sequence,
                                &clip_params_m1,
                            );
                            let (m2_clip5p, m2_clip3p) = crate::clip::clip_mate(
                                &paired_read.mate2.sequence,
                                &clip_params_m2,
                            );
                            let (m1_seq, m1_qual) = clip_read(
                                &paired_read.mate1.sequence,
                                &paired_read.mate1.quality,
                                m1_clip5p,
                                m1_clip3p,
                            );
                            let (m2_seq, m2_qual) = clip_read(
                                &paired_read.mate2.sequence,
                                &paired_read.mate2.quality,
                                m2_clip5p,
                                m2_clip3p,
                            );
                            (
                                (m1_clip5p, m1_clip3p, m2_clip5p, m2_clip3p),
                                m1_seq,
                                m1_qual,
                                m2_seq,
                                m2_qual,
                            )
                        })
                        .collect();
                    // Seed the chunk's pairs in one call so their seed chains interleave
                    // (see `align_reads_solo`); each pair's two fragments as
                    // `align_paired_read` seeds them.
                    let combined: Vec<Vec<u8>> = clipped
                        .iter()
                        .map(|c| combined_pe_read(&c.1, &c.3))
                        .collect();
                    let frags: Vec<_> = chunk
                        .iter()
                        .zip(&clipped)
                        .zip(&combined)
                        .flat_map(|((paired_read, c), comb)| {
                            let debug = !params.read_name_filter.is_empty()
                                && paired_read.name == params.read_name_filter;
                            pe_seed_frags(
                                comb,
                                c.1.len(),
                                if debug { &paired_read.name } else { "" },
                            )
                        })
                        .collect();
                    let mut seeds = crate::align::seed::Seed::find_seeds_frags(
                        &frags,
                        &index,
                        params.seed_map_min,
                        params,
                    )
                    .into_iter();
                    let pair_seeds: Vec<_> = chunk
                        .iter()
                        .map(|_| [seeds.next().unwrap(), seeds.next().unwrap()])
                        .collect();
                    chunk
                        .iter()
                        .zip(clipped)
                        .zip(pair_seeds)
                        .enumerate()
                        .map(
                            |(
                                j,
                                (
                                    (
                                        paired_read,
                                        (
                                            (m1_clip5p, m1_clip3p, m2_clip5p, m2_clip3p),
                                            m1_seq,
                                            m1_qual,
                                            m2_seq,
                                            m2_qual,
                                        ),
                                    ),
                                    pair_seeds,
                                ),
                            )| {
                                let pair_idx = chunk_idx * PE_SEED_PAIRS + j;
                                let read_no =
                                    stage2.map_or(base + pair_idx as u64, |s| s.read_idx[pair_idx]);
                                #[allow(clippy::needless_borrow)]
                                let index = &index;
                                #[allow(clippy::needless_borrow)]
                                let stats = &stats;
                                #[allow(clippy::needless_borrow)]
                                let sj_stats = &sj_stats;
                                let quant = quant.as_ref();

                                // --outSAMreadID Number: numeric output QNAME (1-based input order,
                                // deterministic via `base`). Applies to the SAM/transcriptome QNAME
                                // and — for the unmapped-FASTX files — replaces both mate names with
                                // the shared pair index; the align_paired_read seed name is unchanged.
                                let out_read_id_number =
                                    params.out_sam_read_id == crate::params::OutSamReadId::Number;
                                let out_read_name =
                                    output_read_name(params, read_no, &paired_read.name);
                                // STAR's mate 2 record carries mate 1's name and flag, except that a
                                // FASTA mate 2 keeps its own name.
                                let fastx_names = |status: &str| {
                                    let name2 = if !out_read_id_number
                                        && paired_read.mate2.quality.is_empty()
                                    {
                                        &paired_read.mate2.name
                                    } else {
                                        &out_read_name
                                    };
                                    let flag = paired_read.mate1.filter_flag;
                                    (
                                        crate::io::fastq::unmapped_name(
                                            &out_read_name,
                                            0,
                                            flag,
                                            status,
                                        ),
                                        crate::io::fastq::unmapped_name(name2, 1, flag, status),
                                    )
                                };

                                let mut buffer = BufferedSamRecords::new(params.out_sam_attributes);
                                let tr_local = tr.as_ref();

                                // Record read bases for Log.final.out (both mates)
                                if stage2.is_none() {
                                    stats.record_read_bases(
                                        m1_seq.len() as u64 + m2_seq.len() as u64,
                                    );
                                }

                                // Skip if either mate is too short after clipping
                                if m1_seq.is_empty() || m2_seq.is_empty() {
                                    stats.record_alignment(0, max_multimaps);
                                    stats.record_unmapped_reason(
                                        crate::stats::UnmappedReason::Other,
                                    );
                                    if let Some(q) = quant {
                                        q.count_pe_read(&[], 0);
                                    }
                                    if rules.output_unmapped {
                                        // Full original mates for unmapped pairs (STAR convention).
                                        let records = SamWriter::build_paired_unmapped_records(
                                            &out_read_name,
                                            &paired_read.mate1.sequence,
                                            &paired_read.mate1.quality,
                                            &paired_read.mate2.sequence,
                                            &paired_read.mate2.quality,
                                            params,
                                            crate::stats::UnmappedReason::Other,
                                            crate::stats::BestTr::default(),
                                        )?;
                                        for record in records {
                                            buffer.push(record);
                                        }
                                    }
                                    let (um1, um2) = if write_unmapped_fastq {
                                        let (fastx_name1, fastx_name2) = fastx_names(" 00");
                                        (
                                            vec![(
                                                fastx_name1,
                                                paired_read.mate1.letters(),
                                                paired_read.mate1.quality.clone(),
                                            )],
                                            vec![(
                                                fastx_name2,
                                                paired_read.mate2.letters(),
                                                paired_read.mate2.quality.clone(),
                                            )],
                                        )
                                    } else {
                                        (Vec::new(), Vec::new())
                                    };
                                    return Ok(AlignmentBatchResults {
                                        sam_records: buffer,
                                        chimeric_alns: Vec::new(),
                                        held: None,
                                        transcriptome_records: TrRecords::default(),
                                        unmapped_mate1: um1,
                                        unmapped_mate2: um2,
                                        signal_contrib: Vec::new(),
                                        signal_n_tr: 0,
                                    });
                                }

                                // Align paired read (CPU-intensive)
                                let (results, pe_chimeric, n_for_mapq, unmapped_reason, best_tr) =
                                    match stage2 {
                                        Some(s) => crate::align::stitch::with_bysj_novel_filter(
                                            Arc::clone(&s.novel),
                                            || {
                                                align_paired_read_seeded(
                                                    &m1_seq,
                                                    &m2_seq,
                                                    &paired_read.name,
                                                    index,
                                                    params,
                                                    Some(pair_seeds),
                                                )
                                            },
                                        ),
                                        None => align_paired_read_seeded(
                                            &m1_seq,
                                            &m2_seq,
                                            &paired_read.name,
                                            index,
                                            params,
                                            Some(pair_seeds),
                                        ),
                                    }?;
                                // The chimeric alignments of a held read were output in the
                                // first stage.
                                let pe_chimeric = if stage2.is_some() {
                                    Vec::new()
                                } else {
                                    pe_chimeric
                                };

                                // --chimOutType WithinBAM: the chimera replaces the read's
                                // alignments and STAR returns before outputAlignments
                                // (`ReadAlign_oneRead.cpp:99`); see the single-end path.
                                if params.chim_out_within_bam() && !pe_chimeric.is_empty() {
                                    stats.record_chimeric();
                                    if results.is_empty() {
                                        stats.record_alignment(n_for_mapq, max_multimaps);
                                        stats.record_unmapped_reason(
                                            unmapped_reason
                                                .unwrap_or(crate::stats::UnmappedReason::Other),
                                        );
                                    } else {
                                        stats.record_input_read();
                                    }
                                    let input = crate::chimeric::ChimReadInput {
                                        name: &out_read_name,
                                        seq: [
                                            &paired_read.mate1.sequence,
                                            &paired_read.mate2.sequence,
                                        ],
                                        qual: [
                                            &paired_read.mate1.quality,
                                            &paired_read.mate2.quality,
                                        ],
                                        clip: [[m1_clip5p, m1_clip3p], [m2_clip5p, m2_clip3p]],
                                    };
                                    for record in crate::chimeric::build_chimeric_bam_records(
                                        &pe_chimeric,
                                        &input,
                                        &index.genome,
                                        params,
                                    )? {
                                        buffer.push(record);
                                    }
                                    return Ok(AlignmentBatchResults {
                                        sam_records: buffer,
                                        chimeric_alns: pe_chimeric,
                                        held: None,
                                        transcriptome_records: TrRecords::default(),
                                        unmapped_mate1: Vec::new(),
                                        unmapped_mate2: Vec::new(),
                                        signal_contrib: Vec::new(),
                                        signal_n_tr: 0,
                                    });
                                }

                                // Classify the result for stats and SAM output
                                let pair = PairOutcome::new(&results);

                                // BySJout, first stage: the junctions of every read count
                                // towards the novel junction list, and a read with an
                                // unannotated junction is held (STAR `outFilterBySJout`).
                                if by_sjout && stage2.is_none() {
                                    record_read_junctions(
                                        pair_result_transcripts(&results),
                                        index,
                                        &sj_stats1,
                                        pair.is_unique,
                                    );
                                    if pair_result_transcripts(&results)
                                        .into_iter()
                                        .any(|t| has_unannotated_junction(t, index))
                                    {
                                        return Ok(AlignmentBatchResults {
                                            sam_records: buffer,
                                            chimeric_alns: pe_chimeric,
                                            held: Some(HeldRead::Pe(read_no, paired_read.clone())),
                                            transcriptome_records: TrRecords::default(),
                                            unmapped_mate1: Vec::new(),
                                            unmapped_mate2: Vec::new(),
                                            signal_contrib: Vec::new(),
                                            signal_n_tr: 0,
                                        });
                                    }
                                }

                                record_pair_stats(
                                    stats,
                                    &results,
                                    n_for_mapq,
                                    unmapped_reason,
                                    max_multimaps,
                                );

                                // Chimeric stats
                                if params.chim_segment_min > 0 && !pe_chimeric.is_empty() {
                                    stats.record_chimeric();
                                }

                                // Gene-level quantification (lock-free atomic counts)
                                if let Some(q) = quant {
                                    q.count_pe_read(&pair.both_mapped, results.len());
                                }

                                // Record junction statistics
                                // Per-read junction dedup (fix A): a junction crossed by
                                // both mates / several loci counts once.
                                let read_trs = pair_result_transcripts(&results);
                                record_read_junctions(read_trs, index, sj_stats, pair.is_unique);

                                // --outWigType bedGraph: both-mapped pairs' reported alignments,
                                // both mates per pair (mate1 sense, mate2 flipped). signal_n_tr is
                                // the pair NH; each mate record is counted in the writer thread.
                                let signal_n_tr = results.len();
                                let signal_contrib: Vec<(
                                    crate::align::transcript::Transcript,
                                    bool,
                                )> = if params.out_wig_bedgraph()
                                    && !pair.both_mapped.is_empty()
                                    && pair.both_mapped.len() <= max_multimaps
                                {
                                    pair.both_mapped
                                        .iter()
                                        .flat_map(|pa| {
                                            [
                                                (pa.mate1_transcript.clone(), false),
                                                (pa.mate2_transcript.clone(), true),
                                            ]
                                        })
                                        .collect()
                                } else {
                                    Vec::new()
                                };

                                // Build SAM records.
                                rules.build_records(
                                    &mut buffer,
                                    results.is_empty(),
                                    results.len() <= max_multimaps,
                                    |buffer| {
                                        // Full original mates for unmapped pairs (STAR convention).
                                        for record in SamWriter::build_paired_unmapped_records(
                                            &out_read_name,
                                            &paired_read.mate1.sequence,
                                            &paired_read.mate1.quality,
                                            &paired_read.mate2.sequence,
                                            &paired_read.mate2.quality,
                                            params,
                                            unmapped_reason
                                                .unwrap_or(crate::stats::UnmappedReason::Other),
                                            best_tr,
                                        )? {
                                            buffer.push(record);
                                        }
                                        Ok(())
                                    },
                                    |buffer| {
                                        build_aligned_pair_records(
                                            buffer,
                                            &out_read_name,
                                            [&paired_read.mate1, &paired_read.mate2],
                                            [[m1_clip5p, m1_clip3p], [m2_clip5p, m2_clip3p]],
                                            &results,
                                            &pair,
                                            &index.genome,
                                            params,
                                            n_for_mapq,
                                            |records, paired_alns| {
                                                // WASP allele-specific filtering: stamp vW/vA/vG by
                                                // re-mapping the allele-swapped pair (STAR waspMap).
                                                if let Some(ctx) = &*wasp_ctx {
                                                    crate::wasp::annotate_records_pe(
                                                        records,
                                                        paired_alns,
                                                        &m1_seq,
                                                        &m2_seq,
                                                        &paired_read.name,
                                                        index,
                                                        ctx,
                                                        params.out_sam_attributes,
                                                    )?;
                                                }
                                                // --outSAMsplicingStatus Yes: splicing status tag.
                                                if let Some(tx) = quant
                                                    .as_ref()
                                                    .and_then(|q| q.splice_tag.as_ref())
                                                {
                                                    crate::quant::splice_status::tag_records_pe(
                                                        records,
                                                        paired_alns,
                                                        tx,
                                                    );
                                                }
                                                Ok(())
                                            },
                                        )
                                    },
                                )?;

                                // Transcriptome SAM projection (both-mapped pairs only)
                                let transcriptome_records: TrRecords = if let Some(tidx) = tr_local
                                {
                                    build_transcriptome_records_pe(
                                        pair.both_mapped.iter().copied(),
                                        &out_read_name,
                                        &m1_seq,
                                        &m1_qual,
                                        &m2_seq,
                                        &m2_qual,
                                        &index.genome,
                                        tidx,
                                        params,
                                        !results.is_empty() && results.len() <= max_multimaps,
                                    )?
                                } else {
                                    TrRecords::default()
                                };
                                // Collect unmapped mates for --outReadsUnmapped Fastx.
                                // Write both mates if: pair is fully unmapped OR the primary has one mate.
                                // STAR writes both mates of half-mapped pairs to the unmapped files.
                                let (unmapped_mate1, unmapped_mate2) = if write_unmapped_fastq {
                                    let pair_unmapped = !matches!(
                            results.first(),
                            Some(crate::align::read_align::PairedAlignmentResult::BothMapped(
                                _
                            ))
                        );
                                    if pair_unmapped {
                                        use crate::align::read_align::PairedAlignmentResult;
                                        let status = match results.first() {
                                            Some(PairedAlignmentResult::HalfMapped {
                                                mate1_is_mapped: true,
                                                ..
                                            }) => " 10",
                                            Some(PairedAlignmentResult::HalfMapped { .. }) => " 01",
                                            _ => " 00",
                                        };
                                        let (fastx_name1, fastx_name2) = fastx_names(status);
                                        (
                                            vec![(
                                                fastx_name1,
                                                paired_read.mate1.letters(),
                                                paired_read.mate1.quality.clone(),
                                            )],
                                            vec![(
                                                fastx_name2,
                                                paired_read.mate2.letters(),
                                                paired_read.mate2.quality.clone(),
                                            )],
                                        )
                                    } else {
                                        (Vec::new(), Vec::new())
                                    }
                                } else {
                                    (Vec::new(), Vec::new())
                                };

                                Ok(AlignmentBatchResults {
                                    sam_records: buffer,
                                    chimeric_alns: pe_chimeric,
                                    held: None,
                                    transcriptome_records,
                                    unmapped_mate1,
                                    unmapped_mate2,
                                    signal_contrib,
                                    signal_n_tr,
                                })
                            },
                        )
                        .collect::<Vec<_>>()
                })
                .collect();
            restore_letters_batch(&mut out, |i| {
                (
                    batch[i].mate1.raw_letters.as_deref(),
                    batch[i].mate2.raw_letters.as_deref(),
                )
            });
            apply_qc_fail_batch(
                params,
                &mut out,
                |i| batch[i].mate1.filter_flag,
                AlignmentBatchResults::apply_qc_fail,
            );
            apply_rg_per_file_batch(
                params,
                &mut out,
                |i| batch[i].mate1.file_index,
                AlignmentBatchResults::apply_rg,
            );
            out
        };
        Arc::new(process)
    };
    std::thread::scope(|scope| -> anyhow::Result<()> {
        #[allow(clippy::type_complexity)]
        let (res_tx, res_rx) =
            std::sync::mpsc::sync_channel::<Vec<Result<AlignmentBatchResults, error::Error>>>(2);

        // Stage 1: decode.
        let read_rx = spawn_decoder(scope, move || reader.read_paired_batch(batch_size));

        // Stage 3: writer. Owns every output-side handle for its whole lifetime.
        let process_writer = Arc::clone(&process);
        let writer_handle = scope.spawn(move || -> anyhow::Result<()> {
            run_writer_stage(
                params,
                &index_writer,
                &stats_writer,
                &sj_stats1_writer,
                batch_size,
                2,
                ReadWriters {
                    writer,
                    tr_writer,
                    unmapped: [unmapped_writer1, unmapped_writer2],
                    chimeric: chimeric_writer,
                },
                res_rx,
                &*process_writer,
                |h| match h {
                    HeldRead::Pe(i, r) => (i, r),
                    HeldRead::Se(..) => unreachable!("paired-end run holds pairs"),
                },
            )
        });

        // Stage 2: align each decoded batch on the rayon pool via run_batch_pipeline,
        // forwarding finished batches to the writer thread in input order.
        let align_result = {
            let process = Arc::clone(&process);
            let align = move |base: u64, batch: Vec<crate::io::fastq::PairedRead>| {
                process(base, &batch, None)
            };
            run_batch_pipeline(
                read_rx,
                max_reads,
                PIPELINE_DEPTH,
                |n: u64| {
                    if n % 100_000 < batch_size as u64 {
                        info!("Processed {n} pairs...");
                    }
                },
                align,
                |done| Ok(res_tx.send(done).is_ok()),
            )
        };
        // Disconnect the writer channel so the writer thread can finish and join.
        drop(res_tx);
        let writer_result = writer_handle
            .join()
            .map_err(|_| anyhow::anyhow!("PE writer thread panicked"))?;
        align_result?;
        writer_result?;
        Ok(())
    })?;

    Ok(())
}

/// Record junctions from a transcript into SJ statistics
/// One splice junction extracted from a transcript's CIGAR (before per-read
/// deduplication / recording).
struct ReadJunction {
    chr_idx: usize,
    intron_start: u64,
    intron_end: u64,
    strand: u8,
    motif: crate::align::score::SpliceMotif,
    overhang: u32,
    annotated: bool,
}

/// Record a read's splice junctions into `sj_stats`, **deduplicated per read**:
/// a junction crossed by several of the read's alignments/mates counts ONCE,
/// taking the max overhang across occurrences (STAR `outputTranscriptSJ`;
/// confirmed against the byte-faithful STAR-rs `star_sj.rs::record_read`).
/// `is_unique` reflects the read's overall mapping multiplicity (n_loci == 1),
/// not per-locus. Recording per-locus/per-mate instead double-counts junctions
/// crossed by both mates of a pair, inflating the SJ.out.tab multi counts.
fn record_read_junctions<'a>(
    transcripts: impl IntoIterator<Item = &'a crate::align::transcript::Transcript>,
    index: &crate::index::GenomeIndex,
    sj_stats: &crate::junction::SpliceJunctionStats,
    is_unique: bool,
) {
    use std::collections::HashMap;
    let mut per_read: HashMap<(usize, u64, u64), ReadJunction> = HashMap::new();
    for t in transcripts {
        for j in extract_transcript_junctions(t, index) {
            per_read
                .entry((j.chr_idx, j.intron_start, j.intron_end))
                .and_modify(|e| {
                    e.overhang = e.overhang.max(j.overhang);
                    e.annotated |= j.annotated;
                })
                .or_insert(j);
        }
    }
    for j in per_read.values() {
        sj_stats.record_junction(
            j.chr_idx,
            j.intron_start,
            j.intron_end,
            j.strand,
            j.motif,
            is_unique,
            j.overhang,
            j.annotated,
        );
    }
}

/// Extract all splice junctions (`N` / Skip ops) from one transcript's CIGAR,
/// with per-junction overhang, motif, strand and annotation — without recording
/// them (recording is done per-read by `record_read_junctions`).
fn extract_transcript_junctions(
    transcript: &crate::align::transcript::Transcript,
    index: &crate::index::GenomeIndex,
) -> Vec<ReadJunction> {
    use crate::align::score::AlignmentScorer;
    use cigar::op::Kind;

    let mut out: Vec<ReadJunction> = Vec::new();

    // First pass: the lengths of the exons (STAR `trOut.exons[][EX_L]`): runs of
    // aligned bases, which a junction, a deletion and an insertion all end. A
    // junction's overhang is the shorter of the two exons next to it.
    let mut exon_lengths: Vec<u32> = Vec::new();
    let mut current_exon_len = 0u32;

    for op in &transcript.cigar {
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                current_exon_len += op.len() as u32;
            }
            Kind::Skip | Kind::Deletion | Kind::Insertion => {
                exon_lengths.push(current_exon_len);
                current_exon_len = 0;
            }
            // Soft clips do not contribute to overhang
            Kind::SoftClip | Kind::HardClip | Kind::Pad => {}
        }
    }
    exon_lengths.push(current_exon_len); // Final exon segment

    // Second pass: record junctions with computed overhangs
    let mut genome_pos = transcript.genome_start;
    let mut exon_idx = 0usize;
    let mut skip_idx = 0usize;
    let flags_match = transcript.junction_annotated.len()
        == transcript
            .cigar
            .iter()
            .filter(|op| op.kind() == Kind::Skip)
            .count();

    let scorer = AlignmentScorer::from_params_minimal();

    for op in &transcript.cigar {
        match op.kind() {
            Kind::Skip => {
                // This is a splice junction
                let intron_len = op.len();
                let intron_start = genome_pos;
                let intron_end = genome_pos + intron_len as u64 - 1;

                // Detect splice motif
                let motif =
                    scorer.detect_splice_motif(genome_pos, intron_len as u32, &index.genome);

                // Compute overhang: min(left_exon_length, right_exon_length)
                let left_exon = exon_lengths[exon_idx];
                let right_exon = exon_lengths[exon_idx + 1];
                let overhang = left_exon.min(right_exon);

                // Derive strand from splice motif (STAR convention)
                let strand = match motif.implied_strand() {
                    Some('+') => 1u8,
                    Some('-') => 2u8,
                    _ => 0u8, // non-canonical: unknown strand
                };
                // STAR flags a junction annotated when its coordinates are in the
                // sjdb, whatever the strand of the annotation (a non-canonical
                // junction has strand 0 here).
                // The stitcher's flag is missing for an annotated junction reached
                // by extension, the coordinates for one in a repeat.
                let annotated = (flags_match && transcript.junction_annotated[skip_idx])
                    || (0..=2u8).any(|st| {
                        index.junction_db.is_annotated(
                            transcript.chr_idx,
                            intron_start,
                            intron_end,
                            st,
                        )
                    });
                skip_idx += 1;

                out.push(ReadJunction {
                    chr_idx: transcript.chr_idx,
                    intron_start,
                    intron_end,
                    strand,
                    motif,
                    overhang,
                    annotated,
                });

                // Advance genome position past the intron
                genome_pos += intron_len as u64;
                exon_idx += 1;
            }
            Kind::Deletion => {
                genome_pos += op.len() as u64;
                exon_idx += 1;
            }
            Kind::Insertion => exon_idx += 1,
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                genome_pos += op.len() as u64;
            }
            Kind::SoftClip | Kind::HardClip | Kind::Pad => {}
        }
    }

    out
}

#[cfg(test)]
mod output_rules_tests {
    use super::OutputRules;
    use crate::io::sam::BufferedSamRecords;
    use crate::params::SamAttributes;
    use std::cell::Cell;

    /// What `build_records` built for a read of this outcome.
    fn built(rules: OutputRules, unmapped: bool, within: bool) -> &'static str {
        let what = Cell::new("nothing");
        rules
            .build_records(
                &mut BufferedSamRecords::new(SamAttributes::empty()),
                unmapped,
                within,
                |_| {
                    what.set("unmapped");
                    Ok(())
                },
                |_| {
                    what.set("mapped");
                    Ok(())
                },
            )
            .unwrap();
        what.get()
    }

    #[test]
    fn records_follow_the_output_rules() {
        let rules = |emit_sam, output_unmapped| OutputRules {
            emit_sam,
            output_unmapped,
            max_multimaps: 1,
        };
        assert_eq!(built(rules(true, true), false, true), "mapped");
        assert_eq!(built(rules(true, true), false, false), "nothing");
        assert_eq!(built(rules(true, true), true, false), "unmapped");
        assert_eq!(built(rules(true, false), true, true), "nothing");
        // --outSAMtype None builds nothing at all.
        assert_eq!(built(rules(false, true), false, true), "nothing");
        assert_eq!(built(rules(false, true), true, true), "nothing");
    }
}
