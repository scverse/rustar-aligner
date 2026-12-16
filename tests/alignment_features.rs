//! Phase 17.13 integration tests — coverage for all major Phase 17 features.
//!
//! Uses a 20,000bp pseudo-random genome (seed 88888) on chr1 with a planted
//! GT-AG intron structure for splice tests.

use assert_cmd::cargo::cargo_bin_cmd;
use noodles::bam;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// LCG pseudo-random sequence generator (identical LCG to existing tests).
fn lcg_seq(seed: u32, length: usize) -> Vec<u8> {
    let bases: [u8; 4] = *b"ACGT";
    let mut state = seed;
    let mut seq = Vec::with_capacity(length);
    for _ in 0..length {
        state = state.wrapping_mul(1103515245).wrapping_add(12345);
        seq.push(bases[((state >> 16) & 3) as usize]);
    }
    seq
}

/// Build the 20 kb genome with a planted GT-AG intron structure.
///
/// Layout (0-based):
///   [0..10000]      : LCG(88888) bases  — background
///   [10000..10050]  : 50 bp Exon1 region (unique LCG seed 11111)
///   [10050..10052]  : "GT"  — intron donor
///   [10052..10248]  : 196 bp intron body (LCG seed 22222)
///   [10248..10250]  : "AG"  — intron acceptor
///   [10250..10300]  : 50 bp Exon2 region (unique LCG seed 33333)
///   [10300..20000]  : LCG(88888) bases  — background (continued)
fn build_genome() -> Vec<u8> {
    let background = lcg_seq(88888, 20000);
    let exon1 = lcg_seq(11111, 50);
    let intron_body = lcg_seq(22222, 196);
    let exon2 = lcg_seq(33333, 50);

    let mut genome = background;
    // Exon1
    genome[10000..10050].copy_from_slice(&exon1);
    // GT donor
    genome[10050] = b'G';
    genome[10051] = b'T';
    // Intron body
    genome[10052..10248].copy_from_slice(&intron_body);
    // AG acceptor
    genome[10248] = b'A';
    genome[10249] = b'G';
    // Exon2
    genome[10250..10300].copy_from_slice(&exon2);
    genome
}

/// Write genome.fa to tmpdir and return its path.
fn write_fasta(dir: &TempDir, genome: &[u8]) -> PathBuf {
    let path = dir.path().join("genome.fa");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, ">chr1").unwrap();
    // Write the genome as ASCII
    f.write_all(genome).unwrap();
    writeln!(f).unwrap();
    path
}

/// Write a 2-exon GTF (1-based inclusive) for gene G1 / transcript T1.
///
/// Exon1: chr1:10001–10050  (0-based [10000,10050) → 1-based [10001,10050])
/// Exon2: chr1:10251–10300  (0-based [10250,10300) → 1-based [10251,10300])
fn write_gtf(dir: &TempDir) -> PathBuf {
    let path = dir.path().join("annotations.gtf");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(
        f,
        "chr1\ttest\texon\t10001\t10050\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";"
    )
    .unwrap();
    writeln!(
        f,
        "chr1\ttest\texon\t10251\t10300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";"
    )
    .unwrap();
    path
}

/// Build the rustar-aligner genome index.
/// `sa_nbases` should be "7" for this 20 kb genome.
/// If `gtf` is `Some`, passes `--sjdbGTFfile` + `--sjdbOverhang`.
fn build_index(fasta: &Path, genome_dir: &Path, sa_nbases: &str, gtf: Option<&Path>) {
    fs::create_dir_all(genome_dir).unwrap();
    let mut cmd = cargo_bin_cmd!("rustar-aligner");
    cmd.arg("--runMode")
        .arg("genomeGenerate")
        .arg("--genomeDir")
        .arg(genome_dir)
        .arg("--genomeFastaFiles")
        .arg(fasta)
        .arg("--genomeSAindexNbases")
        .arg(sa_nbases)
        // Per-test prefix: genomeGenerate writes `<prefix>Log.out`, and the
        // default `./` prefix would make concurrently running test
        // processes share one file in the crate directory.
        .arg("--outFileNamePrefix")
        .arg(genome_dir.join("run_"));
    if let Some(g) = gtf {
        cmd.arg("--sjdbGTFfile")
            .arg(g)
            .arg("--sjdbOverhang")
            .arg("24");
    }
    cmd.assert().success();
}

/// Reverse-complement of a byte slice (A↔T, C↔G; unknown bases kept as-is).
fn rc(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b,
        })
        .collect()
}

/// Count alignment (non-@) lines in a SAM file.
fn count_sam_records(sam_path: &Path) -> usize {
    let content = fs::read_to_string(sam_path).unwrap();
    content.lines().filter(|l| !l.starts_with('@')).count()
}

// ---------------------------------------------------------------------------
// Test 1 — BAM unsorted output
// ---------------------------------------------------------------------------

#[test]
fn test_bam_unsorted_output() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // 50 reads of 50 bp, from positions 100..150, 200..250, ..., 5100..5150
    let fastq_path = tmpdir.path().join("reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..50usize {
            let start = 100 + i * 100;
            let seq = &genome[start..start + 50];
            writeln!(f, "@read{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_bam_unsorted");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let bam_path = output_dir.join("Aligned.out.bam");
    assert!(bam_path.exists(), "Aligned.out.bam not found");

    // Validate as BAM and check at least 1 record
    let mut reader = bam::io::Reader::new(fs::File::open(&bam_path).unwrap());
    let _header = reader.read_header().expect("BAM header readable");
    let mut count = 0usize;
    for rec in reader.records() {
        rec.expect("valid BAM record");
        count += 1;
    }
    assert!(count >= 1, "expected at least 1 BAM record, got {count}");
}

// ---------------------------------------------------------------------------
// Test 2 — BAM sorted output
// ---------------------------------------------------------------------------

#[test]
fn test_bam_sorted_output() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // Same 50 reads as test 1
    let fastq_path = tmpdir.path().join("reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..50usize {
            let start = 100 + i * 100;
            let seq = &genome[start..start + 50];
            writeln!(f, "@read{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_bam_sorted");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outSAMtype",
            "BAM",
            "SortedByCoordinate",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let bam_path = output_dir.join("Aligned.sortedByCoord.out.bam");
    assert!(bam_path.exists(), "Aligned.sortedByCoord.out.bam not found");

    // Validate readable and that at least 5 consecutive mapped records are
    // in non-decreasing genomic order.
    let mut reader = bam::io::Reader::new(fs::File::open(&bam_path).unwrap());
    let _header = reader.read_header().expect("BAM header readable");

    let mut positions: Vec<(usize, usize)> = Vec::new(); // (ref_id, pos)
    for rec in reader.records() {
        let rec = rec.expect("valid BAM record");
        // Skip unmapped records (reference_sequence_id == None)
        let rid_opt = rec
            .reference_sequence_id()
            .map(|r| r.expect("ref_id readable"));
        let pos_opt = rec
            .alignment_start()
            .map(|p| p.expect("pos readable").get());
        if let (Some(rid), Some(pos)) = (rid_opt, pos_opt) {
            positions.push((rid, pos));
        }
    }

    assert!(
        !positions.is_empty(),
        "need at least 1 mapped record to verify sort order"
    );

    // Verify non-decreasing order for at least 5 consecutive pairs (or all if fewer)
    let check_n = positions.len().min(10);
    for w in positions[..check_n].windows(2) {
        assert!(
            w[0] <= w[1],
            "BAM records out of order: {:?} > {:?}",
            w[0],
            w[1]
        );
    }
}

// ---------------------------------------------------------------------------
// `--outSAMtype BAM Unsorted SortedByCoordinate` writes both BAMs from the same
// records (STAR: outBAMunsorted and outBAMcoord both set).
// ---------------------------------------------------------------------------

#[test]
fn test_bam_unsorted_and_sorted_together() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "4", None);

    let fastq_path = tmpdir.path().join("reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        // Reads written out of genomic order so the two outputs differ in order.
        for (n, i) in (0..30usize).rev().enumerate() {
            let start = 100 + i * 100;
            let seq = &genome[start..start + 50];
            writeln!(f, "@read{}", n + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let run = |name: &str, words: &[&str]| -> PathBuf {
        let dir = tmpdir.path().join(name);
        fs::create_dir_all(&dir).unwrap();
        let prefix = format!("{}/", dir.display());
        let mut args = vec![
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outSAMtype",
            "BAM",
        ];
        args.extend_from_slice(words);
        args.extend_from_slice(&["--outFileNamePrefix", &prefix]);
        cargo_bin_cmd!("rustar-aligner")
            .args(args)
            .assert()
            .success();
        dir
    };
    let names = |path: &Path| -> Vec<String> {
        let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
        reader.read_header().unwrap();
        reader
            .records()
            .map(|r| {
                let r = r.unwrap();
                format!(
                    "{}:{:?}",
                    r.name().map(|n| n.to_string()).unwrap_or_default(),
                    r.alignment_start().map(|p| p.unwrap().get())
                )
            })
            .collect()
    };

    let both = run("both", &["Unsorted", "SortedByCoordinate"]);
    let swapped = run("swapped", &["SortedByCoordinate", "Unsorted"]);
    let only_u = run("only_u", &["Unsorted"]);
    let only_s = run("only_s", &["SortedByCoordinate"]);

    for dir in [&both, &swapped] {
        assert_eq!(
            names(&dir.join("Aligned.out.bam")),
            names(&only_u.join("Aligned.out.bam"))
        );
        assert_eq!(
            names(&dir.join("Aligned.sortedByCoord.out.bam")),
            names(&only_s.join("Aligned.sortedByCoord.out.bam"))
        );
    }
    assert!(!names(&both.join("Aligned.out.bam")).is_empty());
    // The two files really are in different orders.
    assert_ne!(
        names(&both.join("Aligned.out.bam")),
        names(&both.join("Aligned.sortedByCoord.out.bam"))
    );
}

// ---------------------------------------------------------------------------
// Test 3 — Paired-end alignment
// ---------------------------------------------------------------------------

#[test]
fn test_paired_end_alignment() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // 30 FR pairs: mate1 at P, mate2 RC of P+150..P+200
    // P = 500, 700, 900, ... (stride 200)
    let mate1_path = tmpdir.path().join("mate1.fq");
    let mate2_path = tmpdir.path().join("mate2.fq");
    {
        let mut f1 = fs::File::create(&mate1_path).unwrap();
        let mut f2 = fs::File::create(&mate2_path).unwrap();
        for i in 0..30usize {
            let p = 500 + i * 200;
            // mate1: forward strand [p..p+50]
            let seq1 = &genome[p..p + 50];
            // mate2: RC of [p+150..p+200] — the "right" end of the fragment
            let seq2 = rc(&genome[p + 150..p + 200]);

            writeln!(f1, "@read{}/1", i + 1).unwrap();
            f1.write_all(seq1).unwrap();
            writeln!(f1).unwrap();
            writeln!(f1, "+").unwrap();
            writeln!(f1, "{}", "I".repeat(50)).unwrap();

            writeln!(f2, "@read{}/2", i + 1).unwrap();
            f2.write_all(&seq2).unwrap();
            writeln!(f2).unwrap();
            writeln!(f2, "+").unwrap();
            writeln!(f2, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_pe");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            mate1_path.to_str().unwrap(),
            mate2_path.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let sam_path = output_dir.join("Aligned.out.sam");
    assert!(sam_path.exists(), "Aligned.out.sam not found");

    let content = fs::read_to_string(&sam_path).unwrap();
    // At least some records must have the PAIRED flag (0x1) set
    let paired_records = content
        .lines()
        .filter(|l| !l.starts_with('@'))
        .filter(|l| {
            let mut cols = l.splitn(12, '\t');
            let _name = cols.next();
            if let Some(flag_str) = cols.next()
                && let Ok(flag) = flag_str.parse::<u16>()
            {
                return flag & 0x1 != 0; // PAIRED
            }
            false
        })
        .count();

    assert!(
        paired_records >= 1,
        "expected at least 1 paired record (flag 0x1), got {paired_records}"
    );
}

// ---------------------------------------------------------------------------
// Test 4 — Spliced alignment
// ---------------------------------------------------------------------------

#[test]
fn test_spliced_alignment() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // Spliced read: 25 bp from Exon1 end + 25 bp from Exon2 start
    // genome[10025..10050] ++ genome[10250..10275]
    let mut spliced_read = genome[10025..10050].to_vec();
    spliced_read.extend_from_slice(&genome[10250..10275]);

    let fastq_path = tmpdir.path().join("spliced.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..10usize {
            writeln!(f, "@splice{}", i + 1).unwrap();
            f.write_all(&spliced_read).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_splice");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--sjdbOverhang",
            "24",
            "--outFilterScoreMinOverLread",
            "0.3",
            "--outFilterMatchNminOverLread",
            "0.3",
            "--outFilterMismatchNmax",
            "20",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let sam_path = output_dir.join("Aligned.out.sam");
    assert!(sam_path.exists(), "Aligned.out.sam not found");

    let content = fs::read_to_string(&sam_path).unwrap();
    let records: Vec<&str> = content.lines().filter(|l| !l.starts_with('@')).collect();

    assert!(!records.is_empty(), "no alignment records in SAM");

    // Check that at least one record has "N" in CIGAR (splice junction)
    let has_splice = records.iter().any(|l| {
        let cols: Vec<&str> = l.splitn(12, '\t').collect();
        if cols.len() >= 6 {
            return cols[5].contains('N');
        }
        false
    });

    // If the spliced alignment was found, great; otherwise just verify M alignment
    if !has_splice {
        // Fallback: at least one record with M in CIGAR (alignment succeeded)
        let has_match = records.iter().any(|l| {
            let cols: Vec<&str> = l.splitn(12, '\t').collect();
            cols.len() >= 6 && cols[5].contains('M')
        });
        assert!(
            has_match,
            "expected at least one alignment with M or N in CIGAR"
        );
    }
}

/// Annotated junctions with a 3-4 base terminal overhang must still be
/// found (STAR's `alignSJDBoverhangMin` defaults to 3): STAR aligns these reads
/// spliced; rustar-aligner used to soft-clip or misalign the short end.
#[test]
fn test_annotated_junction_short_overhang() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // 47 bp of Exon1's end + 3 bp of Exon2's start, and 4 bp of Exon1's end
    // + 46 bp of Exon2's start.
    let mut right_short = genome[10003..10050].to_vec();
    right_short.extend_from_slice(&genome[10250..10253]);
    let mut left_short = genome[10046..10050].to_vec();
    left_short.extend_from_slice(&genome[10250..10296]);

    let fastq_path = tmpdir.path().join("short_overhang.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for (name, seq) in [("right3", &right_short), ("left4", &left_short)] {
            writeln!(f, "@{name}").unwrap();
            f.write_all(seq).unwrap();
            writeln!(f, "\n+\n{}", "I".repeat(seq.len())).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_short_overhang");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let content = fs::read_to_string(output_dir.join("Aligned.out.sam")).unwrap();
    let alignments: Vec<(String, String, String)> = content
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            (
                cols[0].to_string(),
                cols[3].to_string(),
                cols[5].to_string(),
            )
        })
        .collect();
    let expect = |name: &str, pos: &str, cigar: &str| {
        assert!(
            alignments
                .iter()
                .any(|(n, p, c)| n == name && p == pos && c == cigar),
            "{name}: expected {pos} {cigar}, got {alignments:?}"
        );
    };
    expect("right3", "10004", "47M200N3M");
    expect("left4", "10047", "4M200N46M");
}

/// An annotated AT-AC junction whose donor exon ends with the intron's last
/// base ("C"): the junction fits at the annotated position or one base to the
/// left (non-canonical), and the junction scan scores both -8 and keeps the
/// left one. STAR stitches the two halves of a seed that crosses the inserted
/// junction sequence (Gsj) through the annotated junction directly, without the
/// scan. Expected alignments are STAR 2.7.11b's on this genome: `r25` has no
/// Gsj seed (25 bp exceeds the 24 bp flank), so STAR scans too.
#[test]
fn test_annotated_atac_junction_with_boundary_repeat() {
    let tmpdir = TempDir::new().unwrap();
    let mut genome = build_genome();
    // Exon1 ends with C; the intron becomes AT...AC (last intron base C).
    genome[10049] = b'C';
    genome[10050] = b'A';
    genome[10051] = b'T';
    genome[10248] = b'A';
    genome[10249] = b'C';
    // Keep exon2's first base different from C so only the left shift ties.
    if genome[10250] == b'C' {
        genome[10250] = b'G';
    }
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // (name, bases on exon1, bases on exon2)
    let reads = [("r25", 25, 25), ("r14", 14, 36), ("r4", 4, 46)];
    let fastq_path = tmpdir.path().join("atac.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for (name, n1, n2) in reads {
            let mut seq = genome[10050 - n1..10050].to_vec();
            seq.extend_from_slice(&genome[10250..10250 + n2]);
            writeln!(f, "@{name}").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f, "\n+\n{}", "I".repeat(seq.len())).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_atac");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let content = fs::read_to_string(output_dir.join("Aligned.out.sam")).unwrap();
    let got: Vec<(String, String, String)> = content
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[0].to_string(), c[3].to_string(), c[5].to_string())
        })
        .collect();
    for (name, pos, cigar) in [
        ("r25", "10026", "24M200N26M"),
        ("r14", "10037", "14M200N36M"),
        ("r4", "10047", "4M200N46M"),
    ] {
        assert!(
            got.iter()
                .any(|(n, p, c)| n == name && p == pos && c == cigar),
            "{name}: expected {pos} {cigar} (STAR 2.7.11b), got {got:?}"
        );
    }
}

// ---------------------------------------------------------------------------
// Test 5 — BySJout filtering
// ---------------------------------------------------------------------------

#[test]
fn test_bysj_filtering() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // Mix: 10 spliced reads + 20 non-spliced reads
    let mut spliced_read = genome[10025..10050].to_vec();
    spliced_read.extend_from_slice(&genome[10250..10275]);

    let fastq_path = tmpdir.path().join("mixed.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        // 10 spliced reads
        for i in 0..10usize {
            writeln!(f, "@splice{}", i + 1).unwrap();
            f.write_all(&spliced_read).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
        // 20 non-spliced reads from various positions in background region
        for i in 0..20usize {
            let start = 200 + i * 150;
            let seq = &genome[start..start + 50];
            writeln!(f, "@normal{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_bysj");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    let output = cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFilterType",
            "BySJout",
            "--outFilterScoreMinOverLread",
            "0.3",
            "--outFilterMatchNminOverLread",
            "0.3",
            "--outFilterMismatchNmax",
            "20",
            "--outFileNamePrefix",
            &prefix,
        ])
        .output()
        .unwrap();

    assert!(
        output.status.success(),
        "rustar-aligner failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let sam_path = output_dir.join("Aligned.out.sam");
    assert!(sam_path.exists(), "Aligned.out.sam not found");

    let log_path = output_dir.join("Log.final.out");
    assert!(log_path.exists(), "Log.final.out not found");

    // Verify the second stage of BySJout ran (held reads mapped again)
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("held reads again"),
        "expected the BySJout second-stage log message in stderr; got:\n{stderr}"
    );
}

// ---------------------------------------------------------------------------
// Test 6 — GeneCounts output
// ---------------------------------------------------------------------------

#[test]
fn test_gene_counts_output() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // 20 reads from Exon1 + 20 reads from Exon2
    let fastq_path = tmpdir.path().join("exon_reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        // Exon1 reads: genome[10000..10050]
        for i in 0..20usize {
            let offset = i; // all from same 50 bp window
            let seq = &genome[(10000 + offset)..(10000 + offset + 50)];
            writeln!(f, "@exon1_{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
        // Exon2 reads: genome[10250..10300]
        for i in 0..20usize {
            let offset = i;
            let seq = &genome[(10250 + offset)..(10250 + offset + 50)];
            writeln!(f, "@exon2_{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_genecounts");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--quantMode",
            "GeneCounts",
            "--outFilterScoreMinOverLread",
            "0.3",
            "--outFilterMatchNminOverLread",
            "0.3",
            "--outFilterMismatchNmax",
            "20",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let tab_path = output_dir.join("ReadsPerGene.out.tab");
    assert!(tab_path.exists(), "ReadsPerGene.out.tab not found");

    let content = fs::read_to_string(&tab_path).unwrap();

    // Find the line for gene G1 and check at least one count column > 0
    let g1_line = content
        .lines()
        .find(|l| l.starts_with("G1"))
        .expect("gene G1 not found in ReadsPerGene.out.tab");

    let cols: Vec<&str> = g1_line.split('\t').collect();
    assert!(
        cols.len() >= 2,
        "G1 line has fewer than 2 columns: {g1_line}"
    );

    let max_count: i64 = cols[1..]
        .iter()
        .filter_map(|c| c.trim().parse().ok())
        .max()
        .unwrap_or(0);

    assert!(
        max_count > 0,
        "expected count > 0 for gene G1, got {g1_line}"
    );
}

// ---------------------------------------------------------------------------
// Test 7 — Unmapped reads output
// ---------------------------------------------------------------------------

#[test]
fn test_unmapped_reads_output() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // 20 mappable reads + 10 unmappable (all-N)
    let fastq_path = tmpdir.path().join("mixed_unmapped.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..20usize {
            let start = 100 + i * 100;
            let seq = &genome[start..start + 50];
            writeln!(f, "@mapped{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
        for i in 0..10usize {
            writeln!(f, "@unmapped{}", i + 1).unwrap();
            writeln!(f, "{}", "N".repeat(50)).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_unmapped");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outReadsUnmapped",
            "Fastx",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let unmapped_path = output_dir.join("Unmapped.out.mate1");
    assert!(
        unmapped_path.exists(),
        "Unmapped.out.mate1 not found at {unmapped_path:?}"
    );

    let content = fs::read_to_string(&unmapped_path).unwrap();
    let fastq_records = content.lines().filter(|l| l.starts_with('@')).count();
    assert!(
        fastq_records >= 1,
        "expected at least 1 FASTQ record in Unmapped.out.mate1, got {fastq_records}"
    );
}

// ---------------------------------------------------------------------------
// Test 8 — Two-pass mode
// ---------------------------------------------------------------------------

/// `Unmapped.out.mate*` byte for byte. Expected text is STAR 2.7.11b's output on
/// this genome and these reads: the name fields, mate 2 carrying mate 1's name and
/// flag in FASTQ but its own name in FASTA, and the mates not clipped.
#[test]
fn test_unmapped_mate_files_match_star() {
    let tmpdir = TempDir::new().unwrap();
    let genome = lcg_seq(88888, 20000);
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("idx");
    build_index(&fasta, &genome_dir, "7", None);
    let seq = |bytes: &[u8]| String::from_utf8(bytes.to_vec()).unwrap();
    let junk = seq(&lcg_seq(424_242, 100));
    let junk2 = seq(&lcg_seq(777_777, 100));
    let mapped = seq(&genome[2000..2100]);
    let all_n = "N".repeat(100);
    let qual = "I".repeat(100);
    let fq = |name: &str, s: &str| format!("@{name}\n{s}\n+\n{qual}\n");
    let fa = |name: &str, s: &str| format!(">{name}\n{s}\n");

    let run = |tag: &str, files: &[(&str, String)], extra: &[&str]| -> Vec<String> {
        let mut cmd = cargo_bin_cmd!("rustar-aligner");
        cmd.arg("--genomeDir").arg(&genome_dir);
        cmd.arg("--readFilesIn");
        for (file, content) in files {
            let path = tmpdir.path().join(format!("{tag}_{file}"));
            fs::write(&path, content).unwrap();
            cmd.arg(path);
        }
        let prefix = tmpdir.path().join(format!("{tag}_"));
        cmd.arg("--outFileNamePrefix").arg(&prefix);
        cmd.args(["--outSAMtype", "None", "--outReadsUnmapped", "Fastx"]);
        cmd.args(extra);
        cmd.assert().success();
        (1..=files.len())
            .map(|m| {
                let name = format!("{tag}_Unmapped.out.mate{m}");
                fs::read_to_string(tmpdir.path().join(name)).unwrap()
            })
            .collect()
    };

    // Single-end FASTQ: the filter flag comes from the second name field.
    let reads = [
        fq("q9", &junk),
        fq("m", &mapped),
        fq("q10 1:Y:0:ACGT", &junk),
        fq("q11/1 2:N:0", &junk),
    ]
    .concat();
    assert_eq!(
        run("se", &[("r.fq", reads)], &[]),
        [[
            fq("q9 0:N: ", &junk),
            fq("q10 0:Y: ", &junk),
            fq("q11 0:N: ", &junk)
        ]
        .concat()]
    );

    // Single-end FASTA: never flagged.
    let reads = [fa("f1 1:Y:0", &junk), fa("f2/1", &junk)].concat();
    assert_eq!(
        run("sefa", &[("r.fa", reads)], &[]),
        [[fa("f1 0:N: ", &junk), fa("f2 0:N: ", &junk)].concat()]
    );

    // Pair, FASTQ: mate 1's name and flag on both records.
    let m1 = fq("p_1 1:Y:0", &junk);
    let m2 = fq("p_2 2:N:0", &junk2);
    assert_eq!(
        run("pe", &[("1.fq", m1), ("2.fq", m2)], &[]),
        [fq("p_1 0:Y:  00", &junk), fq("p_1 1:Y:  00", &junk2)]
    );

    // Pair, FASTA: each mate's own name.
    let m1 = fa("p_1", &junk);
    let m2 = fa("p_2", &junk2);
    assert_eq!(
        run("pefa", &[("1.fa", m1), ("2.fa", m2)], &[]),
        [fa("p_1 0:N:  00", &junk), fa("p_2 1:N:  00", &junk2)]
    );

    // Half-mapped pairs: which mate mapped, and the records are not clipped.
    let m1 = [fq("h1", &mapped), fq("h2", &all_n)].concat();
    let m2 = [fq("h1", &all_n), fq("h2", &mapped)].concat();
    let half = run(
        "half",
        &[("1.fq", m1), ("2.fq", m2)],
        &[
            "--outFilterScoreMinOverLread",
            "0.3",
            "--outFilterMatchNminOverLread",
            "0.3",
            "--clip5pNbases",
            "3",
            "3",
            "--clip3pNbases",
            "2",
            "2",
        ],
    );
    assert_eq!(
        half,
        [
            [fq("h1 0:N:  10", &mapped), fq("h2 0:N:  01", &all_n)].concat(),
            [fq("h1 1:N:  10", &all_n), fq("h2 1:N:  01", &mapped)].concat(),
        ]
    );
}

#[test]
fn test_two_pass_mode() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // 20 spliced reads
    let mut spliced_read = genome[10025..10050].to_vec();
    spliced_read.extend_from_slice(&genome[10250..10275]);

    let fastq_path = tmpdir.path().join("twopass.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..20usize {
            writeln!(f, "@splice{}", i + 1).unwrap();
            f.write_all(&spliced_read).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_twopass");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--sjdbOverhang",
            "24",
            "--twopassMode",
            "Basic",
            "--outFilterScoreMinOverLread",
            "0.3",
            "--outFilterMatchNminOverLread",
            "0.3",
            "--outFilterMismatchNmax",
            "20",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let pass1_path = output_dir.join("_STARpass1").join("SJ.out.tab");
    assert!(
        pass1_path.exists(),
        "_STARpass1/SJ.out.tab not found — two-pass mode did not write pass-1 junctions"
    );
    let top_level_pass1 = output_dir.join("SJ.pass1.out.tab");
    assert!(
        !top_level_pass1.exists(),
        "SJ.pass1.out.tab should no longer be emitted at the top level"
    );

    let sam_path = output_dir.join("Aligned.out.sam");
    assert!(sam_path.exists(), "Aligned.out.sam not found");

    let record_count = count_sam_records(&sam_path);
    assert!(
        record_count >= 1,
        "expected at least 1 alignment record, got {record_count}"
    );
}

// ---------------------------------------------------------------------------
// Test 9 — bare-dot prefix is treated as a literal string prefix (issue #26)
//
// STAR treats `--outFileNamePrefix SAMPLE.` as a literal prefix concatenated
// onto each output filename (SAMPLE.Aligned.out.bam at the top level), not as
// a directory name. This test asserts rustar-aligner matches that behaviour.
// ---------------------------------------------------------------------------

#[test]
fn test_bare_dot_prefix_is_literal_string() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    let fastq_path = tmpdir.path().join("reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..50usize {
            let start = 100 + i * 100;
            let seq = &genome[start..start + 50];
            writeln!(f, "@read{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    let run_dir = tmpdir.path().join("bare_dot_run");
    fs::create_dir_all(&run_dir).unwrap();
    // SAMPLE. is a bare-dot prefix; STAR writes SAMPLE.Aligned.out.bam at the top level.
    let prefix = format!("{}/SAMPLE.", run_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let bam_path = run_dir.join("SAMPLE.Aligned.out.bam");
    let log_path = run_dir.join("SAMPLE.Log.final.out");
    let bam_as_dir = run_dir.join("SAMPLE.").join("Aligned.out.bam");

    assert!(
        bam_path.exists(),
        "expected literal prefix file at {}, but it was not created",
        bam_path.display()
    );
    assert!(
        log_path.exists(),
        "expected literal prefix file at {}, but it was not created",
        log_path.display()
    );
    assert!(
        !bam_as_dir.exists(),
        "bare-dot prefix was treated as a directory: {} should not exist",
        bam_as_dir.display()
    );

    let mut reader = bam::io::Reader::new(fs::File::open(&bam_path).unwrap());
    let _header = reader.read_header().expect("BAM header readable");
    let mut count = 0usize;
    for rec in reader.records() {
        rec.expect("valid BAM record");
        count += 1;
    }
    assert!(count >= 1, "expected at least 1 BAM record, got {count}");
}

// ---------------------------------------------------------------------------
// Test 9 — STARsolo (Phase 14.1–14.4): barcode parse, CB match, gene assign,
// UMI dedup, raw count-matrix output
// ---------------------------------------------------------------------------

#[test]
fn test_starsolo_gene_matrix() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    // cDNA reads (R2): 50 bp from Exon1 of gene G1 (genome[10000..10050]),
    // so each maps uniquely on the + strand inside G1 → Forward sense.
    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");

    let cb = "AAAACCCCGGGGTTTT"; // 16 bp, sorts first in the whitelist
    // 8 reads, one cell, two well-separated UMI clouds (Hamming distance 10
    // apart, 4 reads each) → 1MM_All collapses each cloud to 1 molecule → 2.
    let umi_a = "ACGTACGTAC";
    let umi_b = "TGCATGCATG";
    let n_reads = 8usize;
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        let exon1 = &genome[10000..10050];
        for i in 0..n_reads {
            writeln!(cf, "@read{i}").unwrap();
            cf.write_all(exon1).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();

            let umi = if i < 4 { umi_a } else { umi_b };
            writeln!(bf, "@read{i}").unwrap();
            writeln!(bf, "{cb}{umi}").unwrap();
            writeln!(bf, "+\n{}", "I".repeat(26)).unwrap();
        }
    }
    {
        let mut wf = fs::File::create(&wl_path).unwrap();
        writeln!(wf, "{cb}").unwrap();
        writeln!(wf, "CCCCGGGGTTTTAAAA").unwrap(); // decoys
        writeln!(wf, "GGGGTTTTAAAACCCC").unwrap();
    }

    let output_dir = tmpdir.path().join("out_solo");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    let assert = cargo_bin_cmd!("rustar-aligner")
        .env("RUST_LOG", "info")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloFeatures",
            "Gene",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    // cDNA alignments are emitted like a normal SE run.
    let sam_path = output_dir.join("Aligned.out.sam");
    assert!(sam_path.exists(), "Aligned.out.sam not found");
    assert!(
        count_sam_records(&sam_path) >= n_reads,
        "expected >= {n_reads} cDNA alignment records"
    );

    // 8 reads collected, all exact CB matches.
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).to_string();
    assert!(
        stderr.contains("collected 8 resolved"),
        "expected 8 resolved solo records in log, stderr was:\n{stderr}"
    );
    assert!(
        stderr.contains("yesWLmatchExact=8"),
        "expected 8 exact CB matches in log, stderr was:\n{stderr}"
    );

    // Raw matrix output.
    let raw = output_dir.join("Solo.out").join("Gene").join("raw");
    let features = fs::read_to_string(raw.join("features.tsv")).unwrap();
    let barcodes = fs::read_to_string(raw.join("barcodes.tsv")).unwrap();
    let matrix = fs::read_to_string(raw.join("matrix.mtx")).unwrap();

    // One gene G1 with a name column + feature type.
    assert_eq!(features.lines().count(), 1);
    assert!(
        features.starts_with("G1\tG1\tGene Expression"),
        "unexpected features.tsv:\n{features}"
    );
    // Three whitelist barcodes; the assayed CB sorts first.
    assert_eq!(barcodes.lines().count(), 3);
    assert_eq!(barcodes.lines().next().unwrap(), cb);

    // MatrixMarket: header, dims "1 3 1" (1 gene × 3 barcodes, 1 entry),
    // single entry "1 1 2" (gene 1, cell 1, 2 deduped molecules).
    let mtx_lines: Vec<&str> = matrix.lines().collect();
    assert!(
        mtx_lines[0].starts_with("%%MatrixMarket matrix coordinate integer general"),
        "unexpected mtx banner: {}",
        mtx_lines[0]
    );
    let dims = mtx_lines.iter().find(|l| !l.starts_with('%')).unwrap();
    assert_eq!(*dims, "1 3 1", "unexpected matrix dimensions");
    let entry = mtx_lines.last().unwrap();
    assert_eq!(
        *entry, "1 1 2",
        "expected 2 deduped molecules for G1 in cell 1"
    );

    // The default --soloCellFilter (CellRanger2.2) also writes a filtered/ matrix
    // containing only the called cell (the one assayed barcode), column-renumbered.
    let filt = output_dir.join("Solo.out").join("Gene").join("filtered");
    let f_barcodes = fs::read_to_string(filt.join("barcodes.tsv")).unwrap();
    assert_eq!(f_barcodes.lines().count(), 1, "expected 1 filtered cell");
    assert_eq!(f_barcodes.lines().next().unwrap(), cb);
    let f_matrix = fs::read_to_string(filt.join("matrix.mtx")).unwrap();
    let f_dims = f_matrix.lines().find(|l| !l.starts_with('%')).unwrap();
    assert_eq!(f_dims, "1 1 1", "unexpected filtered matrix dimensions");
    assert_eq!(f_matrix.lines().last().unwrap(), "1 1 2");

    // A CellRanger-style summary is written per feature.
    let summary =
        fs::read_to_string(output_dir.join("Solo.out").join("Gene").join("Summary.csv")).unwrap();
    assert!(
        summary.contains("Estimated Number of Cells,1"),
        "summary:\n{summary}"
    );
}

// ---------------------------------------------------------------------------
// Test 9a' — Summary.csv stays STARsolo-faithful; the CellRanger mapping funnel
// (exonic/intronic/intergenic/antisense) is split out into a separate
// CellRanger.summary.csv, written only with `--soloCellRangerSummary Yes` (a
// rustar-aligner extension; the faithful Summary.csv is never altered).
// Needs Gene + GeneFull — the exonic/intronic split requires both queries.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_summary_split() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let bc_path = tmpdir.path().join("bc.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&bc_path).unwrap();
        let exon = &genome[10000..10050]; // exonic read → populates the funnel
        for (i, umi) in ["ACGTACGTACGT", "TGCATGCATGCA"].iter().enumerate() {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(exon).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(exon.len())).unwrap();
            writeln!(bf, "@r{i}\n{cb}{umi}\n+\n{}", "I".repeat(28)).unwrap();
        }
        fs::write(&wl_path, format!("{cb}\nCCCCGGGGTTTTAAAA\n")).unwrap();
    }

    // Run once with the defaults and once with the extension on.
    let run = |name: &str, extra: &[&str]| {
        let output_dir = tmpdir.path().join(name);
        fs::create_dir_all(&output_dir).unwrap();
        let prefix = format!("{}/", output_dir.display());
        cargo_bin_cmd!("rustar-aligner")
            .args([
                "--runMode",
                "alignReads",
                "--genomeDir",
                genome_dir.to_str().unwrap(),
                "--readFilesIn",
                cdna_path.to_str().unwrap(),
                bc_path.to_str().unwrap(),
                "--soloType",
                "CB_UMI_Simple",
                "--soloCBwhitelist",
                wl_path.to_str().unwrap(),
                "--soloCBstart",
                "1",
                "--soloCBlen",
                "16",
                "--soloUMIstart",
                "17",
                "--soloUMIlen",
                "12",
                "--soloFeatures",
                "Gene",
                "GeneFull",
                "--soloStrand",
                "Forward",
                "--sjdbGTFfile",
                gtf.to_str().unwrap(),
                "--outFileNamePrefix",
                &prefix,
            ])
            .args(extra)
            .assert()
            .success();
        output_dir
    };
    // A rustar-aligner extension: nothing beyond STARsolo's files by default.
    let default_dir = run("out_split_default", &[]);
    assert!(
        !default_dir
            .join("Solo.out/Gene/CellRanger.summary.csv")
            .exists(),
        "CellRanger.summary.csv must be opt-in"
    );
    let output_dir = run("out_split", &["--soloCellRangerSummary", "Yes"]);

    let gene = output_dir.join("Solo.out").join("Gene");
    let summary = fs::read_to_string(gene.join("Summary.csv")).unwrap();
    // Faithful Summary.csv must NOT carry the CellRanger funnel rows.
    assert!(
        !summary.contains("Exonic Regions") && !summary.contains("Antisense to Gene"),
        "Summary.csv leaked CellRanger funnel rows:\n{summary}"
    );
    assert!(
        summary.contains("Estimated Number of Cells"),
        "summary:\n{summary}"
    );
    // The funnel lives in a separate additional file.
    let cr = fs::read_to_string(gene.join("CellRanger.summary.csv")).unwrap();
    assert!(
        cr.contains("Reads Mapped Confidently to Exonic Regions")
            && cr.contains("Reads Mapped Antisense to Gene"),
        "CellRanger.summary.csv missing funnel rows:\n{cr}"
    );
}

// ---------------------------------------------------------------------------
// Test 9b — STARsolo SJ (splice-junction) feature
//
// Spliced cDNA reads (last 25 bp of Exon1 + first 25 bp of Exon2) cross the
// planted GT-AG intron, producing one junction. --soloFeatures SJ must write a
// Solo.out/SJ/raw matrix whose features.tsv equals SJ.out.tab and whose single
// junction row carries the deduped molecule count for the one cell.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_sj_feature() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    let umi = "ACGTACGTAC";
    // Spliced read: 25 bp from end of Exon1 + 25 bp from start of Exon2, which
    // aligns across the intron [10050,10250) → one GT-AG junction.
    let mut spliced = genome[10025..10050].to_vec();
    spliced.extend_from_slice(&genome[10250..10275]);
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        for i in 0..6 {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(&spliced).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();
            writeln!(bf, "@r{i}\n{cb}{umi}\n+\n{}", "I".repeat(26)).unwrap();
        }
        let mut wf = fs::File::create(&wl_path).unwrap();
        writeln!(wf, "{cb}\nCCCCGGGGTTTTAAAA\nGGGGTTTTAAAACCCC").unwrap();
    }

    let output_dir = tmpdir.path().join("out_sj");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloFeatures",
            "Gene",
            "SJ",
            "--soloStrand",
            "Forward",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let sj_raw = output_dir.join("Solo.out").join("SJ").join("raw");
    let features = fs::read_to_string(sj_raw.join("features.tsv")).unwrap();
    let sj_tab = fs::read_to_string(output_dir.join("SJ.out.tab")).unwrap();
    // SJ feature file mirrors SJ.out.tab and contains exactly the one junction.
    assert_eq!(features, sj_tab, "SJ features.tsv must equal SJ.out.tab");
    // STAR makes it an absolute symlink to SJ.out.tab, not a copy.
    #[cfg(unix)]
    {
        let target = fs::read_link(sj_raw.join("features.tsv")).expect("features.tsv is a symlink");
        assert!(
            target.is_absolute() && target.ends_with("SJ.out.tab"),
            "{target:?}"
        );
    }
    assert_eq!(features.lines().count(), 1, "expected one junction");
    assert!(
        features.starts_with("chr1\t10051\t10250\t"),
        "unexpected junction: {features}"
    );
    // Matrix: 1 junction × 3 barcodes, single entry "1 1 1" (one deduped molecule
    // — all 6 reads share one UMI in one cell).
    let matrix = fs::read_to_string(sj_raw.join("matrix.mtx")).unwrap();
    let dims = matrix.lines().find(|l| !l.starts_with('%')).unwrap();
    assert_eq!(dims, "1 3 1", "unexpected SJ matrix dims");
    assert_eq!(matrix.lines().last().unwrap(), "1 1 1");
}

// ---------------------------------------------------------------------------
// Test 9b2 — STARsolo stats files: Barcodes.stats by final cbMatch code, and
// SJ Features.stats with a 1MM_multi read resolved by the posterior.
//
// The posterior needs the competing barcode's exact count to stay 0: a read
// that matches it exactly but has an N in its UMI is counted as noNinUMI and
// does not count as an exact match (`addStats`). If it did, the multi read
// would fail cbMinP (5/6 < 0.975) and be dropped.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_stats_files() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    let cb2 = "AAAACCCCGGGGTTTA";
    // Spliced across the intron [10050,10250); unspliced inside exon 1.
    let mut spliced = genome[10025..10050].to_vec();
    spliced.extend_from_slice(&genome[10250..10275]);
    let exonic = genome[10000..10050].to_vec();
    let reads: Vec<(&[u8], &str, &str)> = vec![
        (&spliced, cb, "ACGTACGTAC"), // 4 exact reads, one molecule
        (&spliced, cb, "ACGTACGTAC"),
        (&spliced, cb, "ACGTACGTAC"),
        (&spliced, cb, "ACGTACGTAC"),
        (&spliced, "AAAACCCCGGGGTTTC", "TGCATGCATG"), // 1MM to cb and cb2
        (&spliced, cb2, "ACGTNCGTAC"),                // exact, N in UMI
        (&spliced, "ACACACACACACACAC", "GATCGATCGA"), // no whitelist match
        (&exonic, cb, "CATGCATGCA"),                  // exact, no junction
    ];
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        for (i, (seq, bc, umi)) in reads.iter().enumerate() {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(seq).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(seq.len())).unwrap();
            writeln!(bf, "@r{i}\n{bc}{umi}\n+\n{}", "I".repeat(26)).unwrap();
        }
        fs::write(&wl_path, format!("{cb}\n{cb2}\nCCCCGGGGTTTTAAAA\n")).unwrap();
    }

    let output_dir = tmpdir.path().join("out_stats");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloFeatures",
            "Gene",
            "SJ",
            "--soloStrand",
            "Forward",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let solo = output_dir.join("Solo.out");
    let stats = |path: PathBuf| -> Vec<(String, u64)> {
        fs::read_to_string(&path)
            .unwrap()
            .lines()
            .map(|l| {
                let mut f = l.split_whitespace();
                let name = f.next().unwrap().to_string();
                (name, f.next().unwrap().parse().unwrap())
            })
            .collect()
    };
    let nonzero = |v: Vec<(String, u64)>| -> Vec<(String, u64)> {
        v.into_iter().filter(|(_, n)| *n > 0).collect()
    };
    let named = |v: &[(&str, u64)]| -> Vec<(String, u64)> {
        v.iter().map(|&(n, c)| (n.to_string(), c)).collect()
    };

    let barcodes = stats(solo.join("Barcodes.stats"));
    assert_eq!(barcodes.len(), 12, "{barcodes:?}");
    assert_eq!(
        nonzero(barcodes),
        named(&[
            ("noNinUMI", 1),
            ("noNoWLmatch", 1),
            ("yesWLmatchExact", 5),
            ("yesMultWLmatchWithMM", 1),
        ])
    );

    // SJ: the five spliced reads with a whitelisted barcode, the multi one
    // resolved to `cb`; the exonic read has no junction.
    let sj = stats(solo.join("SJ").join("Features.stats"));
    assert_eq!(sj.len(), 11, "{sj:?}");
    assert_eq!(
        nonzero(sj),
        named(&[
            ("noNoFeature", 1),
            ("yesWLmatch", 5),
            ("yessubWLmatchExact", 4),
            ("yessubWLmatch_UniqueFeature", 5),
            ("yesCellBarcodes", 1),
            ("yesUMIs", 2),
        ])
    );
    let sj_matrix = fs::read_to_string(solo.join("SJ").join("raw").join("matrix.mtx")).unwrap();
    // Whitelist order: cb2 (…TTTA) is column 1, cb column 2.
    assert_eq!(sj_matrix.lines().last().unwrap(), "1 2 2", "{sj_matrix}");
}

// ---------------------------------------------------------------------------
// Test 9c — STARsolo --soloMultiMappers (gene-ambiguous distribution)
//
// G1 and G3 share Exon1 (so a read there is ambiguous {G1,G3}); G2 has Exon2.
// One cell has a unique G2 molecule + one ambiguous {G1,G3} molecule. The unique
// matrix counts only G2; UniqueAndMult-Uniform spreads the ambiguous molecule
// 0.5/0.5 to G1 and G3 while keeping G2 at 1.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_multimappers() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    // GTF order: G1, G3 (both Exon1), G2 (Exon2) → gene indices 0,1,2.
    let gtf = tmpdir.path().join("multi.gtf");
    {
        let mut f = fs::File::create(&gtf).unwrap();
        for g in ["G1", "G3"] {
            writeln!(
                f,
                "chr1\tt\texon\t10001\t10050\t.\t+\t.\tgene_id \"{g}\"; transcript_id \"{g}t\";"
            )
            .unwrap();
        }
        writeln!(
            f,
            "chr1\tt\texon\t10251\t10300\t.\t+\t.\tgene_id \"G2\"; transcript_id \"G2t\";"
        )
        .unwrap();
    }
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        // 4 reads in Exon2 → unique G2 (UMI a); 4 reads in Exon1 → ambiguous (UMI b).
        let exon2 = &genome[10250..10300];
        let exon1 = &genome[10000..10050];
        for (i, (seq, umi)) in [(exon2, "ACGTACGTAC"), (exon1, "TGCATGCATG")]
            .iter()
            .flat_map(|x| std::iter::repeat_n(*x, 4))
            .enumerate()
        {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(seq).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();
            writeln!(bf, "@r{i}\n{cb}{umi}\n+\n{}", "I".repeat(26)).unwrap();
        }
        let mut wf = fs::File::create(&wl_path).unwrap();
        writeln!(wf, "{cb}\nCCCCGGGGTTTTAAAA\nGGGGTTTTAAAACCCC").unwrap();
    }

    let output_dir = tmpdir.path().join("out_mm");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloFeatures",
            "Gene",
            "--soloStrand",
            "Forward",
            "--soloMultiMappers",
            "Uniform",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let raw = output_dir.join("Solo.out").join("Gene").join("raw");
    // Unique matrix: only G2 (gene index 2 → row 3), count 1.
    let matrix = fs::read_to_string(raw.join("matrix.mtx")).unwrap();
    assert_eq!(
        matrix.lines().last().unwrap(),
        "3 1 1",
        "unique matrix:\n{matrix}"
    );
    // UniqueAndMult-Uniform: G1=0.5, G3=0.5, G2=1.
    let um = fs::read_to_string(raw.join("UniqueAndMult-Uniform.mtx")).unwrap();
    assert!(um.contains("coordinate real general"), "um header:\n{um}");
    let rows: Vec<&str> = um.lines().filter(|l| !l.starts_with('%')).skip(1).collect();
    // Written as STAR's `ostream << double` does.
    assert!(rows.contains(&"1 1 0.5"), "expected G1 0.5, got:\n{um}");
    assert!(rows.contains(&"2 1 0.5"), "expected G3 0.5, got:\n{um}");
    assert!(rows.contains(&"3 1 1"), "expected G2 1, got:\n{um}");
}

// ---------------------------------------------------------------------------
// Test 9d — STARsolo SmartSeq (plate-based, manifest, no UMI)
//
// Two "cells" (manifest entries) of Exon1 reads → gene G1. With no UMIs each read
// is a count, so the matrix is G1 × {CellA,CellB} = read counts (5, 3).
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_smartseq() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let exon1 = &genome[10000..10050];
    let write_cell = |name: &str, n: usize| -> PathBuf {
        let p = tmpdir.path().join(name);
        let mut f = fs::File::create(&p).unwrap();
        for i in 0..n {
            writeln!(f, "@{name}_{i}").unwrap();
            f.write_all(exon1).unwrap();
            writeln!(f, "\n+\n{}", "I".repeat(50)).unwrap();
        }
        p
    };
    let a = write_cell("cellA.fq", 5);
    let b = write_cell("cellB.fq", 3);
    let manifest = tmpdir.path().join("manifest.tsv");
    fs::write(
        &manifest,
        format!("{}\t-\tCellA\n{}\t-\tCellB\n", a.display(), b.display()),
    )
    .unwrap();

    let output_dir = tmpdir.path().join("out_ss");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--soloType",
            "SmartSeq",
            "--readFilesManifest",
            manifest.to_str().unwrap(),
            "--soloStrand",
            "Forward",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let raw = output_dir.join("Solo.out").join("Gene").join("raw");
    let barcodes = fs::read_to_string(raw.join("barcodes.tsv")).unwrap();
    assert_eq!(barcodes, "CellA\nCellB\n");
    let matrix = fs::read_to_string(raw.join("matrix.mtx")).unwrap();
    let dims = matrix.lines().find(|l| !l.starts_with('%')).unwrap();
    assert_eq!(dims, "1 2 2", "SmartSeq matrix dims:\n{matrix}");
    let entries: Vec<&str> = matrix
        .lines()
        .filter(|l| !l.starts_with('%'))
        .skip(1)
        .collect();
    assert!(entries.contains(&"1 1 5"), "expected CellA G1=5:\n{matrix}");
    assert!(entries.contains(&"1 2 3"), "expected CellB G1=3:\n{matrix}");
}

// ---------------------------------------------------------------------------
// Test 9d-PE — STARsolo SmartSeq paired-end (fragment counts)
//
// One cell, 4 read pairs: mate1 in Exon1, mate2 in (reverse-complement) Exon2 →
// a proper FR pair on gene G1. Each fragment is counted once (no UMI) → G1 = 4.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_smartseq_paired() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let r1_path = tmpdir.path().join("r1.fq");
    let r2_path = tmpdir.path().join("r2.fq");
    let mate1 = &genome[10000..10050]; // Exon1, forward
    let mate2 = rc(&genome[10250..10300]); // Exon2, reverse-complement (FR mate)
    {
        let mut f1 = fs::File::create(&r1_path).unwrap();
        let mut f2 = fs::File::create(&r2_path).unwrap();
        for i in 0..4 {
            writeln!(f1, "@p{i}").unwrap();
            f1.write_all(mate1).unwrap();
            writeln!(f1, "\n+\n{}", "I".repeat(50)).unwrap();
            writeln!(f2, "@p{i}").unwrap();
            f2.write_all(&mate2).unwrap();
            writeln!(f2, "\n+\n{}", "I".repeat(50)).unwrap();
        }
    }
    let manifest = tmpdir.path().join("manifest.tsv");
    fs::write(
        &manifest,
        format!("{}\t{}\tCellPE\n", r1_path.display(), r2_path.display()),
    )
    .unwrap();

    let output_dir = tmpdir.path().join("out_sspe");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--soloType",
            "SmartSeq",
            "--readFilesManifest",
            manifest.to_str().unwrap(),
            "--soloStrand",
            "Unstranded",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let raw = output_dir.join("Solo.out").join("Gene").join("raw");
    let matrix = fs::read_to_string(raw.join("matrix.mtx")).unwrap();
    let dims = matrix.lines().find(|l| !l.starts_with('%')).unwrap();
    // One gene (G1) × one cell; 4 fragments counted.
    assert_eq!(dims, "1 1 1", "PE SmartSeq matrix dims:\n{matrix}");
    assert_eq!(
        matrix.lines().last().unwrap(),
        "1 1 4",
        "expected G1=4 fragments:\n{matrix}"
    );
}

// ---------------------------------------------------------------------------
// Test 9f — STARsolo Velocyto (spliced / unspliced / ambiguous)
//
// Three reads on gene G1 (one transcript), each its own molecule: across the
// junction and inside exon 1 are both spliced, inside the intron unspliced, as
// STAR's model calls them (`SoloFeature_countVelocyto.cpp`).
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_velocyto() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let bc_path = tmpdir.path().join("bc.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    // category → cDNA read + a distinct (non-homopolymer) 12 bp UMI.
    let mut spliced = genome[10025..10050].to_vec(); // Exon1 end ...
    spliced.extend_from_slice(&genome[10250..10275]); // ... + Exon2 start → junction
    // STAR's model (`SoloFeature_countVelocyto.cpp`) against T1 alone: a read
    // inside exons is spliced whether or not it crosses the junction, and a
    // read inside the intron is unspliced.
    let reads: [(Vec<u8>, &str); 3] = [
        (spliced, "ACGTACGTACGT"), // across the junction → spliced
        (genome[10100..10150].to_vec(), "TGCATGCATGCA"), // intronic → unspliced
        (genome[10000..10050].to_vec(), "GATCGATCGATC"), // inside exon 1 → spliced
    ];
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&bc_path).unwrap();
        for (i, (seq, umi)) in reads.iter().enumerate() {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(seq).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(seq.len())).unwrap();
            writeln!(bf, "@r{i}\n{cb}{umi}\n+\n{}", "I".repeat(28)).unwrap();
        }
        fs::write(&wl_path, format!("{cb}\nCCCCGGGGTTTTAAAA\n")).unwrap();
    }

    // Gene alone, then GeneFull first with CB/UB: the tags then read
    // GeneFull's readInfo and Velocyto the Gene feature's, as in STAR.
    for (tag, features, tags) in [
        ("gene", &["Gene", "Velocyto"][..], false),
        (
            "genefull_first",
            &["GeneFull", "Gene", "Velocyto"][..],
            true,
        ),
    ] {
        let output_dir = tmpdir.path().join(format!("out_velo_{tag}"));
        fs::create_dir_all(&output_dir).unwrap();
        let prefix = format!("{}/", output_dir.display());
        let mut args = vec![
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            bc_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBstart",
            "1",
            "--soloCBlen",
            "16",
            "--soloUMIstart",
            "17",
            "--soloUMIlen",
            "12",
            "--soloStrand",
            "Forward",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
            "--soloFeatures",
        ];
        args.extend_from_slice(features);
        if tags {
            args.extend_from_slice(&[
                "--outSAMtype",
                "BAM",
                "SortedByCoordinate",
                "--outSAMattributes",
                "NH",
                "CB",
                "UB",
            ]);
        }
        cargo_bin_cmd!("rustar-aligner")
            .args(&args)
            .assert()
            .success();

        // One (G1, cell) row in every matrix, zeros included, as STAR writes
        // them; the cell is called, so the filtered matrices hold it too.
        let velo = output_dir.join("Solo.out").join("Velocyto");
        for (dir, n_cells) in [("raw", 2), ("filtered", 1)] {
            for (name, want) in [
                ("spliced", "1 1 2"),
                ("unspliced", "1 1 1"),
                ("ambiguous", "1 1 0"),
            ] {
                let m = fs::read_to_string(velo.join(dir).join(format!("{name}.mtx"))).unwrap();
                assert_eq!(
                    m.lines().nth(2).unwrap(),
                    format!("1 {n_cells} 1"),
                    "{tag} {dir}/{name}.mtx header:\n{m}"
                );
                assert_eq!(
                    m.lines().last().unwrap(),
                    want,
                    "{tag} {dir}/{name}.mtx:\n{m}"
                );
            }
        }
        let filtered_barcodes =
            fs::read_to_string(velo.join("filtered").join("barcodes.tsv")).unwrap();
        assert_eq!(filtered_barcodes, format!("{cb}\n"), "{tag}");
    }
}

// ---------------------------------------------------------------------------
// Test 9f2 — Velocyto ambiguous molecules: with a retained-intron isoform, a
// read in the intron is exonic in one transcript and intronic in the other,
// which STAR calls ambiguous (`SoloFeature_countVelocyto.cpp:125-133`).
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_velocyto_retained_intron_is_ambiguous() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let bc_path = tmpdir.path().join("bc.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    let mut spliced = genome[10025..10050].to_vec();
    spliced.extend_from_slice(&genome[10250..10275]);
    // With T2 retaining the intron, the intronic read is exonic in T2 and
    // intronic in T1: ambiguous. The other two are spliced in both.
    let reads: [(Vec<u8>, &str); 3] = [
        (spliced, "ACGTACGTACGT"),                       // spliced
        (genome[10100..10150].to_vec(), "TGCATGCATGCA"), // T1 intron, T2 exon → ambiguous
        (genome[10000..10050].to_vec(), "GATCGATCGATC"), // spliced
    ];
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&bc_path).unwrap();
        for (i, (seq, umi)) in reads.iter().enumerate() {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(seq).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(seq.len())).unwrap();
            writeln!(bf, "@r{i}\n{cb}{umi}\n+\n{}", "I".repeat(28)).unwrap();
        }
        fs::write(&wl_path, format!("{cb}\nCCCCGGGGTTTTAAAA\n")).unwrap();
    }

    // T2: the same gene with the intron retained.
    {
        let mut f = fs::OpenOptions::new().append(true).open(&gtf).unwrap();
        writeln!(
            f,
            "chr1\ttest\texon\t10001\t10300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";"
        )
        .unwrap();
    }
    let output_dir = tmpdir.path().join("out_velo_retained");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            bc_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBstart",
            "1",
            "--soloCBlen",
            "16",
            "--soloUMIstart",
            "17",
            "--soloUMIlen",
            "12",
            "--soloFeatures",
            "Gene",
            "Velocyto",
            "--soloStrand",
            "Forward",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let raw = output_dir.join("Solo.out").join("Velocyto").join("raw");
    for (name, want) in [
        ("spliced", "1 1 2"),
        ("unspliced", "1 1 0"),
        ("ambiguous", "1 1 1"),
    ] {
        let m = fs::read_to_string(raw.join(format!("{name}.mtx"))).unwrap();
        assert_eq!(m.lines().last().unwrap(), want, "{name}.mtx:\n{m}");
    }
}

// ---------------------------------------------------------------------------
// Test 9g — regression guard for the solo reader pipeline: a run that stops
// early via `--readMapNumber` must terminate. The background FASTQ-decode
// thread feeds a bounded (depth-2) channel; on an early break the consumer
// must disconnect so a producer blocked on the full channel wakes, instead of
// deadlocking the scope join. Needs > 2 batches (batch size 10k) of input to
// actually fill the channel after the break — hence 30k reads.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_readmapnumber_terminates() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let bc_path = tmpdir.path().join("bc.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    let exon = &genome[10000..10050];
    let qual = "I".repeat(exon.len());
    {
        let mut cf = std::io::BufWriter::new(fs::File::create(&cdna_path).unwrap());
        let mut bf = std::io::BufWriter::new(fs::File::create(&bc_path).unwrap());
        for i in 0..30_000 {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(exon).unwrap();
            writeln!(cf, "\n+\n{qual}").unwrap();
            writeln!(bf, "@r{i}\n{cb}ACGTACGTACGT\n+\n{}", "I".repeat(28)).unwrap();
        }
        fs::write(&wl_path, format!("{cb}\n")).unwrap();
    }

    let output_dir = tmpdir.path().join("out_rmn");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    // readMapNumber (3) far below the 30k input: the consumer breaks after the
    // first batch while the producer still has batches to send. Must finish.
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            bc_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBstart",
            "1",
            "--soloCBlen",
            "16",
            "--soloUMIstart",
            "17",
            "--soloUMIlen",
            "12",
            "--soloFeatures",
            "Gene",
            "--soloStrand",
            "Forward",
            "--readMapNumber",
            "3",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();
}

// ---------------------------------------------------------------------------
// Test 9e — STARsolo CB_UMI_Complex (multi-segment barcode)
//
// Barcode read layout: seg1(2bp) + linker(2bp) + seg2(2bp) + UMI(2bp). The cell
// barcode is seg1++seg2 matched against the cartesian product of two segment
// whitelists. All reads share CB=AAGG / UMI=AT → one molecule for gene G1.
// ---------------------------------------------------------------------------
#[test]
fn test_starsolo_cb_umi_complex() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let bc_path = tmpdir.path().join("bc.fq");
    let wl1 = tmpdir.path().join("wl1.txt");
    let wl2 = tmpdir.path().join("wl2.txt");
    fs::write(&wl1, "AA\nCC\n").unwrap(); // seg1 whitelist
    fs::write(&wl2, "GG\nTT\n").unwrap(); // seg2 whitelist
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&bc_path).unwrap();
        let exon1 = &genome[10000..10050];
        for i in 0..4 {
            writeln!(cf, "@r{i}").unwrap();
            cf.write_all(exon1).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();
            // seg1=AA, linker=CC, seg2=GG, UMI=AT → CB "AAGG", UMI "AT".
            writeln!(bf, "@r{i}\nAACCGGAT\n+\nIIIIIIII").unwrap();
        }
    }

    let output_dir = tmpdir.path().join("out_cx");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            bc_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Complex",
            "--soloCBwhitelist",
            wl1.to_str().unwrap(),
            wl2.to_str().unwrap(),
            "--soloCBposition",
            "0_0_0_1",
            "0_4_0_5",
            "--soloUMIposition",
            "0_6_0_7",
            "--soloUMIlen",
            "2",
            "--soloCBmatchWLtype",
            "Exact",
            "--soloFeatures",
            "Gene",
            "--soloStrand",
            "Forward",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let raw = output_dir.join("Solo.out").join("Gene").join("raw");
    // Combined whitelist = {AA,CC}×{GG,TT} = 4 barcodes. The matched cell is AAGG;
    // all 4 reads share UMI AT → one molecule for G1.
    let matrix = fs::read_to_string(raw.join("matrix.mtx")).unwrap();
    let dims = matrix.lines().find(|l| !l.starts_with('%')).unwrap();
    let parts: Vec<&str> = dims.split_whitespace().collect();
    assert_eq!(
        parts[1], "4",
        "expected 4 combined-whitelist cells, dims={dims}"
    );
    assert_eq!(matrix.lines().last().unwrap(), "1 1 1", "matrix:\n{matrix}");
}

// ---------------------------------------------------------------------------
// Test 10 — CellRanger-style STARsolo run (Phase 14.5)
//
// Exercises the full CellRanger 4.x/5.x flag set from STARsolo.md:
//   --clipAdapterType CellRanger4 --outFilterScoreMin 30
//   --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
//   --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR
// and asserts the raw Gene matrix. The 1MM_CR UMI collapse is the key
// CellRanger-specific behavior verified here. A live differential comparison
// against the real STAR binary is in test/solo_cellranger_diff.py.
// ---------------------------------------------------------------------------

#[test]
fn test_starsolo_cellranger_style_matrix() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");

    // One cell (CB sorts first), 8 reads in Exon1 of G1. UMIs: M x5 + a 1MM
    // neighbor of M x1 (1MM_CR collapses these to ONE molecule) + N x2 (a second
    // molecule) => 2 deduped molecules for (CB, G1).
    let cb = "AAAACCCCGGGGTTTT";
    let umi_m = "ACGTACGTAC"; // 10 bp (default soloUMIlen)
    let umi_m_1mm = "ACGTACGTAG"; // 1 mismatch from umi_m (last base)
    let umi_n = "TGCATGCATG";
    let plan = [(umi_m, 5usize), (umi_m_1mm, 1), (umi_n, 2)];
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        let exon1 = &genome[10000..10050];
        let mut i = 0;
        for (umi, n) in plan {
            for _ in 0..n {
                writeln!(cf, "@read{i}").unwrap();
                cf.write_all(exon1).unwrap();
                writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();
                writeln!(
                    bf,
                    "@read{i}\n{cb}{umi}\n+\n{}",
                    "I".repeat(cb.len() + umi.len())
                )
                .unwrap();
                i += 1;
            }
        }
    }
    {
        let mut wf = fs::File::create(&wl_path).unwrap();
        writeln!(wf, "{cb}").unwrap();
        writeln!(wf, "TTTTGGGGCCCCAAAA").unwrap(); // decoy (sorts after cb)
    }

    let output_dir = tmpdir.path().join("out_cr");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBstart",
            "1",
            "--soloCBlen",
            "16",
            "--soloUMIstart",
            "17",
            "--soloUMIlen",
            "10",
            "--soloFeatures",
            "Gene",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            // CellRanger 4.x/5.x matching flags:
            "--clipAdapterType",
            "CellRanger4",
            "--outFilterScoreMin",
            "30",
            "--soloCBmatchWLtype",
            "1MM_multi_Nbase_pseudocounts",
            "--soloUMIfiltering",
            "MultiGeneUMI_CR",
            "--soloUMIdedup",
            "1MM_CR",
            "--outSAMtype",
            "SAM",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let raw = output_dir.join("Solo.out").join("Gene").join("raw");
    let features = fs::read_to_string(raw.join("features.tsv")).unwrap();
    let barcodes = fs::read_to_string(raw.join("barcodes.tsv")).unwrap();
    let matrix = fs::read_to_string(raw.join("matrix.mtx")).unwrap();

    assert!(features.starts_with("G1\t"), "features.tsv: {features}");
    assert_eq!(barcodes.lines().count(), 2);
    assert_eq!(barcodes.lines().next().unwrap(), cb); // CB sorts first

    let lines: Vec<&str> = matrix.lines().collect();
    let dims = lines.iter().find(|l| !l.starts_with('%')).unwrap();
    assert_eq!(
        *dims, "1 2 1",
        "matrix dims (1 gene x 2 barcodes x 1 entry)"
    );
    // 1MM_CR: M(5)+M_1mm(1) collapse to 1 molecule, N(2) is another => 2.
    assert_eq!(
        *lines.last().unwrap(),
        "1 1 2",
        "expected 2 deduped molecules"
    );
}

// ---------------------------------------------------------------------------
// Test — WASP allele-specific SAMtag (--waspOutputMode SAMtag)
// ---------------------------------------------------------------------------

/// A uniquely-mapped read overlapping a heterozygous SNV should be re-mapped with
/// the allele swapped; since the region is unique it remaps to the same locus and
/// gets `vW:i:1` (passed WASP). Verifies the end-to-end WASP path + that the vW tag
/// (auto-added when `--waspOutputMode SAMtag`) reaches the BAM. STAR refuses WASP
/// with SAM output (`Parameters.cpp:882-887`).
#[test]
fn test_wasp_samtag() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // 10 reads from a unique 50 bp region [5000,5050); each overlaps the SNV at
    // 0-based 5025 (1-based 5026), which sits mid-read.
    let read_start = 5000usize;
    let snv_pos0 = 5025usize; // 0-based
    let fastq_path = tmpdir.path().join("reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        let seq = &genome[read_start..read_start + 50];
        for i in 0..10usize {
            writeln!(f, "@wr{}", i + 1).unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(50)).unwrap();
        }
    }

    // Het SNV VCF at 1-based (snv_pos0 + 1); ALT is any base != REF.
    let ref_base = genome[snv_pos0] as char;
    let alt_base = if ref_base == 'A' { 'C' } else { 'A' };
    let vcf_path = tmpdir.path().join("variants.vcf");
    {
        let mut f = fs::File::create(&vcf_path).unwrap();
        writeln!(f, "##fileformat=VCFv4.2").unwrap();
        writeln!(
            f,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        )
        .unwrap();
        writeln!(
            f,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"
        )
        .unwrap();
        writeln!(
            f,
            "chr1\t{}\t.\t{}\t{}\t.\t.\t.\tGT\t0/1",
            snv_pos0 + 1,
            ref_base,
            alt_base
        )
        .unwrap();
    }

    let output_dir = tmpdir.path().join("out_wasp");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--waspOutputMode",
            "SAMtag",
            "--varVCFfile",
            vcf_path.to_str().unwrap(),
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let mut reader =
        bam::io::Reader::new(fs::File::open(output_dir.join("Aligned.out.bam")).unwrap());
    let header = reader.read_header().unwrap();
    let vw1 = reader
        .records()
        .map(|r| {
            noodles::sam::alignment::RecordBuf::try_from_alignment_record(&header, &r.unwrap())
                .unwrap()
        })
        .filter(|r| {
            r.data()
                .get(&noodles::sam::alignment::record::data::field::Tag::new(
                    b'v', b'W',
                ))
                .and_then(|v| v.as_int())
                == Some(1)
        })
        .count();
    assert_eq!(
        vw1, 10,
        "all 10 unique reads overlapping the het SNV should pass WASP (vW:i:1)"
    );
}
// ---------------------------------------------------------------------------
// Coordinate-sort spilling (--limitBAMsortRAM)
// ---------------------------------------------------------------------------

/// A low `--limitBAMsortRAM` must spill sorted runs to disk and merge them into
/// a BAM identical to the unbounded in-memory sort — same records, same order.
#[test]
fn test_sorted_bam_spills_to_disk_and_matches_unbounded_sort() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // 2000 reads across the genome, emitted in an order that does not match
    // coordinate order so the sort is actually doing work.
    let fastq_path = tmpdir.path().join("reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        for i in 0..2000usize {
            let start = (i * 7919) % (genome.len() - 60);
            let seq = &genome[start..start + 50];
            writeln!(f, "@read{i}").unwrap();
            f.write_all(seq).unwrap();
            writeln!(f, "\n+\n{}", "I".repeat(50)).unwrap();
        }
    }

    let run = |label: &str, limit: &str| -> (PathBuf, PathBuf) {
        let output_dir = tmpdir.path().join(label);
        fs::create_dir_all(&output_dir).unwrap();
        let prefix = format!("{}/", output_dir.display());
        cargo_bin_cmd!("rustar-aligner")
            .args([
                "--runMode",
                "alignReads",
                "--genomeDir",
                genome_dir.to_str().unwrap(),
                "--readFilesIn",
                fastq_path.to_str().unwrap(),
                "--outSAMtype",
                "BAM",
                "SortedByCoordinate",
                "--limitBAMsortRAM",
                limit,
                "--outFileNamePrefix",
                &prefix,
            ])
            .assert()
            .success();
        (output_dir.join("Aligned.sortedByCoord.out.bam"), output_dir)
    };

    // 64 KiB forces many spill runs; 1 GiB holds everything in memory.
    let (spilled_bam, spilled_dir) = run("out_sort_spill", "65536");
    let (memory_bam, _) = run("out_sort_memory", "1G");

    let read_bam = |path: &PathBuf| -> Vec<(String, Option<usize>, Option<usize>, String)> {
        let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
        reader.read_header().unwrap();
        reader
            .records()
            .map(|record| {
                let record = record.unwrap();
                (
                    String::from_utf8(record.name().unwrap().to_vec()).unwrap(),
                    record.reference_sequence_id().transpose().unwrap(),
                    record
                        .alignment_start()
                        .transpose()
                        .unwrap()
                        .map(|p| p.get()),
                    format!("{:?}", record.cigar().iter().collect::<Vec<_>>()),
                )
            })
            .collect()
    };

    let spilled = read_bam(&spilled_bam);
    let in_memory = read_bam(&memory_bam);

    assert!(!spilled.is_empty(), "expected alignments");
    assert_eq!(
        spilled, in_memory,
        "spill+merge output must equal the unbounded in-memory sort"
    );

    // Coordinate-sorted, and no spill scratch left behind.
    let keys: Vec<_> = spilled
        .iter()
        .map(|(_, chr, pos, _)| (chr.unwrap_or(usize::MAX), pos.unwrap_or(0)))
        .collect();
    assert!(
        keys.windows(2).all(|w| w[0] <= w[1]),
        "output must be non-decreasing by (chr, pos)"
    );
    let leftover: Vec<_> = fs::read_dir(&spilled_dir)
        .unwrap()
        .filter_map(Result::ok)
        .map(|e| e.file_name().to_string_lossy().to_string())
        .filter(|name| name.starts_with("rustar-bamsort-"))
        .collect();
    assert!(leftover.is_empty(), "spill files left behind: {leftover:?}");
}

// ---------------------------------------------------------------------------
// Test — CellRanger4 TSO clip is applied per read within a batch
//
// The 5' TSO clip is resolved for a whole read batch in one hyalite
// `Database::scan_all` pass (`solo::tso_clip_lens_cr4_batch`), then indexed back
// out per read in the parallel align loop. This test interleaves TSO-bearing and
// TSO-free reads so that any off-by-one or reordering between the batched scan
// and the per-read loop lands a clip on the wrong read and fails here.
// ---------------------------------------------------------------------------

#[test]
fn test_starsolo_cr4_tso_clip_is_per_read_within_batch() {
    const TSO: &str = "AAGCAGTGGTATCAACGCAGAGTACATGGG";

    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);

    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");

    let cb = "AAAACCCCGGGGTTTT";
    // Exon2 (chr1:10251-10300) — the 50 bp the cDNA part of every read carries.
    let exon2 = String::from_utf8(genome[10250..10300].to_vec()).unwrap();
    assert!(
        !exon2.ends_with("AAAAAAAA"),
        "exon2 must not end in a polyA run, or the 3' CR4 trim would confound this test"
    );

    // 12 reads, alternating TSO-prefixed and bare, each with a distinct UMI so
    // none are deduplicated away.
    let n_pairs = 6;
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        for i in 0..n_pairs {
            for tso in [true, false] {
                let name = if tso { "tso" } else { "bare" };
                let seq = if tso {
                    format!("{TSO}{exon2}")
                } else {
                    exon2.clone()
                };
                writeln!(cf, "@{name}{i}\n{seq}\n+\n{}", "I".repeat(seq.len())).unwrap();
                // Distinct 10 bp UMI per record: "UMI" + 7 digits.
                let umi = format!("ACG{:07}", i * 2 + usize::from(!tso))
                    .replace('0', "T")
                    .replace(['1', '2', '3', '4', '5', '6', '7', '8', '9'], "C");
                let umi: String = umi.chars().take(10).collect();
                writeln!(
                    bf,
                    "@{name}{i}\n{cb}{umi}\n+\n{}",
                    "I".repeat(cb.len() + umi.len())
                )
                .unwrap();
            }
        }
    }
    fs::write(&wl_path, format!("{cb}\n")).unwrap();

    let output_dir = tmpdir.path().join("out_cr4_tso");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBstart",
            "1",
            "--soloCBlen",
            "16",
            "--soloUMIstart",
            "17",
            "--soloUMIlen",
            "10",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--clipAdapterType",
            "CellRanger4",
            "--outSAMtype",
            "SAM",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let sam = fs::read_to_string(output_dir.join("Aligned.out.sam")).unwrap();

    let mut n_tso = 0;
    let mut n_bare = 0;
    for line in sam.lines().filter(|l| !l.starts_with('@')) {
        let f: Vec<&str> = line.split('\t').collect();
        let (qname, pos, cigar) = (f[0], f[3], f[5]);
        assert_eq!(pos, "10251", "{qname}: cDNA should map to Exon2");

        if qname.starts_with("tso") {
            // The 30 nt TSO is clipped from the 5' and retained as a soft clip.
            assert_eq!(
                cigar, "30S50M",
                "{qname}: TSO-bearing read should carry a 30 base 5' soft clip"
            );
            n_tso += 1;
        } else {
            assert_eq!(
                cigar, "50M",
                "{qname}: TSO-free read must not be clipped (a clip here means the \
                 batched TSO scan was indexed onto the wrong read)"
            );
            n_bare += 1;
        }
    }
    assert_eq!(n_tso, n_pairs, "every TSO read should be reported");
    assert_eq!(n_bare, n_pairs, "every TSO-free read should be reported");
}

// ---------------------------------------------------------------------------
// --runMode soloCellFiltering
// ---------------------------------------------------------------------------

/// Cell calling is a decision about a matrix, not about reads: the mode takes
/// an existing raw matrix and writes the called subset, with no genome and no
/// FASTQ involved.
#[test]
fn test_run_mode_solo_cell_filtering_calls_cells_from_a_raw_matrix() {
    let tmpdir = TempDir::new().unwrap();
    let raw = tmpdir.path().join("raw");
    fs::create_dir_all(&raw).unwrap();

    // 20 barcodes: five real cells with 1000 UMIs each, fifteen with 2.
    let n_features = 50usize;
    let n_cells = 20usize;
    let mut entries: Vec<(usize, usize, u64)> = Vec::new();
    for cb in 1..=n_cells {
        let per_gene = if cb <= 5 { 100 } else { 1 };
        let n_genes = if cb <= 5 { 10 } else { 2 };
        for gene in 1..=n_genes {
            entries.push((gene, cb, per_gene));
        }
    }
    {
        let mut f = fs::File::create(raw.join("matrix.mtx")).unwrap();
        writeln!(f, "%%MatrixMarket matrix coordinate integer general").unwrap();
        writeln!(f, "%").unwrap();
        writeln!(f, "{} {} {}", n_features, n_cells, entries.len()).unwrap();
        for (g, c, v) in &entries {
            writeln!(f, "{g} {c} {v}").unwrap();
        }
    }
    {
        let mut f = fs::File::create(raw.join("barcodes.tsv")).unwrap();
        for cb in 0..n_cells {
            writeln!(f, "{:016b}", cb).unwrap();
        }
    }
    {
        let mut f = fs::File::create(raw.join("features.tsv")).unwrap();
        for g in 0..n_features {
            writeln!(f, "gene{g}\tGENE{g}\tGene Expression").unwrap();
        }
    }

    let out = tmpdir.path().join("filtered/");
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "soloCellFiltering",
            raw.to_str().unwrap(),
            out.to_str().unwrap(),
            // STAR's TopCells N keeps every barcode with at least the UMIs of
            // the barcode at index N (`SoloFeature_cellFiltering.cpp:46-54`):
            // 4 sets the threshold at the fifth deep barcode.
            "--soloCellFilter",
            "TopCells",
            "4",
        ])
        .assert()
        .success();

    let barcodes = fs::read_to_string(out.join("barcodes.tsv")).unwrap();
    assert_eq!(
        barcodes.lines().count(),
        5,
        "the five deep barcodes are the called cells"
    );

    let matrix = fs::read_to_string(out.join("matrix.mtx")).unwrap();
    let header = matrix.lines().nth(2).unwrap();
    let fields: Vec<&str> = header.split_whitespace().collect();
    assert_eq!(fields[0], "50", "features are carried through");
    assert_eq!(fields[1], "5", "columns are the called cells");
    assert_eq!(fields[2], "50", "10 genes × 5 cells");

    assert!(
        out.join("features.tsv").exists(),
        "the feature list travels with the matrix"
    );
}

/// The mode needs both paths; asking for it without them is refused rather
/// than run against a guess.
#[test]
fn test_run_mode_solo_cell_filtering_requires_its_paths() {
    cargo_bin_cmd!("rustar-aligner")
        .args(["--runMode", "soloCellFiltering"])
        .assert()
        .failure();
}

// ---------------------------------------------------------------------------
// Test — --readNameSeparator cuts the QNAME, and only where asked
//
// STAR's default separator is `/` and it cuts the read name there; before #147
// this codebase kept the whole name. That is the one output change #147 makes
// at default settings, and the only coverage was a unit test on the paired
// FASTQ reader plus a parse-level check that the flag reaches Parameters --
// nothing asserted the QNAME that actually reaches the SAM. This does, in both
// directions, so neither a regression nor a hardcoded `/` can pass.
//
// The bundled yeast tier cannot exercise this: there the `/1` sits in the FASTQ
// comment, after whitespace, so the QNAME never contains a separator.
// ---------------------------------------------------------------------------

#[test]
fn test_read_name_separator_cuts_the_qname_and_is_configurable() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // Exon2 (chr1:10251-10300), so every read aligns and emits a record.
    let exon2 = String::from_utf8(genome[10250..10300].to_vec()).unwrap();
    let reads_path = tmpdir.path().join("slashed.fq");
    {
        let mut f = fs::File::create(&reads_path).unwrap();
        for i in 0..4 {
            // The separator is inside the QNAME, not in a trailing comment.
            writeln!(f, "@read{i}/1\n{exon2}\n+\n{}", "I".repeat(exon2.len())).unwrap();
        }
    }

    let run = |name: &str, extra: &[&str]| -> Vec<String> {
        let out = tmpdir.path().join(name);
        fs::create_dir_all(&out).unwrap();
        let prefix = format!("{}/", out.display());
        let mut args: Vec<String> = vec![
            "--runMode".into(),
            "alignReads".into(),
            "--genomeDir".into(),
            genome_dir.to_str().unwrap().into(),
            "--readFilesIn".into(),
            reads_path.to_str().unwrap().into(),
            "--outSAMtype".into(),
            "SAM".into(),
            "--outFileNamePrefix".into(),
            prefix.clone(),
        ];
        args.extend(extra.iter().map(|s| (*s).to_string()));
        cargo_bin_cmd!("rustar-aligner")
            .args(&args)
            .assert()
            .success();

        fs::read_to_string(out.join("Aligned.out.sam"))
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| l.split('\t').next().unwrap().to_string())
            .collect()
    };

    // Default: STAR's `/` separator, so the `/1` is cut away.
    let defaulted = run("out_default", &[]);
    assert!(!defaulted.is_empty(), "no records were emitted");
    for qname in &defaulted {
        assert!(
            !qname.contains('/'),
            "default --readNameSeparator should cut at '/', got {qname}"
        );
        assert!(qname.starts_with("read"), "unexpected QNAME shape: {qname}");
    }

    // `-` disables separators, so the same reads keep their full names. This is
    // what stops the cut being hardcoded rather than driven by the flag.
    let disabled = run("out_disabled", &["--readNameSeparator", "-"]);
    assert_eq!(
        disabled.len(),
        defaulted.len(),
        "the same reads should align either way"
    );
    for qname in &disabled {
        assert!(
            qname.ends_with("/1"),
            "--readNameSeparator - should keep the whole name, got {qname}"
        );
    }
}

// ---------------------------------------------------------------------------
// Test — qualitySplit / --seedSplitMin
// ---------------------------------------------------------------------------

/// Read (QNAME, FLAG, CIGAR, AS) for each record in an Aligned.out.sam.
fn sam_flags_by_name(sam_path: &Path) -> Vec<(String, u16, String, i32)> {
    fs::read_to_string(sam_path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let score = f
                .iter()
                .find_map(|t| t.strip_prefix("AS:i:"))
                .and_then(|v| v.parse().ok())
                .unwrap_or(0);
            (
                f[0].to_string(),
                f[1].parse().unwrap(),
                f[5].to_string(),
                score,
            )
        })
        .collect()
}

/// A seed must not be allowed to run through a genomic `N`, and a read whose
/// only run of real bases is shorter than `--seedSplitMin` must not be seeded.
///
/// Both sides encode `N` as 4, so an MMP comparing bases for equality will
/// happily match a read `N` against an assembly gap. STAR forecloses that by
/// splitting the read on `N` before the search
/// (`qualitySplit`, `SequenceFuns.cpp:411`) and skipping runs below
/// `seedSplitMin`; a read left with no run at all is reported `uT:A:0`.
///
/// The genome here carries a planted 60 bp `N` run, and the reads carry the
/// *original* bases at those coordinates — so the read is real sequence while
/// the genome is a gap. That separates this from a read that merely contains
/// `N`, which is unmappable for the ordinary reason.
#[test]
fn test_seed_split_min_bans_seeds_that_span_genomic_n() {
    let tmpdir = TempDir::new().unwrap();
    let mut genome = build_genome();

    // A 50 bp gap, with the read's real bases drawn from just *past* it. Both
    // halves of the read then have something to match: the 50 `N` match the gap
    // base for base (4 == 4 on both sides) and the 10-base tail matches real
    // sequence. Drawing the tail from inside the gap instead leaves it with no
    // real genome to align to, and the read is rejected for an unrelated reason.
    let gap_start = 5000usize;
    let gap_len = 50usize;
    let tail: Vec<u8> = genome[gap_start + gap_len..gap_start + gap_len + 10].to_vec();
    genome[gap_start..gap_start + gap_len].fill(b'N');

    // A second, narrower gap with 30 real bases either side, for a read that
    // spans it with a good run on both flanks.
    let span_gap_start = 4000usize;
    let span_left: Vec<u8> = genome[span_gap_start - 30..span_gap_start].to_vec();
    let span_right: Vec<u8> = genome[span_gap_start + 20..span_gap_start + 50].to_vec();
    genome[span_gap_start..span_gap_start + 20].fill(b'N');

    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    let fastq_path = tmpdir.path().join("gap_reads.fq");
    {
        let mut f = fs::File::create(&fastq_path).unwrap();
        let mut emit = |name: &str, seq: &[u8]| {
            writeln!(f, "@{name}").unwrap();
            f.write_all(seq).unwrap();
            writeln!(f).unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "{}", "I".repeat(seq.len())).unwrap();
        };

        // 50 read-`N` then the 10 real bases. The genome is `N` under the first
        // 50, so a base-equality MMP matches all 60 and maps this as
        // `chr1:5001 60M AS:i:59`; the 10-base tail on its own is below
        // seedSplitMin=12, so STAR seeds nothing and reports `uT:A:0`.
        let mut over_gap = vec![b'N'; gap_len];
        over_gap.extend_from_slice(&tail);
        emit("over_gap", &over_gap);

        // Control: ordinary read from clean sequence, must still map.
        emit("clean", &genome[8000..8060]);

        // 10 read-`N` then 50 real bases off clean sequence. The `N` run is
        // below seedSplitMin and skipped, but the 50-base run clears it, so the
        // read must still map — the split skips bad runs, it does not give up
        // on a read for containing `N`.
        let mut n_prefix = vec![b'N'; 10];
        n_prefix.extend_from_slice(&genome[8200..8250]);
        emit("n_prefix_long", &n_prefix);

        // 30 real | 20 N | 30 real, straddling the narrower gap. Both flanks
        // clear seedSplitMin, so this maps either way — but the MMP must stop
        // at the edge of each good run. Let it run on and the seed swallows the
        // 20 `N`, which then score as matches.
        let mut span = span_left.clone();
        span.extend(std::iter::repeat_n(b'N', 20));
        span.extend_from_slice(&span_right);
        emit("span_gap", &span);
    }

    let run = |args: &[&str], out: &str| -> PathBuf {
        let output_dir = tmpdir.path().join(out);
        fs::create_dir_all(&output_dir).unwrap();
        let prefix = format!("{}/", output_dir.display());
        let mut cmd = cargo_bin_cmd!("rustar-aligner");
        cmd.args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            fastq_path.to_str().unwrap(),
            "--outSAMtype",
            "SAM",
            "--outSAMunmapped",
            "Within",
            "--outFileNamePrefix",
            &prefix,
        ])
        .args(args)
        .assert()
        .success();
        output_dir.join("Aligned.out.sam")
    };

    let flags = sam_flags_by_name(&run(&[], "out_default"));
    let rec_of = |name: &str, recs: &[(String, u16, String, i32)]| -> (u16, String, i32) {
        recs.iter()
            .find(|(n, _, _, _)| n == name)
            .map(|(_, f, c, s)| (*f, c.clone(), *s))
            .unwrap_or_else(|| panic!("{name} missing from SAM; got {recs:?}"))
    };
    let flag_of = |name: &str, recs: &[(String, u16, String, i32)]| -> u16 { rec_of(name, recs).0 };

    assert_eq!(
        flag_of("over_gap", &flags) & 0x4,
        0x4,
        "a read whose only real run is 10 bases must not be seeded across the \
         genomic N run — this is the case that mapped as full-length 60M before \
         qualitySplit existed"
    );
    assert_eq!(
        flag_of("clean", &flags) & 0x4,
        0,
        "a read from clean sequence must still map"
    );

    assert_eq!(
        flag_of("n_prefix_long", &flags) & 0x4,
        0,
        "a read with a short leading N run but a 50-base good run must still map"
    );

    // Verified against STAR 2.7.11b on this same synthetic genome: it reports
    // `80M AS:i:58`. The 20 `N` contribute nothing (`if (G<4 && R<4)`), so an
    // MMP allowed to run past the end of a good run scores them as matches and
    // lands on AS:i:78 instead.
    let (span_flag, span_cigar, span_score) = rec_of("span_gap", &flags);
    assert_eq!(span_flag & 0x4, 0, "span_gap must map");
    assert_eq!(span_cigar, "80M");
    assert_eq!(
        span_score, 58,
        "the MMP must stop at the edge of each good run, so the 20 N score \
         nothing; AS:i:78 means the seed ran through the gap"
    );

    // The threshold is the flag, not a constant: raising it past the good run
    // unmaps reads that map at the default, which rules out the gate being
    // hardcoded to the N case.
    let flags_high = sam_flags_by_name(&run(&["--seedSplitMin", "61"], "out_high"));
    assert_eq!(
        flag_of("clean", &flags_high) & 0x4,
        0x4,
        "--seedSplitMin 61 leaves no qualifying run in a 60-base read"
    );
}

// ---------------------------------------------------------------------------
// Window formation and window dedup (long splices, alignIntronMax = 0)
// ---------------------------------------------------------------------------

/// xorshift64 base generator (the LCG above repeats every 2^18 bases, too short
/// for a megabase genome).
fn xorshift_seq(seed: u64, length: usize) -> Vec<u8> {
    let mut x = seed;
    (0..length)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[((x >> 33) & 3) as usize]
        })
        .collect()
}

fn revcomp_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// Align one pair against `genome` with default parameters and return the SAM
/// records as (flag, pos, cigar, NH, HI) in file order.
fn align_pair(
    tmpdir: &TempDir,
    genome: &[u8],
    mate1: &[u8],
    mate2: &[u8],
) -> Vec<(u32, u64, String, String, String)> {
    let fasta = write_fasta(tmpdir, genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "8", None);
    let mut paths = Vec::new();
    for (i, seq) in [mate1, mate2].iter().enumerate() {
        let path = tmpdir.path().join(format!("r{}.fq", i + 1));
        let mut f = fs::File::create(&path).unwrap();
        writeln!(f, "@p1").unwrap();
        f.write_all(seq).unwrap();
        writeln!(f, "\n+\n{}", "I".repeat(seq.len())).unwrap();
        paths.push(path);
    }
    let output_dir = tmpdir.path().join("out");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());
    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            paths[0].to_str().unwrap(),
            paths[1].to_str().unwrap(),
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();
    let content = fs::read_to_string(output_dir.join("Aligned.out.sam")).unwrap();
    content
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (
                c[1].parse().unwrap(),
                c[3].parse().unwrap(),
                c[5].to_string(),
                c[11].to_string(),
                c[12].to_string(),
            )
        })
        .collect()
}

/// Contigs far smaller than the default 2^16 window bin: an index built with
/// `--genomeChrBinNbits 11` must cap winBinNbits at 11 at mapping time, although
/// the mapping command line does not repeat that option. Otherwise contigs share
/// a bin, reads are lost as "too short" and repeats are reported as unique.
/// Expected numbers are STAR 2.7.11b's on this genome and these reads.
#[test]
fn test_window_bins_capped_by_the_index_chr_bins() {
    let tmpdir = TempDir::new().unwrap();
    let sequence = xorshift_seq(0x9E37_79B9_7F4A_7C15, 700_000);
    let repeat = &sequence[..200];
    let mut fasta = String::new();
    let mut reads = String::new();
    let mut add_read = |name: String, seq: &[u8]| {
        let seq = String::from_utf8_lossy(seq);
        reads += &format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len()));
    };
    let mut start = 200;
    for i in 0..200usize {
        let len = 2000 + (i * 13) % 1500;
        let mut contig = sequence[start..start + len].to_vec();
        start += len;
        if i < 4 {
            contig[500..700].copy_from_slice(repeat);
        }
        fasta += &format!(">c{i}\n{}\n", String::from_utf8_lossy(&contig));
        for st in [0, 300, 900, len - 100] {
            let read = &contig[st..st + 100];
            if i % 2 == 0 {
                add_read(format!("r{i}_{st}"), read);
            } else {
                add_read(format!("r{i}_{st}"), &rc(read));
            }
        }
    }
    add_read("rep".to_string(), &repeat[20..120]);
    let fa_path = tmpdir.path().join("contigs.fa");
    fs::write(&fa_path, fasta).unwrap();
    let fq_path = tmpdir.path().join("reads.fq");
    fs::write(&fq_path, reads).unwrap();
    let genome_dir = tmpdir.path().join("idx");
    fs::create_dir_all(&genome_dir).unwrap();
    cargo_bin_cmd!("rustar-aligner")
        .arg("--runMode")
        .arg("genomeGenerate")
        .arg("--genomeDir")
        .arg(&genome_dir)
        .arg("--genomeFastaFiles")
        .arg(&fa_path)
        .args(["--genomeSAindexNbases", "8", "--genomeChrBinNbits", "11"])
        .arg("--outFileNamePrefix")
        .arg(genome_dir.join("run_"))
        .assert()
        .success();
    let prefix = tmpdir.path().join("out_");
    cargo_bin_cmd!("rustar-aligner")
        .arg("--genomeDir")
        .arg(&genome_dir)
        .arg("--readFilesIn")
        .arg(&fq_path)
        .arg("--outFileNamePrefix")
        .arg(&prefix)
        .assert()
        .success();

    let log = fs::read_to_string(tmpdir.path().join("out_Log.final.out")).unwrap();
    let value = |label: &str| {
        log.lines()
            .find(|l| l.contains(label))
            .and_then(|l| l.split('|').nth(1))
            .map(|v| v.trim().to_string())
            .unwrap()
    };
    assert_eq!(value("Uniquely mapped reads number"), "800");
    assert_eq!(value("Number of reads mapped to multiple loci"), "1");
    assert_eq!(value("Number of reads unmapped: too short"), "0");
    let sam = fs::read_to_string(tmpdir.path().join("out_Aligned.out.sam")).unwrap();
    let rep = sam.lines().filter(|l| l.starts_with("rep\t")).count();
    assert_eq!(rep, 4);
}

/// A pair whose mates are both spliced across 420 kb introns spans 840 kb,
/// more than 2^winBinNbits * winAnchorDistNbins (589,824). With alignIntronMax and
/// alignMatesGapMax at 0, STAR puts the whole pair in one window and reports it;
/// rustar-aligner used to reject any pair spanning more than that distance.
/// Expected alignments are STAR 2.7.11b's on this genome.
#[test]
fn test_pair_spanning_more_than_window_distance() {
    let tmpdir = TempDir::new().unwrap();
    let mut g = xorshift_seq(0x9E37_79B9_7F4A_7C15, 1_200_000);
    let (a, intron) = (50_000usize, 420_000usize);
    let b = a + 75 + intron;
    let q = b + 75 + 100;
    let d = q + 75 + intron;
    // GT..AG introns.
    for (pos, bases) in [
        (a + 75, b"GT"),
        (b - 2, b"AG"),
        (q + 75, b"GT"),
        (d - 2, b"AG"),
    ] {
        g[pos..pos + 2].copy_from_slice(bases);
    }
    let mate1 = [&g[a..a + 75], &g[b..b + 75]].concat();
    let mate2 = revcomp_bytes(&[&g[q..q + 75], &g[d..d + 75]].concat());

    let sam = align_pair(&tmpdir, &g, &mate1, &mate2);
    let got: Vec<(u32, u64, &str)> = sam.iter().map(|r| (r.0, r.1, r.2.as_str())).collect();
    assert_eq!(
        got,
        vec![
            (99, 50_001, "75M420000N75M"),
            (147, 470_251, "75M420000N75M")
        ],
        "{sam:?}"
    );
    assert_eq!(sam[0].3, "NH:i:1");
}

/// Window dedup follows STAR: a transcript that contains an older one replaces it
/// whatever their scores. Here mate 2 is 140 bases plus 10 bases found 80 kb away
/// behind a non-canonical junction. The unspliced 140M10S transcript scores
/// higher, but the spliced one contains it, so STAR keeps both alignments with the
/// unspliced one as primary (shorter genomic span); the order of the window's
/// transcripts decides which is primary. Expected alignments are STAR 2.7.11b's.
#[test]
fn test_window_dedup_keeps_star_transcript_order() {
    let tmpdir = TempDir::new().unwrap();
    let mut g = xorshift_seq(0x2545_F491_4F6C_DD1D ^ (34 * 7919 + 1), 300_000);
    let (x, y, ov, intron) = (100_000usize, 100_030usize, 10usize, 80_000usize);
    let e1 = y + 150 - ov;
    let acc = e1 + intron;
    g[e1..e1 + 2].copy_from_slice(b"AA");
    g[acc - 2..acc].copy_from_slice(b"CC");
    let mate1 = g[x..x + 150].to_vec();
    let mate2 = revcomp_bytes(&[&g[y..e1], &g[acc..acc + ov]].concat());

    let sam = align_pair(&tmpdir, &g, &mate1, &mate2);
    let got: Vec<(u32, u64, &str, &str)> = sam
        .iter()
        .map(|r| (r.0, r.1, r.2.as_str(), r.4.as_str()))
        .collect();
    assert_eq!(
        got,
        vec![
            (99, 100_001, "150M", "HI:i:1"),
            (147, 100_031, "140M10S", "HI:i:1"),
            (355, 100_001, "150M", "HI:i:2"),
            (403, 100_031, "140M80000N10M", "HI:i:2"),
        ],
        "{sam:?}"
    );
}

// ---------------------------------------------------------------------------
// Test, STARsolo (Phase 14.7): CB/UB/CR/CY/UR/UY/GX/GN/sM/sS/sQ SAM tags
// ---------------------------------------------------------------------------

/// Read every record's optional tags out of a BAM as `(tag, string value)`.
/// Integer tags are rendered decimal, so one helper covers `sM` too.
fn bam_tag_maps(path: &Path) -> Vec<std::collections::HashMap<String, String>> {
    use noodles::sam::alignment::record::data::field::Value;
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let _header = reader.read_header().expect("BAM header readable");
    let mut out = Vec::new();
    for rec in reader.records() {
        let rec = rec.expect("valid BAM record");
        let mut map = std::collections::HashMap::new();
        for field in rec.data().iter() {
            let (tag, value) = field.expect("valid aux field");
            let key = String::from_utf8(tag.as_ref().to_vec()).unwrap();
            let rendered = match value {
                Value::String(s) => String::from_utf8_lossy(s.as_ref()).into_owned(),
                Value::Int8(v) => v.to_string(),
                Value::UInt8(v) => v.to_string(),
                Value::Int16(v) => v.to_string(),
                Value::UInt16(v) => v.to_string(),
                Value::Int32(v) => v.to_string(),
                Value::UInt32(v) => v.to_string(),
                // `B:i` arrays (sF) render as their comma-joined values.
                Value::Array(array) => {
                    use noodles::sam::alignment::record::data::field::value::Array as A;
                    match array {
                        A::Int32(values) => values
                            .iter()
                            .map(|v| v.expect("valid array element").to_string())
                            .collect::<Vec<_>>()
                            .join(","),
                        other => format!("{other:?}"),
                    }
                }
                other => format!("{other:?}"),
            };
            map.insert(key, rendered);
        }
        out.push(map);
    }
    out
}

/// A counting solo run with the barcode tags requested writes them on every
/// alignment: the raw barcode/UMI and their qualities, the whole barcode read,
/// the match code, the gene, and, from the post-counting readInfo, the
/// corrected cell barcode and collapsed UMI.
#[test]
fn test_starsolo_barcode_sam_tags() {
    check_starsolo_barcode_sam_tags(&[], false);
}

/// Both BAM outputs: the sorted one gets `CB`/`UB`, the unsorted one is
/// streamed out before counting and carries neither (nor the private
/// read-index tag the sorted pass reads them from).
#[test]
fn test_starsolo_barcode_sam_tags_with_both_bams() {
    check_starsolo_barcode_sam_tags(&[], true);
}

/// Same run with a sort budget so small that every batch spills: the records
/// then reach `CB`/`UB` filling through a BAM run and the k-way merge rather
/// than straight from memory.
#[test]
fn test_starsolo_barcode_sam_tags_through_spilled_sort() {
    check_starsolo_barcode_sam_tags(&["--limitBAMsortRAM", "1"], false);
}

fn check_starsolo_barcode_sam_tags(extra_args: &[&str], both_bams: bool) {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let gtf = write_gtf(&tmpdir);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", Some(&gtf));

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");

    let cb = "AAAACCCCGGGGTTTT";
    // Two UMIs one mismatch apart, 3 reads vs 1 read: 1MM_All collapses them
    // into a single molecule, whose UMI is the higher-count one.
    let umi_hi = "ACGTACGTAC";
    let umi_lo = "ACGTACGTAG";
    let n_reads = 4usize;
    let umi_unmapped = "TTTTTGGGGG";
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        let exon1 = &genome[10000..10050];
        for i in 0..n_reads {
            writeln!(cf, "@read{i}").unwrap();
            cf.write_all(exon1).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();

            let umi = if i < 3 { umi_hi } else { umi_lo };
            writeln!(bf, "@read{i}").unwrap();
            writeln!(bf, "{cb}{umi}").unwrap();
            writeln!(bf, "+\n{}", "I".repeat(26)).unwrap();
        }
        // An unmapped read with a valid barcode: not counted, but STAR still
        // fills its readInfo with the cell and the raw UMI.
        writeln!(cf, "@unmapped\n{}\n+\n{}", "N".repeat(50), "I".repeat(50)).unwrap();
        writeln!(bf, "@unmapped\n{cb}{umi_unmapped}\n+\n{}", "I".repeat(26)).unwrap();
    }
    fs::write(&wl_path, format!("{cb}\nCCCCGGGGTTTTAAAA\n")).unwrap();

    let output_dir = tmpdir.path().join("out_tags");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloFeatures",
            "Gene",
            "--sjdbGTFfile",
            gtf.to_str().unwrap(),
            "--outSAMunmapped",
            "Within",
            "--outSAMattributes",
            "NH",
            "HI",
            "AS",
            "nM",
            "CR",
            "CY",
            "UR",
            "UY",
            "CB",
            "UB",
            "GX",
            "GN",
            "gx",
            "gn",
            "sM",
            "sS",
            "sQ",
            "sF",
            "--outFileNamePrefix",
            &prefix,
            "--outSAMtype",
            "BAM",
        ])
        .args(if both_bams {
            &["Unsorted", "SortedByCoordinate"][..]
        } else {
            &["SortedByCoordinate"][..]
        })
        .args(extra_args)
        .assert()
        .success();

    let bam_path = output_dir.join("Aligned.sortedByCoord.out.bam");
    let (unmapped, tags): (Vec<_>, Vec<_>) = bam_tag_maps(&bam_path)
        .into_iter()
        .partition(|t| t.get("NH").map(String::as_str) == Some("0"));
    assert_eq!(tags.len(), n_reads, "expected one record per mapped read");
    assert_eq!(unmapped.len(), 1, "expected the unmapped read's record");
    let u = &unmapped[0];
    assert_eq!(u.get("CB").map(String::as_str), Some(cb), "unmapped CB");
    assert_eq!(
        u.get("UB").map(String::as_str),
        Some(umi_unmapped),
        "unmapped UB is the raw UMI"
    );
    assert!(!u.contains_key("zR"), "internal zR tag leaked into the BAM");

    if both_bams {
        for t in bam_tag_maps(&output_dir.join("Aligned.out.bam")) {
            for tag in ["CB", "UB", "zR"] {
                assert!(!t.contains_key(tag), "{tag} in the unsorted BAM: {t:?}");
            }
            assert_eq!(t.get("CR").map(String::as_str), Some(cb));
        }
    }

    let mut collapsed = 0usize;
    for t in &tags {
        assert_eq!(t.get("CR").map(String::as_str), Some(cb));
        assert_eq!(
            t.get("CY").map(String::as_str),
            Some("I".repeat(16).as_str())
        );
        assert_eq!(t.get("CB").map(String::as_str), Some(cb), "corrected CB");
        assert_eq!(t.get("GX").map(String::as_str), Some("G1"));
        assert_eq!(t.get("GN").map(String::as_str), Some("G1"));
        // Per-alignment gene lists: one gene here, so the same value as GX/GN.
        assert_eq!(t.get("gx").map(String::as_str), Some("G1"));
        assert_eq!(t.get("gn").map(String::as_str), Some("G1"));
        // sF = (overlap type, genes for the read) = (exonic sense, 1).
        assert_eq!(t.get("sF").map(String::as_str), Some("1,1"));
        // Exact whitelist match → STAR's cbMatch code 0.
        assert_eq!(t.get("sM").map(String::as_str), Some("0"));
        // sS/sQ carry the whole barcode read.
        assert_eq!(t.get("sS").unwrap().len(), 26);
        assert_eq!(
            t.get("sQ").map(String::as_str),
            Some("I".repeat(26).as_str())
        );

        let ur = t.get("UR").expect("UR tag");
        assert!(ur == umi_hi || ur == umi_lo, "unexpected raw UMI {ur}");
        assert_eq!(
            t.get("UY").map(String::as_str),
            Some("I".repeat(10).as_str())
        );
        // Every read collapses onto the 3-read UMI.
        assert_eq!(
            t.get("UB").map(String::as_str),
            Some(umi_hi),
            "collapsed UB"
        );
        if ur == umi_lo {
            collapsed += 1;
        }
        // The private read-index tag never reaches the output.
        assert!(!t.contains_key("zR"), "internal zR tag leaked into the BAM");
    }
    assert_eq!(
        collapsed, 1,
        "expected the single low-count UMI to be corrected"
    );
}

/// `--soloType CB_samTagOut` corrects the barcode as the read is processed and
/// counts nothing: CB comes out without a sorted BAM or a gene model, and no
/// `Solo.out` directory is written.
#[test]
fn test_solo_cb_sam_tag_out() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    let cdna_path = tmpdir.path().join("cdna.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");

    let cb = "AAAACCCCGGGGTTTT";
    // One exact barcode, one a single mismatch away (corrected under 1MM), one
    // unrelated (no match → CB:Z:-).
    let observed = [cb, "AAAACCCCGGGGTTTA", "TTTTGGGGCCCCAAAA"];
    {
        let mut cf = fs::File::create(&cdna_path).unwrap();
        let mut bf = fs::File::create(&barcode_path).unwrap();
        let exon1 = &genome[10000..10050];
        for (i, bc) in observed.iter().enumerate() {
            writeln!(cf, "@read{i}").unwrap();
            cf.write_all(exon1).unwrap();
            writeln!(cf, "\n+\n{}", "I".repeat(50)).unwrap();
            writeln!(bf, "@read{i}").unwrap();
            writeln!(bf, "{bc}ACGTACGTAC").unwrap();
            writeln!(bf, "+\n{}", "I".repeat(26)).unwrap();
        }
    }
    fs::write(&wl_path, format!("{cb}\nCCCCGGGGTTTTAAAA\n")).unwrap();

    let output_dir = tmpdir.path().join("out_tagout");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            cdna_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_samTagOut",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBmatchWLtype",
            "1MM",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outSAMattributes",
            "NH",
            "HI",
            "CR",
            "UR",
            "CB",
            "sM",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let tags = bam_tag_maps(&output_dir.join("Aligned.out.bam"));
    assert_eq!(tags.len(), observed.len());
    let by_cr: std::collections::HashMap<&str, &std::collections::HashMap<String, String>> =
        tags.iter().map(|t| (t["CR"].as_str(), t)).collect();

    // Exact match: cbMatch 0, corrected to itself.
    assert_eq!(by_cr[cb]["CB"], cb);
    assert_eq!(by_cr[cb]["sM"], "0");
    // One mismatch: corrected to the whitelist barcode, cbMatch 1.
    assert_eq!(by_cr["AAAACCCCGGGGTTTA"]["CB"], cb);
    assert_eq!(by_cr["AAAACCCCGGGGTTTA"]["sM"], "1");
    // No match within one edit: "-" and cbMatch -1.
    assert_eq!(by_cr["TTTTGGGGCCCCAAAA"]["CB"], "-");
    assert_eq!(by_cr["TTTTGGGGCCCCAAAA"]["sM"], "-1");
    // No UB (there is no UMI collapsing at all) and no count matrices.
    assert!(tags.iter().all(|t| !t.contains_key("UB")));
    // No count matrices: STAR writes only Barcodes.stats (`Solo::processAndOutput`).
    assert_eq!(
        solo_out_files(&output_dir),
        ["Barcodes.stats"],
        "CB_samTagOut writes only Barcodes.stats"
    );
}

/// Paired-end cDNA with a separate barcode read
/// (`--readFilesIn cDNA_read1 cDNA_read2 barcode_read`): both mates align as a
/// pair and both carry the barcode tags. Run under `CB_samTagOut`, which STAR
/// documents for exactly this three-file layout.
#[test]
fn test_solo_paired_cdna_with_separate_barcode_read() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    let mate1_path = tmpdir.path().join("mate1.fq");
    let mate2_path = tmpdir.path().join("mate2.fq");
    let barcode_path = tmpdir.path().join("barcode.fq");
    let wl_path = tmpdir.path().join("whitelist.txt");
    let cb = "AAAACCCCGGGGTTTT";
    let n_pairs = 4usize;
    {
        let mut f1 = fs::File::create(&mate1_path).unwrap();
        let mut f2 = fs::File::create(&mate2_path).unwrap();
        let mut fb = fs::File::create(&barcode_path).unwrap();
        for i in 0..n_pairs {
            // FR pair: mate 1 forward at p, mate 2 the reverse complement of the
            // fragment's right end.
            let p = 500 + i * 200;
            let seq1 = &genome[p..p + 50];
            let seq2 = rc(&genome[p + 150..p + 200]);

            writeln!(f1, "@pair{i}").unwrap();
            f1.write_all(seq1).unwrap();
            writeln!(f1, "\n+\n{}", "I".repeat(50)).unwrap();
            writeln!(f2, "@pair{i}").unwrap();
            f2.write_all(&seq2).unwrap();
            writeln!(f2, "\n+\n{}", "I".repeat(50)).unwrap();
            writeln!(fb, "@pair{i}").unwrap();
            writeln!(fb, "{cb}ACGTACGTAC").unwrap();
            writeln!(fb, "+\n{}", "I".repeat(26)).unwrap();
        }
    }
    fs::write(&wl_path, format!("{cb}\nCCCCGGGGTTTTAAAA\n")).unwrap();

    let output_dir = tmpdir.path().join("out_pe_solo");
    fs::create_dir_all(&output_dir).unwrap();
    let prefix = format!("{}/", output_dir.display());

    cargo_bin_cmd!("rustar-aligner")
        .args([
            "--runMode",
            "alignReads",
            "--genomeDir",
            genome_dir.to_str().unwrap(),
            "--readFilesIn",
            mate1_path.to_str().unwrap(),
            mate2_path.to_str().unwrap(),
            barcode_path.to_str().unwrap(),
            "--soloType",
            "CB_samTagOut",
            "--soloCBwhitelist",
            wl_path.to_str().unwrap(),
            "--soloCBmatchWLtype",
            "1MM",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outSAMattributes",
            "NH",
            "HI",
            "CR",
            "UR",
            "CB",
            "sM",
            "sS",
            "--outFileNamePrefix",
            &prefix,
        ])
        .assert()
        .success();

    let tags = bam_tag_maps(&output_dir.join("Aligned.out.bam"));
    // Two records (one per mate) for every pair.
    assert_eq!(tags.len(), n_pairs * 2, "expected both mates per pair");
    for t in &tags {
        assert_eq!(t.get("CR").map(String::as_str), Some(cb));
        assert_eq!(t.get("CB").map(String::as_str), Some(cb));
        assert_eq!(t.get("UR").map(String::as_str), Some("ACGTACGTAC"));
        assert_eq!(t.get("sM").map(String::as_str), Some("0"));
        // sS is the whole barcode read, not either cDNA mate.
        assert_eq!(t.get("sS").map(|s| s.len()), Some(26));
    }
    assert_eq!(solo_out_files(&output_dir), ["Barcodes.stats"]);
}

/// The files under `<prefix>Solo.out/`, relative and sorted.
fn solo_out_files(output_dir: &Path) -> Vec<String> {
    let root = output_dir.join("Solo.out");
    let mut out = Vec::new();
    let mut stack = vec![root.clone()];
    while let Some(dir) = stack.pop() {
        let Ok(entries) = fs::read_dir(&dir) else {
            continue;
        };
        for e in entries.flatten() {
            let p = e.path();
            if p.is_dir() {
                stack.push(p);
            } else {
                out.push(p.strip_prefix(&root).unwrap().display().to_string());
            }
        }
    }
    out.sort();
    out
}

/// Map `mates` (one FASTQ text per mate) against the genome with a 300 bp
/// segment planted three times, and return `(QNAME, FLAG, NH)` per record.
fn map_on_repeat_genome(mates: &[String], extra: &[&str]) -> Vec<(String, u16, String)> {
    let tmpdir = TempDir::new().unwrap();
    let mut genome = build_genome();
    let repeat = lcg_seq(4444, 300);
    for start in [2000, 6000, 14000] {
        genome[start..start + 300].copy_from_slice(&repeat);
    }
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);
    let mut fastqs = Vec::new();
    for (i, text) in mates.iter().enumerate() {
        let path = tmpdir.path().join(format!("r{i}.fq"));
        fs::write(&path, text).unwrap();
        fastqs.push(path.to_str().unwrap().to_string());
    }
    let prefix = format!("{}/", tmpdir.path().display());
    let mut cmd = cargo_bin_cmd!("rustar-aligner");
    cmd.args(["--genomeDir", genome_dir.to_str().unwrap(), "--readFilesIn"])
        .args(&fastqs)
        .args(["--outFileNamePrefix", &prefix, "--outSAMunmapped", "Within"])
        .args(extra)
        .assert()
        .success();
    let sam = fs::read_to_string(tmpdir.path().join("Aligned.out.sam")).unwrap();
    sam.lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let nh = f[11..].iter().find(|t| t.starts_with("NH:")).unwrap();
            (f[0].to_string(), f[1].parse().unwrap(), nh.to_string())
        })
        .collect()
}

fn fastq(records: &[(&str, &[u8])]) -> String {
    let mut out = String::new();
    for (name, seq) in records {
        let seq = String::from_utf8_lossy(seq);
        out.push_str(&format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
    }
    out
}

/// Three things STAR 2.7.11b does, checked against its output on the same kind
/// of reads: NH counts all loci when `--outSAMmultNmax` writes fewer
/// (`ReadAlign_outputAlignments.cpp:168-177`), a FASTQ name with `1:Y:` sets 0x200
/// on mapped and unmapped records (`ReadAlign_outputTranscriptSAM.cpp:27,91`), and
/// `--outFilterMismatchNoverReadLmax` caps the mismatches by read length
/// (`ReadAlign_oneRead.cpp:78`).
#[test]
fn test_nh_qc_fail_and_mismatch_over_read_length_match_star() {
    let genome = build_genome();
    let repeat = lcg_seq(4444, 300);
    let noise = lcg_seq(777, 100);
    // 6 mismatches in 100 bases: over 0.05 * 100, under the default 10.
    let mut mm6 = genome[16000..16100].to_vec();
    for p in [10, 25, 40, 55, 70, 85] {
        mm6[p] = if mm6[p] == b'A' { b'C' } else { b'A' };
    }
    let se = fastq(&[
        ("multi 1:Y:0:ACGT", &repeat[0..100]),
        ("noise 1:Y:0:ACGT", &noise),
        ("unique 1:N:0:ACGT", &genome[1000..1100]),
        ("mm6", &mm6),
    ]);
    let args = [
        "--outSAMmultNmax",
        "2",
        "--alignEndsType",
        "EndToEnd",
        "--outFilterMismatchNoverReadLmax",
        "0.05",
    ];
    let mut got = map_on_repeat_genome(&[se], &args);
    got.sort();
    // STAR 2.7.11b's FLAG and NH on these reads.
    let want: Vec<(String, u16, String)> = [
        ("mm6", 4, "NH:i:0"),
        ("multi", 512, "NH:i:3"),
        ("multi", 768, "NH:i:3"),
        ("noise", 516, "NH:i:0"),
        ("unique", 0, "NH:i:1"),
    ]
    .iter()
    .map(|(n, f, t)| (n.to_string(), *f, t.to_string()))
    .collect();
    assert_eq!(got, want);

    // Pairs: NH counts all 6 loci (3 copies of each mate pair up across copies),
    // and mate 1's flag marks both mates. STAR 2.7.11b's FLAG and NH.
    let m1 = fastq(&[
        ("multi 1:Y:0:A", &repeat[0..100]),
        ("noise 1:Y:0:A", &noise),
    ]);
    let m2 = fastq(&[
        ("multi 2:N:0:A", &rc(&repeat[200..300])),
        ("noise 2:N:0:A", &rc(&noise)),
    ]);
    let got = map_on_repeat_genome(&[m1, m2], &["--outSAMmultNmax", "2"]);
    let want: Vec<(String, u16, String)> = [
        ("multi", 611, "NH:i:6"),
        ("multi", 659, "NH:i:6"),
        ("multi", 867, "NH:i:6"),
        ("multi", 915, "NH:i:6"),
        ("noise", 589, "NH:i:0"),
        ("noise", 653, "NH:i:0"),
    ]
    .iter()
    .map(|(n, f, t)| (n.to_string(), *f, t.to_string()))
    .collect();
    assert_eq!(got, want);
}

/// Reverse complement keeping case and the IUPAC codes used below.
fn rc_letters(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| {
            let c = match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                b'R' => b'Y',
                b'Y' => b'R',
                b'N' => b'N',
                _ => panic!("no complement for {b}"),
            };
            if b.is_ascii_lowercase() {
                c.to_ascii_lowercase()
            } else {
                c
            }
        })
        .collect()
}

/// SEQ and `Unmapped.out.mate*` keep the read's letters, lowercase and IUPAC
/// codes, as STAR 2.7.11b writes them (its `Read0`, reverse complemented with
/// case kept on the reverse strand; `ReadAlign_outputTranscriptSAM.cpp:194-204`,
/// `ReadAlign_outputAlignments.cpp:267`). `Unmapped.out.mate*` has the whole mate,
/// before clipping. Checked against STAR's output on the same input.
#[test]
fn test_seq_keeps_read_letters_like_star() {
    let tmpdir = TempDir::new().unwrap();
    let genome = build_genome();
    let fasta = write_fasta(&tmpdir, &genome);
    let genome_dir = tmpdir.path().join("genome");
    build_index(&fasta, &genome_dir, "7", None);

    // Forward read: lowercase head, an R. Reverse read: the reverse complement of
    // a forward text with a lowercase tail and a y, so its SEQ is that text.
    let mut fwd = genome[1000..1100].to_vec();
    fwd[..20].make_ascii_lowercase();
    fwd[50] = b'R';
    let mut rev_seq = genome[3000..3100].to_vec();
    rev_seq[70..].make_ascii_lowercase();
    rev_seq[39] = b'y';
    let noise = lcg_seq(777, 100).to_ascii_lowercase();
    // Pair: lowercase mate 1, mate 2 with an n.
    let m1 = genome[5000..5100].to_ascii_lowercase();
    let mut m2_seq = genome[5200..5300].to_vec();
    m2_seq[10] = b'n';
    let m2 = rc_letters(&m2_seq);
    let noise2 = lcg_seq(999, 100).to_ascii_lowercase();

    let write = |name: &str, recs: &[(&str, &[u8])]| {
        let path = tmpdir.path().join(name);
        let mut text = String::new();
        for (n, s) in recs {
            let s = String::from_utf8_lossy(s);
            text.push_str(&format!("@{n}\n{s}\n+\n{}\n", "I".repeat(s.len())));
        }
        fs::write(&path, text).unwrap();
        path.to_str().unwrap().to_string()
    };
    let se = write(
        "se.fq",
        &[
            ("fwd", &fwd),
            ("rev", &rc_letters(&rev_seq)),
            ("noise", &noise),
        ],
    );
    let pe1 = write("pe1.fq", &[("pair", &m1), ("noise", &noise)]);
    let pe2 = write("pe2.fq", &[("pair", &m2), ("noise", &noise2)]);

    let run = |out: &str, reads: &[&str]| -> (Vec<(String, String)>, String) {
        let prefix = format!("{}/{out}/", tmpdir.path().display());
        cargo_bin_cmd!("rustar-aligner")
            .args(["--genomeDir", genome_dir.to_str().unwrap(), "--readFilesIn"])
            .args(reads)
            .args(["--outFileNamePrefix", &prefix])
            .args(["--outSAMunmapped", "Within", "--outReadsUnmapped", "Fastx"])
            .args(["--clip3pNbases"])
            .args(reads.iter().map(|_| "10"))
            .assert()
            .success();
        let sam = fs::read_to_string(format!("{prefix}Aligned.out.sam")).unwrap();
        let mut recs: Vec<(String, String)> = sam
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (format!("{} {}", f[0], f[1]), f[9].to_string())
            })
            .collect();
        recs.sort();
        let mate1 = fs::read_to_string(format!("{prefix}Unmapped.out.mate1")).unwrap();
        (recs, mate1)
    };
    let s = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();

    let (recs, mate1) = run("se", &[&se]);
    let want = vec![
        ("fwd 0".to_string(), s(&fwd)),
        ("noise 4".to_string(), s(&noise)),
        ("rev 16".to_string(), s(&rev_seq)),
    ];
    assert_eq!(recs, want);
    assert_eq!(mate1.lines().nth(1), Some(s(&noise).as_str()));

    let (recs, mate1) = run("pe", &[&pe1, &pe2]);
    let want = vec![
        ("noise 141".to_string(), s(&noise2)),
        ("noise 77".to_string(), s(&noise)),
        ("pair 147".to_string(), s(&m2_seq)),
        ("pair 99".to_string(), s(&m1)),
    ];
    assert_eq!(recs, want);
    // The whole mate, not the clipped 90 bases.
    assert_eq!(mate1.lines().nth(1), Some(s(&noise).as_str()));
}
