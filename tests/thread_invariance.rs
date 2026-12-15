//! Every output file must be the same whatever `--runThreadN` is.
//!
//! STAR's own multi-threaded output is not reproducible: its threads take read
//! chunks as they free up and each draws from its own `mt19937`
//! (`ReadAlign.cpp:11`, `ReadAlignChunk_processChunks.cpp:18`). rustar-aligner
//! gives STAR's `--runThreadN 1` output at any thread count. `determinism.rs`
//! covers single-end junctions; these tests cover each option whose output has
//! an order or a random draw: paired-end, sorted BAM and its signal,
//! the transcriptome BAM, chimeric output, BySJout, peOverlap, random multimapper
//! order and STARsolo. Each run is compared at 1, 3 and 8 threads, every file
//! byte for byte, apart from the lines that record the command line or the time.

use assert_cmd::cargo::cargo_bin_cmd;
use flate2::read::MultiGzDecoder;
use std::collections::BTreeMap;
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use tempfile::TempDir;

const INTRONS: [(usize, usize); 2] = [(2_300, 2_800), (6_200, 6_600)];
/// `chr1[DUP..DUP+400]` is copied to `chr1[DUP2..]`, for multimappers.
const DUP: usize = 12_000;
const DUP2: usize = 20_000;

fn lcg_seq(seed: u32, length: usize) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            b"ACGT"[((state >> 16) & 3) as usize]
        })
        .collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

struct Fixture {
    _dir: TempDir,
    root: PathBuf,
    genome_dir: PathBuf,
    chr1: Vec<u8>,
    chr2: Vec<u8>,
}

fn fixture() -> Fixture {
    let dir = TempDir::new().unwrap();
    let root = dir.path().to_path_buf();
    let mut chr1 = lcg_seq(88_888, 30_000);
    for (s, e) in INTRONS {
        chr1[s..s + 2].copy_from_slice(b"GT");
        chr1[e - 2..e].copy_from_slice(b"AG");
    }
    let dup = chr1[DUP..DUP + 400].to_vec();
    chr1[DUP2..DUP2 + 400].copy_from_slice(&dup);
    let chr2 = lcg_seq(4_242, 12_000);

    let fasta = root.join("genome.fa");
    let mut f = fs::File::create(&fasta).unwrap();
    for (name, seq) in [("chr1", &chr1), ("chr2", &chr2)] {
        writeln!(f, ">{name}").unwrap();
        f.write_all(seq).unwrap();
        writeln!(f).unwrap();
    }
    let gtf = root.join("genes.gtf");
    let mut g = fs::File::create(&gtf).unwrap();
    let exon = |g: &mut fs::File, chr: &str, s: usize, e: usize, gene: &str, tr: &str| {
        writeln!(
            g,
            "{chr}\tt\texon\t{}\t{e}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tr}\"; gene_name \"{gene}\";",
            s + 1
        )
        .unwrap();
    };
    exon(&mut g, "chr1", 2_000, 2_300, "G1", "T1");
    exon(&mut g, "chr1", 2_800, 3_100, "G1", "T1");
    exon(&mut g, "chr1", 6_000, 6_200, "G2", "T2");
    exon(&mut g, "chr1", 6_600, 6_900, "G2", "T2");
    exon(&mut g, "chr1", 8_000, 26_000, "G3", "T3");
    exon(&mut g, "chr2", 1_000, 11_000, "G4", "T4");
    drop(g);

    let genome_dir = root.join("genome");
    fs::create_dir_all(&genome_dir).unwrap();
    cargo_bin_cmd!("rustar-aligner")
        .args(["--runMode", "genomeGenerate", "--genomeDir"])
        .arg(&genome_dir)
        .arg("--genomeFastaFiles")
        .arg(&fasta)
        .arg("--sjdbGTFfile")
        .arg(&gtf)
        .args(["--sjdbOverhang", "99", "--genomeSAindexNbases", "8"])
        .arg("--outFileNamePrefix")
        .arg(root.join("idx_"))
        .assert()
        .success();
    Fixture {
        _dir: dir,
        root,
        genome_dir,
        chr1,
        chr2,
    }
}

/// Pairs of 100-base mates of every kind the options below act on: spliced,
/// plain, multimapping, overlapping, chimeric (between mates and within one),
/// one mate unmappable, and none.
fn write_pairs(fx: &Fixture) -> (PathBuf, PathBuf) {
    let (c1, c2) = (&fx.chr1, &fx.chr2);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for ov in (20..80).step_by(3) {
        for (s, e) in INTRONS {
            let mut m1 = c1[s - ov..s].to_vec();
            m1.extend_from_slice(&c1[e..e + 100 - ov]);
            pairs.push((m1, revcomp(&c1[e + 150..e + 250])));
        }
    }
    for i in 0..300 {
        let p = 8_000 + i * 37;
        pairs.push((c1[p..p + 100].to_vec(), revcomp(&c1[p + 200..p + 300])));
    }
    for i in 0..60 {
        let p = DUP + i * 3;
        pairs.push((c1[p..p + 100].to_vec(), revcomp(&c1[p + 150..p + 250])));
    }
    for i in 0..80 {
        let p = 14_000 + i * 41;
        let ins = 110 + i % 70; // mates overlapping by 30-90 bases
        pairs.push((
            c1[p..p + 100].to_vec(),
            revcomp(&c1[p + ins - 100..p + ins]),
        ));
    }
    for i in 0..60 {
        let (p, q) = (9_000 + i * 53, 1_500 + i * 97);
        pairs.push((c1[p..p + 100].to_vec(), revcomp(&c2[q..q + 100])));
        let mut m1 = c1[p + 3_000..p + 3_060].to_vec();
        m1.extend_from_slice(&c2[q + 4_000..q + 4_040]);
        pairs.push((m1, revcomp(&c2[q + 4_200..q + 4_300])));
    }
    for i in 0..40 {
        let p = 18_000 + i * 29;
        pairs.push((c1[p..p + 100].to_vec(), lcg_seq(7 + i as u32, 100)));
        pairs.push((lcg_seq(900 + i as u32, 100), lcg_seq(5_000 + i as u32, 100)));
    }
    let (r1, r2) = (fx.root.join("r1.fq"), fx.root.join("r2.fq"));
    let (mut f1, mut f2) = (
        fs::File::create(&r1).unwrap(),
        fs::File::create(&r2).unwrap(),
    );
    for (n, (a, b)) in pairs.iter().enumerate() {
        for (f, s) in [(&mut f1, a), (&mut f2, b)] {
            writeln!(f, "@p{n}").unwrap();
            f.write_all(s).unwrap();
            writeln!(f, "\n+\n{}", "I".repeat(s.len())).unwrap();
        }
    }
    (r1, r2)
}

/// Every output file under `out`, as bytes, minus what records the command
/// line, the time or the speed.
fn outputs(out: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut files = BTreeMap::new();
    let mut stack = vec![out.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                stack.push(p);
                continue;
            }
            let name = p.strip_prefix(out).unwrap().to_string_lossy().into_owned();
            let base = p.file_name().unwrap().to_string_lossy().into_owned();
            if base == "Log.out" || base == "Log.progress.out" || name.contains("_STARtmp") {
                continue;
            }
            let bytes = fs::read(&p).unwrap();
            let keep = |text: &[u8], drop: &dyn Fn(&str) -> bool| -> Vec<u8> {
                String::from_utf8_lossy(text)
                    .lines()
                    .filter(|l| !drop(l))
                    .collect::<Vec<_>>()
                    .join("\n")
                    .into_bytes()
            };
            let bytes = if base.ends_with(".bam") {
                let mut raw = Vec::new();
                MultiGzDecoder::new(&bytes[..])
                    .read_to_end(&mut raw)
                    .unwrap();
                // magic, l_text, header text: drop the text, it holds @PG CL.
                let l_text = u32::from_le_bytes(raw[4..8].try_into().unwrap()) as usize;
                let text = keep(&raw[8..8 + l_text], &|l| {
                    l.starts_with("@PG") || l.starts_with("@CO")
                });
                [text, raw[8 + l_text..].to_vec()].concat()
            } else if base.ends_with(".sam") {
                keep(&bytes, &|l| l.starts_with("@PG") || l.starts_with("@CO"))
            } else if base == "Log.final.out" {
                keep(&bytes, &|l| {
                    l.contains("Started")
                        || l.contains("Finished on")
                        || l.contains("Mapping speed")
                })
            } else {
                bytes
            };
            files.insert(name, bytes);
        }
    }
    files
}

fn run(
    fx: &Fixture,
    tag: &str,
    threads: &str,
    reads: &[&Path],
    args: &[&str],
) -> BTreeMap<String, Vec<u8>> {
    let out = fx.root.join(format!("{tag}_t{threads}"));
    fs::create_dir_all(&out).unwrap();
    cargo_bin_cmd!("rustar-aligner")
        .args(["--runMode", "alignReads", "--genomeDir"])
        .arg(&fx.genome_dir)
        .arg("--readFilesIn")
        .args(reads)
        .args(["--runThreadN", threads])
        .arg("--outFileNamePrefix")
        .arg(format!("{}/", out.display()))
        .args(args)
        .assert()
        .success();
    outputs(&out)
}

/// Runs `args` at 1, 3 and 8 threads and checks every file is the same.
/// Returns the 1-thread files, for the caller to check the fixture did its job.
fn assert_thread_invariant(
    fx: &Fixture,
    tag: &str,
    reads: &[&Path],
    args: &[&str],
) -> BTreeMap<String, Vec<u8>> {
    let one = run(fx, tag, "1", reads, args);
    for t in ["3", "8"] {
        let other = run(fx, tag, t, reads, args);
        assert_eq!(
            one.keys().collect::<Vec<_>>(),
            other.keys().collect::<Vec<_>>(),
            "{tag}: file set differs at {t} threads"
        );
        for (name, bytes) in &one {
            assert!(
                *bytes == other[name],
                "{tag}: {name} differs between 1 and {t} threads"
            );
        }
    }
    one
}

fn text<'a>(files: &'a BTreeMap<String, Vec<u8>>, name: &str) -> std::borrow::Cow<'a, str> {
    String::from_utf8_lossy(&files[name])
}

#[test]
fn paired_end_sam_with_unmapped_and_attributes() {
    let fx = fixture();
    let (r1, r2) = write_pairs(&fx);
    let one = assert_thread_invariant(
        &fx,
        "pe",
        &[&r1, &r2],
        &[
            "--outSAMunmapped",
            "Within",
            "--outSAMattributes",
            "NH",
            "HI",
            "AS",
            "nM",
            "NM",
            "MD",
            "jM",
            "jI",
            "MC",
            "--outSAMstrandField",
            "intronMotif",
        ],
    );
    let sam = text(&one, "Aligned.out.sam");
    assert!(
        sam.lines()
            .any(|l| l.split('\t').nth(5).is_some_and(|c| c.contains('N'))),
        "no spliced record"
    );
    assert!(sam.contains("NH:i:2"), "no multimapper");
    assert!(!text(&one, "SJ.out.tab").is_empty());
}

#[test]
fn sorted_bam_signal_quant_and_two_pass() {
    let fx = fixture();
    let (r1, r2) = write_pairs(&fx);
    let one = assert_thread_invariant(
        &fx,
        "quant",
        &[&r1, &r2],
        &[
            "--outSAMtype",
            "BAM",
            "SortedByCoordinate",
            "--outWigType",
            "bedGraph",
            "--quantMode",
            "TranscriptomeSAM",
            "GeneCounts",
            "--twopassMode",
            "Basic",
            // A small sort budget makes the sort spill runs to disk and merge them.
            "--limitBAMsortRAM",
            "200000",
        ],
    );
    for f in [
        "Aligned.sortedByCoord.out.bam",
        "Aligned.toTranscriptome.out.bam",
        "ReadsPerGene.out.tab",
        "Signal.UniqueMultiple.str1.out.bg",
    ] {
        assert!(one.contains_key(f), "missing {f}");
    }
}

#[test]
fn chimeric_by_sj_out_and_random_order() {
    let fx = fixture();
    let (r1, r2) = write_pairs(&fx);
    for (tag, extra) in [
        (
            "chim0",
            &[
                "--chimSegmentMin",
                "12",
                "--chimOutType",
                "Junctions",
                "WithinBAM",
                "--outSAMtype",
                "BAM",
                "Unsorted",
            ][..],
        ),
        (
            "chim10",
            &["--chimSegmentMin", "12", "--chimMultimapNmax", "10"][..],
        ),
        ("bysj", &["--outFilterType", "BySJout"][..]),
        (
            "random",
            &["--outMultimapperOrder", "Random", "--outSAMmultNmax", "1"][..],
        ),
        ("overlap", &["--peOverlapNbasesMin", "10"][..]),
    ] {
        let one = assert_thread_invariant(&fx, tag, &[&r1, &r2], extra);
        if tag.starts_with("chim") {
            assert!(
                !text(&one, "Chimeric.out.junction").is_empty(),
                "{tag}: no chimeric junction"
            );
        }
    }
}

#[test]
fn solo_counts() {
    let fx = fixture();
    let (cdna, _) = write_pairs(&fx);
    let whitelist: Vec<Vec<u8>> = (0..6).map(|i| lcg_seq(31 + i, 16)).collect();
    let wl = fx.root.join("whitelist.txt");
    fs::write(
        &wl,
        whitelist
            .iter()
            .map(|b| format!("{}\n", String::from_utf8_lossy(b)))
            .collect::<String>(),
    )
    .unwrap();
    let bc = fx.root.join("bc.fq");
    let n = fs::read_to_string(&cdna).unwrap().lines().count() / 4;
    let mut f = fs::File::create(&bc).unwrap();
    for i in 0..n {
        let mut s = whitelist[i % whitelist.len()].clone();
        s.extend(lcg_seq(10_000 + (i / 3) as u32, 10)); // a few UMIs repeat
        writeln!(
            f,
            "@p{i}\n{}\n+\n{}",
            String::from_utf8_lossy(&s),
            "I".repeat(26)
        )
        .unwrap();
    }
    let wl_s = wl.to_str().unwrap().to_string();
    let one = assert_thread_invariant(
        &fx,
        "solo",
        &[&cdna, &bc],
        &[
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            &wl_s,
            "--soloFeatures",
            "Gene",
            "GeneFull",
            "SJ",
            "--soloMultiMappers",
            "Uniform",
            "EM",
            "--outSAMtype",
            "BAM",
            "SortedByCoordinate",
            "--outSAMattributes",
            "NH",
            "HI",
            "CR",
            "UR",
            "CB",
            "UB",
            "GX",
            "GN",
        ],
    );
    assert!(
        one.keys().any(|k| k.ends_with("matrix.mtx")),
        "no solo matrix"
    );
}
