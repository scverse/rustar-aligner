//! Coverage signal / `Signal.*.out.bg` bedGraph output (STAR `signalFromBAM.cpp`,
//! `--outWigType bedGraph`, stranded).
//!
//! The bedGraph writer was first ported from STAR-rs
//! `crates/star-align/src/star_wig.rs`. Per strand (str1 = forward, str2 =
//! reverse) two tracks accumulate: `Unique` (only `NH == 1` records, +1 per
//! covered base) and `UniqueMultiple` (every record, `+1/NH`). bedGraph
//! intervals are emitted wherever the coverage changes. Like STAR, which reads
//! them back from `Aligned.sortedByCoord.out.bam`, the tracks are folded from
//! the sorted BAM's records, in its order, as they are written
//! ([`Signal::add_record`]).
//!
//! Only `--outWigType bedGraph` (stranded, full-length) is implemented, matching
//! STAR-rs's own align-time scope: `wiggle`, `--outWigStrand Unstranded`, and the
//! `--outWigType` 2nd word (`read1_5p`/`read2`) selector are only available via
//! STAR's `--runMode inputAlignmentsFromBAM`, which neither STAR-rs nor
//! rustar-aligner implement at align time. `Parameters::validate` rejects them
//! loudly rather than silently emitting the wrong tracks.

use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;

/// Per-chromosome coverage for the two strands, `Unique` and `UniqueMultiple` tracks.
pub struct Signal {
    /// `[chr][strand] = (unique, unique_multiple)`, each `chr_len + 1` bases (STAR's trailing zero).
    per_chr: Vec<[(Vec<f64>, Vec<f64>); 2]>,
    chr_len: Vec<usize>,
    chr_name: Vec<String>,
    /// STAR's RPM counters: records with `NH == 1`, and the sum of `1/NH` over
    /// records with `NH > 1`.
    pub n_uniq: f64,
    pub n_mult: f64,
}

impl Signal {
    pub fn new(chr_name: &[String], chr_length: &[u64]) -> Self {
        let chr_len: Vec<usize> = chr_length.iter().map(|&l| l as usize).collect();
        let per_chr = chr_len
            .iter()
            .map(|&l| {
                [
                    (vec![0.0; l + 1], vec![0.0; l + 1]),
                    (vec![0.0; l + 1], vec![0.0; l + 1]),
                ]
            })
            .collect();
        Self {
            per_chr,
            chr_len,
            chr_name: chr_name.to_vec(),
            n_uniq: 0.0,
            n_mult: 0.0,
        }
    }

    /// Fold one record of the coordinate-sorted BAM, as STAR's `signalFromBAM`
    /// does while reading `Aligned.sortedByCoord.out.bam`. The per-base `+= 1/NH`
    /// must follow the BAM's record order: a sum of the same weights in another
    /// order can differ in the last bit, and the bedGraph splits a run on any
    /// change of value.
    pub fn add_record(&mut self, record: &RecordBuf) {
        let Some(chr) = record.reference_sequence_id() else {
            return; // unmapped (`tid < 0`)
        };
        let flags = record.flags().bits();
        let nh = record
            .data()
            .get(&Tag::ALIGNMENT_HIT_COUNT)
            .and_then(Value::as_int);
        // RPM counters (`signalFromBAM.cpp:22-30`): every record on a reference.
        match nh {
            Some(1) => self.n_uniq += 1.0,
            Some(n) if n > 1 => self.n_mult += 1.0 / n as f64,
            _ => {}
        }
        // Coverage (`:139-194`): duplicates skipped, no NH means NH=1, NH=0 skipped.
        if flags & 0x400 != 0 {
            return;
        }
        let nh = nh.unwrap_or(1);
        if nh == 0 {
            return;
        }
        let strand = usize::from((flags & 0x10 != 0) == (flags & 0x80 == 0));
        let (uniq, umult) = {
            let s = &mut self.per_chr[chr][strand];
            (&mut s.0, &mut s.1)
        };
        let w = 1.0 / nh as f64;
        let mut g = record.alignment_start().map_or(0, |p| usize::from(p) - 1);
        for op in record.cigar().as_ref() {
            match op.kind() {
                Kind::Deletion | Kind::Skip => g += op.len(),
                Kind::Match => {
                    for p in g..g + op.len() {
                        if nh == 1 {
                            uniq[p] += 1.0;
                        }
                        umult[p] += w;
                    }
                    g += op.len();
                }
                _ => {}
            }
        }
    }

    /// bedGraph text for one track (`unique = true` for the `Unique` track, else
    /// `UniqueMultiple`) on one strand (0 = str1, 1 = str2), un-normalized
    /// (`--outWigNorm None`). STAR emits `chr start end value` per constant-coverage run.
    pub fn bedgraph(&self, unique: bool, strand: usize) -> String {
        self.bedgraph_fmt(unique, strand, fmt_g6)
    }

    /// bedGraph text normalized to reads-per-million (`--outWigNorm RPM`): each
    /// coverage value is scaled by `norm` (`1e6 / nReadsUnique`) and printed with 5
    /// decimals, matching STAR.
    pub fn bedgraph_rpm(&self, unique: bool, strand: usize, norm: f64) -> String {
        self.bedgraph_fmt(unique, strand, |v| format!("{:.5}", v * norm))
    }

    /// The shared bedGraph run-length emitter; `fmt` renders one coverage value.
    fn bedgraph_fmt(&self, unique: bool, strand: usize, fmt: impl Fn(f64) -> String) -> String {
        use std::fmt::Write as _;
        let mut out = String::new();
        for chr in 0..self.chr_len.len() {
            let track = if unique {
                &self.per_chr[chr][strand].0
            } else {
                &self.per_chr[chr][strand].1
            };
            let mut prev = 0.0f64;
            for ig in 0..=self.chr_len[chr] {
                let new = if ig < track.len() { track[ig] } else { 0.0 };
                // Exact comparison is intentional: `new`/`prev` are read back
                // unmodified from the accumulator, so a run boundary is a real
                // change, not float noise (clippy::float_cmp).
                #[allow(clippy::float_cmp)]
                let changed = new != prev;
                if changed {
                    if prev != 0.0 {
                        let _ = writeln!(out, "{}\t{}", ig, fmt(prev));
                    }
                    if new != 0.0 {
                        let _ = write!(out, "{}\t{}\t", self.chr_name[chr], ig);
                    }
                    prev = new;
                }
            }
        }
        out
    }
}

/// Format a coverage value like C++'s default `ostream` for `--outWigNorm None`:
/// `%g` with 6 significant digits (NOT 6 decimal places). Integers print without a
/// decimal point; for `|v| >= 1` the number of fractional digits is
/// `5 - floor(log10|v|)` (so a total of 6 significant digits), then trailing zeros
/// and a trailing `.` are stripped. Values `|v| < 1` keep 6 fractional digits (the
/// leading `0.` does not count toward significant digits at these magnitudes).
/// Coverage sums are small and positive, so the scientific branch of `%g` never
/// triggers here.
pub(crate) fn fmt_g6(v: f64) -> String {
    // Exact comparison is intentional: this checks whether `v` is a whole number
    // (to print it without a decimal point), not an approximate-equality test
    // (clippy::float_cmp).
    #[allow(clippy::float_cmp)]
    let is_integer = v == v.trunc();
    if is_integer && v.abs() < 1e15 {
        return format!("{}", v as i64);
    }
    let decimals = if v.abs() >= 1.0 {
        (5 - v.abs().log10().floor() as i64).max(0) as usize
    } else {
        6
    };
    let mut s = format!("{v:.decimals$}");
    while s.ends_with('0') {
        s.pop();
    }
    if s.ends_with('.') {
        s.pop();
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record::cigar::Op;

    /// A record on chr 0 at 0-based `start` with `cigar` and `NH = nh`.
    fn rec(start: usize, cigar: &[(Kind, usize)], flags: u16, nh: i32) -> RecordBuf {
        RecordBuf::builder()
            .set_flags(Flags::from(flags))
            .set_reference_sequence_id(0)
            .set_alignment_start((start + 1).try_into().unwrap())
            .set_cigar(cigar.iter().map(|&(k, l)| Op::new(k, l)).collect())
            .set_data(
                [(Tag::ALIGNMENT_HIT_COUNT, Value::from(nh))]
                    .into_iter()
                    .collect(),
            )
            .build()
    }

    fn sig() -> Signal {
        Signal::new(&["chrI".to_string()], &[100])
    }

    #[test]
    fn fmt_g6_matches_cpp_percent_g() {
        assert_eq!(fmt_g6(1.0), "1");
        assert_eq!(fmt_g6(5.0), "5");
        assert_eq!(fmt_g6(0.5), "0.5");
        assert_eq!(fmt_g6(1.0 + 1.0 / 3.0), "1.33333");
        assert_eq!(fmt_g6(1.0 / 3.0), "0.333333");
        assert_eq!(fmt_g6(12.0 + 5.0 / 6.0), "12.8333");
        assert_eq!(fmt_g6(100.0 + 1.0 / 3.0), "100.333");
    }

    #[test]
    fn unique_and_multimapper_weights() {
        let mut s = sig();
        s.add_record(&rec(10, &[(Kind::Match, 5)], 0, 1));
        s.add_record(&rec(20, &[(Kind::Match, 2)], 0, 2));
        assert_eq!(s.bedgraph(true, 0), "chrI\t10\t15\t1\n");
        assert_eq!(s.bedgraph(false, 0), "chrI\t10\t15\t1\nchrI\t20\t22\t0.5\n");
        assert_eq!((s.n_uniq, s.n_mult), (1.0, 0.5));
    }

    #[test]
    fn cigar_gaps_and_clips() {
        let mut s = sig();
        // 2S3M1I2M4N2M1D1M: soft clip and insertion take no genome, N and D skip it.
        let cigar = [
            (Kind::SoftClip, 2),
            (Kind::Match, 3),
            (Kind::Insertion, 1),
            (Kind::Match, 2),
            (Kind::Skip, 4),
            (Kind::Match, 2),
            (Kind::Deletion, 1),
            (Kind::Match, 1),
        ];
        s.add_record(&rec(10, &cigar, 0, 1));
        assert_eq!(
            s.bedgraph(true, 0),
            "chrI\t10\t15\t1\nchrI\t19\t21\t1\nchrI\t22\t23\t1\n"
        );
    }

    #[test]
    fn strand_from_flags_and_skipped_records() {
        let mut s = sig();
        s.add_record(&rec(10, &[(Kind::Match, 1)], 0x40, 1)); // mate1 forward: str1
        s.add_record(&rec(20, &[(Kind::Match, 1)], 0x80, 1)); // mate2 forward: str2
        s.add_record(&rec(30, &[(Kind::Match, 1)], 0x10, 1)); // SE reverse: str2
        s.add_record(&rec(40, &[(Kind::Match, 1)], 0x80 | 0x10, 1)); // mate2 reverse: str1
        s.add_record(&rec(50, &[(Kind::Match, 1)], 0x400, 1)); // duplicate: no coverage
        s.add_record(&rec(60, &[(Kind::Match, 1)], 0, 0)); // NH=0: nothing
        assert_eq!(s.bedgraph(true, 0), "chrI\t10\t11\t1\nchrI\t40\t41\t1\n");
        assert_eq!(s.bedgraph(true, 1), "chrI\t20\t21\t1\nchrI\t30\t31\t1\n");
        // The duplicate still counts for RPM, as in STAR's counting pass.
        assert_eq!(s.n_uniq, 5.0);
    }

    /// STAR's `I 2051546 2051547 9.99368` + `I 2051547 2051549 9.99368` (C. elegans,
    /// issue #407): the same weights summed in record order give two doubles, so
    /// STAR writes two runs with one printed value. Summed per read they are equal.
    #[test]
    fn runs_follow_sorted_record_order() {
        let (a, b) = (1.0 / 3.0, 1.0 / 4.0);
        let sum = |w: &[f64]| w.iter().fold(0.0, |acc, x| acc + x);
        let at0: Vec<f64> = [vec![a; 20], vec![b; 13]].concat();
        let at1: Vec<f64> = [vec![a; 19], vec![b; 13], vec![a]].concat();
        assert_ne!(sum(&at0), sum(&at1));

        let mut s = sig();
        // 19 NH=3 over both bases, one NH=3 over base 10 only, 13 NH=4 over both,
        // then one NH=3 starting at base 11: sorted by start, like the BAM.
        for _ in 0..19 {
            s.add_record(&rec(10, &[(Kind::Match, 2)], 0, 3));
        }
        s.add_record(&rec(10, &[(Kind::Match, 1)], 0, 3));
        for _ in 0..13 {
            s.add_record(&rec(10, &[(Kind::Match, 2)], 0, 4));
        }
        s.add_record(&rec(11, &[(Kind::Match, 1)], 0, 3));
        assert_eq!(
            s.bedgraph(false, 0),
            "chrI\t10\t11\t9.91667\nchrI\t11\t12\t9.91667\n"
        );
    }
}
