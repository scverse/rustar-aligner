//! Iteration order of a libstdc++ `std::unordered_map` with integer keys.
//!
//! STAR 2.7.11b's Linux binary is linked against libstdc++, and a few of its
//! outputs are written by walking an `unordered_map` (`CellReads.stats` rows,
//! `SoloReadFlagClass::flagCounts`). The order is deterministic: the hash of an
//! integer is the integer, its bucket is `key % bucket_count`, and the bucket
//! counts come from a fixed prime table. This replays the container's node list
//! so the same keys inserted in the same order come out in the same order.
//!
//! Only what those call sites use is modelled: `reserve`, insertion of a new
//! key, `clear` and iteration (`bits/hashtable.h`, `_Prime_rehash_policy` in
//! `hashtable_c++0x.cc`). `max_load_factor` is 1. The oracle is
//! `tests/libstdcxx_hash_oracle.cpp`.

use rustc_hash::FxHashMap as HashMap;

/// `__prime_list` from libstdc++'s `hashtable-aux.cc`, from its 7th entry
/// (`_M_next_bkt` searches from `__prime_list + 6`) up to 2^32, then the next
/// entry. Read from `_M_next_bkt` with g++.
///
/// shortcut: past 2^32 buckets every request gets the last entry, where
/// libstdc++ goes on to 2^64; upgrade if a map ever holds 4 billion keys.
#[allow(clippy::unreadable_literal)] // copied as printed
const PRIMES: [u64; 251] = [
    17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 103, 109, 113, 127,
    137, 139, 149, 157, 167, 179, 193, 199, 211, 227, 241, 257, 277, 293, 313, 337, 359, 383, 409,
    439, 467, 503, 541, 577, 619, 661, 709, 761, 823, 887, 953, 1031, 1109, 1193, 1289, 1381, 1493,
    1613, 1741, 1879, 2029, 2179, 2357, 2549, 2753, 2971, 3209, 3469, 3739, 4027, 4349, 4703, 5087,
    5503, 5953, 6427, 6949, 7517, 8123, 8783, 9497, 10273, 11113, 12011, 12983, 14033, 15173,
    16411, 17749, 19183, 20753, 22447, 24281, 26267, 28411, 30727, 33223, 35933, 38873, 42043,
    45481, 49201, 53201, 57557, 62233, 67307, 72817, 78779, 85229, 92203, 99733, 107897, 116731,
    126271, 136607, 147793, 159871, 172933, 187091, 202409, 218971, 236897, 256279, 277261, 299951,
    324503, 351061, 379787, 410857, 444487, 480881, 520241, 562841, 608903, 658753, 712697, 771049,
    834181, 902483, 976369, 1056323, 1142821, 1236397, 1337629, 1447153, 1565659, 1693859, 1832561,
    1982627, 2144977, 2320627, 2510653, 2716249, 2938679, 3179303, 3439651, 3721303, 4026031,
    4355707, 4712381, 5098259, 5515729, 5967347, 6456007, 6984629, 7556579, 8175383, 8844859,
    9569143, 10352717, 11200489, 12117689, 13109983, 14183539, 15345007, 16601593, 17961079,
    19431899, 21023161, 22744717, 24607243, 26622317, 28802401, 31160981, 33712729, 36473443,
    39460231, 42691603, 46187573, 49969847, 54061849, 58488943, 63278561, 68460391, 74066549,
    80131819, 86693767, 93793069, 101473717, 109783337, 118773397, 128499677, 139022417, 150406843,
    162723577, 176048909, 190465427, 206062531, 222936881, 241193053, 260944219, 282312799,
    305431229, 330442829, 357502601, 386778277, 418451333, 452718089, 489790921, 529899637,
    573292817, 620239453, 671030513, 725980837, 785430967, 849749479, 919334987, 994618837,
    1076067617, 1164186217, 1259520799, 1362662261, 1474249943, 1594975441, 1725587117, 1866894511,
    2019773507, 2185171673, 2364114217, 2557710269, 2767159799, 2993761039, 3238918481, 3504151727,
    3791104843, 4101556399, 4294967291, 6442450933,
];

const NIL: u32 = u32::MAX;
/// Node index of `_M_before_begin`.
const BEFORE_BEGIN: u32 = 0;

/// The node list and buckets of a libstdc++ `_Hashtable` with unique integer
/// keys. Values are kept by the caller; this only orders the keys.
pub struct StdUnorderedKeys {
    /// `keys[i]` is node `i`'s key; node 0 is `_M_before_begin`.
    keys: Vec<u64>,
    /// `_M_nxt` of each node.
    next: Vec<u32>,
    /// `_M_buckets`: the node before the bucket's first node, or [`NIL`].
    buckets: Vec<u32>,
    index: HashMap<u64, u32>,
    /// `_Prime_rehash_policy::_M_next_resize`.
    next_resize: u64,
}

impl Default for StdUnorderedKeys {
    fn default() -> Self {
        Self::new()
    }
}

impl StdUnorderedKeys {
    /// A default-constructed map: one bucket, nothing allocated.
    pub fn new() -> Self {
        Self {
            keys: vec![0],
            next: vec![NIL],
            buckets: vec![NIL],
            index: HashMap::default(),
            next_resize: 0,
        }
    }

    fn len(&self) -> u64 {
        self.index.len() as u64
    }

    /// `_Prime_rehash_policy::_M_next_bkt`, which also sets `_M_next_resize`.
    fn next_bkt(&mut self, n: u64) -> u64 {
        const FAST: [u64; 14] = [2, 2, 2, 3, 5, 5, 7, 7, 11, 11, 11, 11, 13, 13];
        if n < FAST.len() as u64 {
            if n == 0 {
                return 1;
            }
            self.next_resize = FAST[n as usize];
            return FAST[n as usize];
        }
        let last = PRIMES.len() - 1;
        let i = PRIMES[..last].partition_point(|&p| p < n);
        self.next_resize = if i == last { u64::MAX } else { PRIMES[i] };
        PRIMES[i]
    }

    /// `std::unordered_map::reserve(n)`.
    pub fn reserve(&mut self, n: u64) {
        let saved = self.next_resize;
        let n = n.max(self.len() + 1);
        let n = self.next_bkt(n);
        if n == self.buckets.len() as u64 {
            self.next_resize = saved;
        } else {
            self.rehash(n);
        }
    }

    /// `std::unordered_map::clear()`: the bucket count is kept.
    pub fn clear(&mut self) {
        self.keys.truncate(1);
        self.next.truncate(1);
        self.next[0] = NIL;
        self.buckets.fill(NIL);
        self.index.clear();
    }

    fn bucket(&self, node: u32) -> usize {
        (self.keys[node as usize] % self.buckets.len() as u64) as usize
    }

    /// `_M_rehash(n, true_type)`.
    fn rehash(&mut self, n: u64) {
        let mut buckets = vec![NIL; n as usize];
        let mut p = self.next[0];
        self.next[0] = NIL;
        let mut bbegin_bkt = 0usize;
        while p != NIL {
            let next = self.next[p as usize];
            let bkt = (self.keys[p as usize] % n) as usize;
            if buckets[bkt] == NIL {
                self.next[p as usize] = self.next[0];
                self.next[0] = p;
                buckets[bkt] = BEFORE_BEGIN;
                if self.next[p as usize] != NIL {
                    buckets[bbegin_bkt] = p;
                }
                bbegin_bkt = bkt;
            } else {
                let before = buckets[bkt] as usize;
                self.next[p as usize] = self.next[before];
                self.next[before] = p;
            }
            p = next;
        }
        self.buckets = buckets;
    }

    /// `operator[]` / `insert` of `key`: a new key goes in, an existing one is
    /// left where it is.
    pub fn insert(&mut self, key: u64) {
        if self.index.contains_key(&key) {
            return;
        }
        // `_M_need_rehash(bucket_count, element_count, 1)`.
        let (n_bkt, n_elt) = (self.buckets.len() as u64, self.len());
        if n_elt + 1 > self.next_resize {
            let min_bkts = (n_elt + 1).max(if self.next_resize == 0 { 11 } else { 0 });
            if min_bkts >= n_bkt {
                let n = self.next_bkt((min_bkts + 1).max(n_bkt * 2));
                self.rehash(n);
            } else {
                self.next_resize = n_bkt;
            }
        }
        let node = self.keys.len() as u32;
        self.keys.push(key);
        self.next.push(NIL);
        self.index.insert(key, node);
        // `_M_insert_bucket_begin`.
        let bkt = self.bucket(node);
        if self.buckets[bkt] == NIL {
            self.next[node as usize] = self.next[0];
            self.next[0] = node;
            let after = self.next[node as usize];
            if after != NIL {
                let b = self.bucket(after);
                self.buckets[b] = node;
            }
            self.buckets[bkt] = BEFORE_BEGIN;
        } else {
            let before = self.buckets[bkt] as usize;
            self.next[node as usize] = self.next[before];
            self.next[before] = node;
        }
    }

    /// The keys in iteration order.
    pub fn iter(&self) -> impl Iterator<Item = u64> + '_ {
        let mut p = self.next[0];
        std::iter::from_fn(move || {
            (p != NIL).then(|| {
                let k = self.keys[p as usize];
                p = self.next[p as usize];
                k
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write as _;

    /// Replay the oracle's operation language (`tests/libstdcxx_hash_oracle.cpp`).
    fn replay(ops: &str) -> String {
        let mut m = StdUnorderedKeys::new();
        let mut out = String::new();
        let mut it = ops.split_whitespace();
        while let Some(op) = it.next() {
            match op {
                "r" => m.reserve(it.next().unwrap().parse().unwrap()),
                "i" => m.insert(it.next().unwrap().parse().unwrap()),
                "c" => m.clear(),
                "p" => {
                    for k in m.iter() {
                        let _ = write!(out, "{k} ");
                    }
                    let _ = write!(out, "| {}#", m.buckets.len());
                }
                _ => panic!("{op}"),
            }
        }
        out
    }

    /// Outputs of `tests/libstdcxx_hash_oracle.cpp` built with g++ 16: the
    /// first insert sizes the table (13 buckets), a reserve sets it, and a
    /// rehash (13 to 29 buckets) survives `clear`, which keeps the buckets.
    #[test]
    fn matches_libstdcxx() {
        let cases = [
            (
                "i 5 i 16 i 27 i 1 i 12 i 23 i 7 i 3 i 14 i 25 i 9 i 30 p",
                "30 9 7 23 25 12 14 1 27 3 16 5 | 13#",
            ),
            ("r 30 i 31 i 62 i 2 i 33 i 4 p", "4 33 2 62 31 | 31#"),
            (
                "i 1 i 2 i 3 i 4 i 5 i 6 i 7 i 8 i 9 i 10 i 11 i 12 i 13 i 14 c i 40 i 13 i 27 p",
                "27 13 40 | 29#",
            ),
        ];
        for (ops, want) in cases {
            assert_eq!(replay(ops), want, "{ops}");
        }
    }

    #[test]
    #[ignore = "needs ORACLE_CASES/ORACLE_EXPECTED from tests/libstdcxx_hash_oracle.cpp"]
    fn matches_the_oracle_on_random_cases() {
        let cases = std::fs::read_to_string(std::env::var("ORACLE_CASES").unwrap()).unwrap();
        let want = std::fs::read_to_string(std::env::var("ORACLE_EXPECTED").unwrap()).unwrap();
        for (i, (c, w)) in cases.lines().zip(want.lines()).enumerate() {
            assert_eq!(replay(c), w, "case {i}");
        }
    }
}
