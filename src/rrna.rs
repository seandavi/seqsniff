//! Whole-read rRNA fraction from the embedded SILVA sketches (calibration E002).
//!
//! A k-mer is sketched if `splitmix64(canonical_2bit(kmer)) < 2^64 / SCALE`; a read is
//! rRNA if at least two of its sketched k-mers are in the reference. The hash and
//! encoding match `calibration/src/seqsniff_cal/rrna.py` bit for bit.

use std::sync::OnceLock;

pub const K: usize = 21;
pub const SCALE: u64 = 16;
pub const MIN_HITS: usize = 2;

static SSU_BYTES: &[u8] = include_bytes!("../reference/silva138.2_ssu_k21_s16_m5.u64");
static LSU_BYTES: &[u8] = include_bytes!("../reference/silva138.2_lsuonly_k21_s16_m5.u64");
static SRNA_BYTES: &[u8] = include_bytes!("../reference/rfam15.2_srna_k21_s16.u64");

fn to_u64s(b: &[u8]) -> Vec<u64> {
    b.chunks_exact(8)
        .map(|c| u64::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

/// SSU (16S/18S) sketch, sorted.
pub fn ssu() -> &'static [u64] {
    static R: OnceLock<Vec<u64>> = OnceLock::new();
    R.get_or_init(|| to_u64s(SSU_BYTES))
}

/// LSU-only (23S/28S minus any SSU k-mer) sketch, sorted.
pub fn lsu() -> &'static [u64] {
    static R: OnceLock<Vec<u64>> = OnceLock::new();
    R.get_or_init(|| to_u64s(LSU_BYTES))
}

/// Bacterial small-RNA sketch (Rfam tmRNA, 6S, RNase P, SRP; E018), sorted.
pub fn srna() -> &'static [u64] {
    static R: OnceLock<Vec<u64>> = OnceLock::new();
    R.get_or_init(|| to_u64s(SRNA_BYTES))
}

pub fn splitmix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58476D1CE4E5B9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

/// Canonical 2-bit k-mer values for every window without an ambiguous base.
pub fn canonical_kmers(seq: &[u8]) -> Vec<u64> {
    let mask = (1u64 << (2 * K)) - 1;
    let (mut fwd, mut rev, mut valid) = (0u64, 0u64, 0usize);
    let mut out = Vec::with_capacity(seq.len().saturating_sub(K - 1));
    for &b in seq {
        match code(b) {
            Some(c) => {
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << (2 * (K - 1)));
                valid += 1;
            }
            None => valid = 0,
        }
        if valid >= K {
            out.push(fwd.min(rev));
        }
    }
    out
}

pub fn sketch(seq: &[u8]) -> impl Iterator<Item = u64> {
    let limit = u64::MAX / SCALE + 1; // 2^64 / SCALE, as in the Python sketch
    canonical_kmers(seq)
        .into_iter()
        .map(splitmix64)
        .filter(move |&h| h < limit)
}

/// Whether a read is rRNA by this reference.
pub fn is_rrna(seq: &[u8], reference: &[u64]) -> bool {
    sketch(seq)
        .filter(|h| reference.binary_search(h).is_ok())
        .take(MIN_HITS)
        .count()
        >= MIN_HITS
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rc(s: &str) -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                _ => 'N',
            })
            .collect()
    }

    #[test]
    fn canonical_is_strand_independent() {
        let s = "ACGTTGCAAGGCTTAGCCGATNACGGATTACAGGCATTAGCCATG";
        let mut a = canonical_kmers(s.as_bytes());
        let mut b = canonical_kmers(rc(s).as_bytes());
        a.sort();
        b.sort();
        assert_eq!(a, b);
        assert!(canonical_kmers(b"ACGTNACGTNACGTN").is_empty());
    }

    #[test]
    fn references_load_sorted() {
        assert!(ssu().len() > 400_000 && lsu().len() > 100_000);
        assert!(ssu().windows(2).all(|w| w[0] < w[1]));
    }

    #[test]
    fn hash_matches_python() {
        // numpy: splitmix64(np.array([canonical 2-bit of "A"*21 == 0])) -> 0
        assert_eq!(splitmix64(0), 0);
        assert_eq!(splitmix64(1), 0x5692161d100b05e5); // the Python implementation gives the same
    }
}

/// Known controls (calibration E008): exact canonical 21-mers of PhiX174 and of the
/// synDNA spike-ins (Zaramela et al. 2022), sorted.
pub mod controls {
    use super::canonical_kmers;
    use std::sync::OnceLock;

    static PHIX_BYTES: &[u8] = include_bytes!("../reference/phix174_k21.u64");
    static SYNDNA_BYTES: &[u8] = include_bytes!("../reference/syndna_k21_derived.u64");
    pub const MIN_HITS: usize = 5;

    pub fn phix() -> &'static [u64] {
        static R: OnceLock<Vec<u64>> = OnceLock::new();
        R.get_or_init(|| super::to_u64s(PHIX_BYTES))
    }

    pub fn syndna() -> &'static [u64] {
        static R: OnceLock<Vec<u64>> = OnceLock::new();
        R.get_or_init(|| super::to_u64s(SYNDNA_BYTES))
    }

    /// At least MIN_HITS of the read's canonical 21-mers are in `set`.
    pub fn is_control(seq: &[u8], set: &[u64]) -> bool {
        canonical_kmers(seq)
            .iter()
            .filter(|k| set.binary_search(k).is_ok())
            .take(MIN_HITS)
            .count()
            >= MIN_HITS
    }
}
