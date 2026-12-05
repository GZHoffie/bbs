use crate::types::*;
use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Copy)]
pub struct KMer {
    k: usize,

    // represent k-mer using 3 u64 objects.
    seq1: u64,
    seq2: u64,
    seq3: u64,
}

impl KMer {
    #[inline]
    fn mask(k: usize) -> u64 {
        if k >= 64 {
            u64::MAX
        } else {
            (1u64 << k) - 1
        }
    }

    pub fn new(k: usize) -> Self {
        if k == 0 || k > 64 {
            panic!("K-mer length must be in 1..=64, got {}", k);
        }

        KMer {
            k,
            seq1: 0,
            seq2: 0,
            seq3: 0,
        }
    }

    pub fn from_str(k: usize, kmer_str: &str) -> Self {
        if kmer_str.len() > k {
            panic!("K-mer string length does not match k");
        }

        let mut kmer = KMer::new(k);

        for b in kmer_str.bytes() {
            let nuc_code = BYTE_TO_SEQ[b as usize];
            assert!(
                nuc_code != INVALID_BASE,
                "Invalid base '{}' in k-mer string",
                b as char
            );
            let nuc = nuc_code as u64;

            let nuc1 = nuc & 1;
            let nuc2 = (nuc >> 1) & 1;
            let nuc3 = (nuc >> 2) & 1;

            kmer.seq1 = (kmer.seq1 << 1) | nuc1;
            kmer.seq2 = (kmer.seq2 << 1) | nuc2;
            kmer.seq3 = (kmer.seq3 << 1) | nuc3;
        }

        kmer
    }

    /// Return the last nucleotide of the k-mer as a u64, where A=0, C=1, G=2, T=3, $=4.
    pub fn last_nuc_as_u64(&self) -> u64 {
        let nuc1 = self.seq1 & 1;
        let nuc2 = self.seq2 & 1;
        let nuc3 = self.seq3 & 1;

        (nuc3 << 2) | (nuc2 << 1) | nuc1
    }

    pub fn first_nuc_as_u64(&self) -> u64 {
        let shift = self.k - 1;
        let nuc1 = (self.seq1 >> shift) & 1;
        let nuc2 = (self.seq2 >> shift) & 1;
        let nuc3 = (self.seq3 >> shift) & 1;

        (nuc3 << 2) | (nuc2 << 1) | nuc1
    }

    /// Stack-allocated next k-mers (A, C, G, T) with zero heap allocation.
    #[inline]
    pub fn next_kmers_array(&self) -> [KMer; 4] {
        let mask = Self::mask(self.k);
        let s1 = (self.seq1 << 1) & mask;
        let s2 = (self.seq2 << 1) & mask;
        let s3 = (self.seq3 << 1) & mask;
        [
            KMer { k: self.k, seq1: s1,     seq2: s2,     seq3: s3 }, // A
            KMer { k: self.k, seq1: s1 | 1, seq2: s2,     seq3: s3 }, // C
            KMer { k: self.k, seq1: s1,     seq2: s2 | 1, seq3: s3 }, // G
            KMer { k: self.k, seq1: s1 | 1, seq2: s2 | 1, seq3: s3 }, // T
        ]
    }

    /// KMer objects that can be the next k-mer in the de Bruijn graph,
    /// by shifting the current k-mer and adding a new nucleotide at the end.
    pub fn next_kmers(&self) -> Vec<KMer> {
        self.next_kmers_array().to_vec()
    }

    /// Return the next k-mers of self, including the '$' end marker when appropriate.
    pub fn next_kmers_at_end(&self, ending_kmer: KMer) -> Vec<KMer> {
        if *self == ending_kmer {
            return Vec::new();
        } else if self.last_nuc_as_u64() == END_MARKER as u64 {
            return vec![self.next_kmer_end()];
        }

        let mut next_kmers = self.next_kmers();
        next_kmers.push(self.next_kmer_end());
        next_kmers
    }

    pub fn neighbor_kmers_last_base(&self) -> Vec<KMer> {
        self.next_kmers()
    }

    pub fn neighbor_kmers_first_base(&self) -> Vec<KMer> {
        self.prev_kmers()
    }

    /// Next k-mer formed by shifting left and appending the end marker ('$').
    pub fn next_kmer_end(&self) -> KMer {
        let mask = Self::mask(self.k);
        let nuc1 = (END_MARKER & 1) as u64;
        let nuc2 = ((END_MARKER >> 1) & 1) as u64;
        let nuc3 = ((END_MARKER >> 2) & 1) as u64;

        KMer {
            k: self.k,
            seq1: ((self.seq1 << 1) | nuc1) & mask,
            seq2: ((self.seq2 << 1) | nuc2) & mask,
            seq3: ((self.seq3 << 1) | nuc3) & mask,
        }
    }

    #[inline]
    fn update_with_nuc_code(&mut self, nuc_code: u8) {
        let mask = Self::mask(self.k);
        let nuc_f = nuc_code as u64;

        let nuc1 = nuc_f & 1;
        let nuc2 = (nuc_f >> 1) & 1;
        let nuc3 = (nuc_f >> 2) & 1;

        self.seq1 = ((self.seq1 << 1) | nuc1) & mask;
        self.seq2 = ((self.seq2 << 1) | nuc2) & mask;
        self.seq3 = ((self.seq3 << 1) | nuc3) & mask;
    }

    /// Stack-allocated previous k-mers (A, C, G, T) with zero heap allocation.
    #[inline]
    pub fn prev_kmers_array(&self) -> [KMer; 4] {
        let mask = Self::mask(self.k);
        let top = 1u64 << (self.k - 1);
        let s1 = (self.seq1 >> 1) & mask;
        let s2 = (self.seq2 >> 1) & mask;
        let s3 = (self.seq3 >> 1) & mask;
        [
            KMer { k: self.k, seq1: s1,       seq2: s2,       seq3: s3 }, // A
            KMer { k: self.k, seq1: s1 | top, seq2: s2,       seq3: s3 }, // C
            KMer { k: self.k, seq1: s1,       seq2: s2 | top, seq3: s3 }, // G
            KMer { k: self.k, seq1: s1 | top, seq2: s2 | top, seq3: s3 }, // T
        ]
    }

    pub fn prev_kmers(&self) -> Vec<KMer> {
        self.prev_kmers_array().to_vec()
    }

    /// Same logic as next_kmers_at_end, in the reverse direction.
    pub fn prev_kmers_at_end(&self, ending_kmer: KMer) -> Vec<KMer> {
        if *self == ending_kmer {
            return Vec::new();
        } else if self.first_nuc_as_u64() == END_MARKER as u64 {
            return vec![self.prev_kmer_end()];
        }

        let mut prev_kmers = self.prev_kmers();
        prev_kmers.push(self.prev_kmer_end());
        prev_kmers
    }

    pub fn prev_kmer_end(&self) -> KMer {
        let mask = Self::mask(self.k);
        let shift = self.k - 1;
        let nuc1 = (END_MARKER & 1) as u64;
        let nuc2 = ((END_MARKER >> 1) & 1) as u64;
        let nuc3 = ((END_MARKER >> 2) & 1) as u64;

        KMer {
            k: self.k,
            seq1: ((self.seq1 >> 1) | (nuc1 << shift)) & mask,
            seq2: ((self.seq2 >> 1) | (nuc2 << shift)) & mask,
            seq3: ((self.seq3 >> 1) | (nuc3 << shift)) & mask,
        }
    }

    
}
impl fmt::Display for KMer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut buf = [0u8; 64];
        for (idx, slot) in buf[..self.k].iter_mut().enumerate() {
            let shift = self.k - 1 - idx;
            let nuc1 = (self.seq1 >> shift) & 1;
            let nuc2 = (self.seq2 >> shift) & 1;
            let nuc3 = (self.seq3 >> shift) & 1;
            let nuc = (nuc3 << 2) | (nuc2 << 1) | nuc1;
            *slot = SEQ_TO_BYTE[nuc as usize];
        }
        let s = std::str::from_utf8(&buf[..self.k]).expect("SEQ_TO_BYTE always yields valid ASCII");
        f.write_str(s)
    }
}

/// Compute the k-mer vector for a given string (forward strand).
/// Any window containing a non-ACGT/U (or non-$ when padded) byte is skipped
/// instead of silently mapping unknown characters like 'N' to 'A'.
pub fn seq_to_kmer_vec(seq: &str, k: usize, append_end: bool) -> Vec<KMer> {
    if k == 0 || k > 64 || seq.len() < k {
        return Vec::new();
    }

    let padded_seq_owned;
    let padded_seq = if append_end {
        padded_seq_owned = format!("{}{}{}", "$".repeat(k), seq, "$".repeat(k));
        padded_seq_owned.as_str()
    } else {
        seq
    };

    let padded_seq_bytes = padded_seq.as_bytes();
    let mut kmer_vec: Vec<KMer> = Vec::with_capacity(padded_seq_bytes.len().saturating_sub(k - 1));

    let mut rolling_kmer = KMer::new(k);
    let mut valid_run: usize = 0;

    for &b in padded_seq_bytes {
        let nuc_code = BYTE_TO_SEQ[b as usize];
        if nuc_code == INVALID_BASE {
            valid_run = 0;
            rolling_kmer = KMer::new(k);
            continue;
        }
        rolling_kmer.update_with_nuc_code(nuc_code);
        valid_run += 1;
        if valid_run >= k {
            kmer_vec.push(rolling_kmer);
        }
    }

    kmer_vec
}

pub fn _qual_to_log_prob(qual: u8) -> f64 {
    let q_score = (qual as i32) - 33;
    let prob_error = 10f64.powf(-(q_score as f64) / 10.0);
    let prob_correct = 1.0 - prob_error;
    prob_correct.ln()
}

pub fn qual_to_weight(qual: u8) -> f64 {
    let q_score = (qual as i32) - 33;
    let prob_error = 10f64.powf(-(q_score as f64) / 10.0);
    1.0 - prob_error
}

pub fn qual_edge_kmers(qual: &str, k: usize) -> (f64, f64) {
    if k == 0 || qual.len() < k {
        return (0.0, 0.0);
    }

    let qual_bytes = qual.as_bytes();

    let first_kmer_qual: f64 = (0..k).map(|i| _qual_to_log_prob(qual_bytes[i])).sum::<f64>().exp();
    let last_kmer_qual: f64 = (qual.len() - k..qual.len()).map(|i| _qual_to_log_prob(qual_bytes[i])).sum::<f64>().exp();

    (first_kmer_qual, last_kmer_qual)
}

pub fn qual_to_kmer_vec(qual: &str, k: usize) -> Vec<f64> {
    if k == 0 || qual.len() < k {
        return Vec::new();
    }

    let mut kmer_vec: Vec<f64> = Vec::with_capacity(qual.len() - k + 1);
    let qual_vec: Vec<f64> = qual.bytes().map(_qual_to_log_prob).collect();

    let mut rolling_kmer: f64 = 0.0;
    for &q in &qual_vec[..k - 1] {
        rolling_kmer += q;
    }

    for i in (k - 1)..qual_vec.len() {
        rolling_kmer += qual_vec[i];
        if i >= k {
            rolling_kmer -= qual_vec[i - k];
        }
        kmer_vec.push(rolling_kmer.exp());
    }

    kmer_vec
}

pub fn kmer_to_index(kmer: &str) -> u64 {
    let mut res: u64 = 0;
    for b in kmer.bytes() {
        let nuc = BYTE_TO_SEQ[b as usize] as u64;
        res = (res << 2) | nuc;
    }
    res
}

pub fn index_to_kmer(kmer: u64, k: usize) -> String {
    let mut kmer_str = String::new();
    for i in (0..k).rev() {
        let nuc = (kmer >> (i * 2)) & 3;
        kmer_str.push(SEQ_TO_BYTE[nuc as usize] as char);
    }
    kmer_str
}