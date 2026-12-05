use std::cmp::Ordering;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::seeding::*;
use crate::types::*;

pub struct KMerProfile {
    pub kmer_profile: FxHashMap<KMer, u64>,
}

#[derive(Clone, Copy)]
struct BeamNode {
    kmer: KMer,
    parent: Option<usize>,
}

struct BeamState {
    arena: Vec<BeamNode>,
    frontier: Vec<(usize, f64)>,
    new_frontier: Vec<(usize, f64)>,
}

#[derive(Clone)]
pub struct KMarkovChain {
    // Range of k
    pub k_min: usize,
    pub k_max: usize,

    // Number of paths to keep in the beam search
    pub b: usize,

    // Pseudo-count for the kmer profile
    pub alpha: f64,

    // Whether to use a double-sided de Bruijn graph (i.e., search in both directions)
    pub double_sided: bool,

    // Debug mode
    pub debug: bool,

    // Fraction of eligible reads required to have unique k-mers in select_k, in (0.0, 1.0]
    pub k_pass_ratio: f64,

    // Softmax temperature (natural-log scale) for confidence scoring
    pub confidence_temp: f64,
}

impl KMarkovChain {
    pub fn new(
        k_min: usize,
        k_max: usize,
        b: usize,
        alpha: f64,
        double_sided: bool,
        debug: bool,
    ) -> Self {
        KMarkovChain {
            k_min,
            k_max,
            b,
            alpha,
            double_sided,
            debug,
            k_pass_ratio: 0.9,
            confidence_temp: std::f64::consts::LN_2,
        }
    }

    pub fn with_k_pass_ratio(mut self, ratio: f64) -> Self {
        self.k_pass_ratio = ratio;
        self
    }

    pub fn with_confidence_temp(mut self, temp: f64) -> Self {
        self.confidence_temp = temp;
        self
    }

    /// Select k such that k-mers in at least `k_pass_ratio` of eligible reads are unique.
    /// Reads shorter than k (or with no valid k-mers) are skipped so a single
    /// tiny/corrupted read does not force k all the way to k_max.
    fn select_k(&self, reads_vec: &[String]) -> usize {
        let mut passed: Vec<bool> = vec![false; reads_vec.len()];
        let mut seen: FxHashSet<KMer> = FxHashSet::default();
        let mut k = self.k_min;

        while k < self.k_max {
            let mut eligible_count = 0usize;
            let mut passed_count = 0usize;

            for (i, read) in reads_vec.iter().enumerate() {
                if read.len() < k {
                    continue;
                }
                if passed[i] {
                    eligible_count += 1;
                    passed_count += 1;
                    continue;
                }

                let kmer_vec_i = seq_to_kmer_vec(read, k, false);
                if kmer_vec_i.is_empty() {
                    continue;
                }

                eligible_count += 1;
                seen.clear();
                let mut is_unique = true;
                for kmer in &kmer_vec_i {
                    if !seen.insert(*kmer) {
                        is_unique = false;
                        break;
                    }
                }

                if is_unique {
                    passed[i] = true;
                    passed_count += 1;
                }
            }

            if eligible_count == 0 {
                break;
            }
            let pass_fraction_met = if self.k_pass_ratio >= 1.0 {
                passed_count == eligible_count
            } else {
                (passed_count as f64) / (eligible_count as f64) + 1e-12 >= self.k_pass_ratio
            };
            if pass_fraction_met {
                break;
            }
            k += 1;
        }

        k
    }

    pub fn learn(&self, k: usize, reads_vec: &[String]) -> KMerProfile {
        let mut kmer_profile: FxHashMap<KMer, u64> = FxHashMap::default();

        for read in reads_vec.iter() {
            let kmer_vec = seq_to_kmer_vec(read, k, true);
            for kmer in kmer_vec {
                *kmer_profile.entry(kmer).or_insert(0) += 1;
            }
        }

        KMerProfile { kmer_profile }
    }

    /// Deterministic lexicographical comparison of two arena paths from root to leaf.
    /// Only invoked on rare exact floating-point score ties.
    fn cmp_arena_paths(arena: &[BeamNode], mut a: usize, mut b: usize) -> Ordering {
        if a == b {
            return Ordering::Equal;
        }
        let mut path_a = Vec::new();
        let mut path_b = Vec::new();
        loop {
            path_a.push(arena[a].kmer);
            match arena[a].parent {
                Some(p) => a = p,
                None => break,
            }
        }
        loop {
            path_b.push(arena[b].kmer);
            match arena[b].parent {
                Some(p) => b = p,
                None => break,
            }
        }
        path_a.iter().rev().cmp(path_b.iter().rev())
    }

    /// Expand one beam search step using the parent-pointer arena.
    fn beam_search_step(
        &self,
        state: &mut BeamState,
        profile: &KMerProfile,
        forward: bool,
        next_base_end: bool,
        ending_kmer: KMer,
    ) {
        let BeamState {
            arena,
            frontier,
            new_frontier,
        } = state;
        new_frontier.clear();
        let alpha = self.alpha;
        let four_alpha = 4.0 * alpha;

        if !next_base_end {
            for &(node_idx, score) in frontier.iter() {
                let current_kmer = arena[node_idx].kmer;
                let neighbors = if forward {
                    current_kmer.next_kmers_array()
                } else {
                    current_kmer.prev_kmers_array()
                };

                let mut counts = [0u64; 4];
                let mut total_count = 0.0f64;
                for (i, kmer) in neighbors.iter().enumerate() {
                    if let Some(&c) = profile.kmer_profile.get(kmer) {
                        counts[i] = c;
                        total_count += c as f64;
                    }
                }

                let denom = total_count + four_alpha;
                for i in 0..4 {
                    if counts[i] > 0 {
                        let new_score = score + ((counts[i] as f64 + alpha) / denom).log2();
                        let child_idx = arena.len();
                        arena.push(BeamNode {
                            kmer: neighbors[i],
                            parent: Some(node_idx),
                        });
                        new_frontier.push((child_idx, new_score));
                    }
                }
            }
        } else {
            for &(node_idx, score) in frontier.iter() {
                let current_kmer = arena[node_idx].kmer;
                let end_kmer = if forward {
                    current_kmer.next_kmer_end()
                } else {
                    current_kmer.prev_kmer_end()
                };

                let end_count = profile.kmer_profile.get(&end_kmer).copied().unwrap_or(0);
                if end_count == 0 {
                    continue;
                }

                let mut total_count = 0.0f64;
                if current_kmer != ending_kmer {
                    let already_ending = if forward {
                        current_kmer.last_nuc_as_u64() == END_MARKER as u64
                    } else {
                        current_kmer.first_nuc_as_u64() == END_MARKER as u64
                    };
                    total_count += end_count as f64;
                    if !already_ending {
                        let acgt = if forward {
                            current_kmer.next_kmers_array()
                        } else {
                            current_kmer.prev_kmers_array()
                        };
                        for kmer in &acgt {
                            if let Some(&c) = profile.kmer_profile.get(kmer) {
                                total_count += c as f64;
                            }
                        }
                    }
                }

                let new_score =
                    score + ((end_count as f64 + alpha) / (total_count + four_alpha)).log2();
                let child_idx = arena.len();
                arena.push(BeamNode {
                    kmer: end_kmer,
                    parent: Some(node_idx),
                });
                new_frontier.push((child_idx, new_score));
            }
        }

        new_frontier.sort_unstable_by(|a, b| {
            b.1.total_cmp(&a.1)
                .then_with(|| Self::cmp_arena_paths(arena, a.0, b.0))
        });
        new_frontier.truncate(self.b);
    }

    fn arena_path_to_sequence(arena: &[BeamNode], mut node_idx: usize, forward: bool) -> String {
        let mut bytes: Vec<u8> = Vec::new();
        if forward {
            loop {
                let node = arena[node_idx];
                match node.parent {
                    Some(p) => {
                        bytes.push(SEQ_TO_BYTE[node.kmer.last_nuc_as_u64() as usize]);
                        node_idx = p;
                    }
                    None => {
                        let root_str = node.kmer.to_string();
                        bytes.extend(root_str.as_bytes().iter().rev().copied());
                        break;
                    }
                }
            }
            bytes.reverse();
        } else {
            loop {
                let node = arena[node_idx];
                match node.parent {
                    Some(p) => {
                        bytes.push(SEQ_TO_BYTE[node.kmer.first_nuc_as_u64() as usize]);
                        node_idx = p;
                    }
                    None => {
                        let root_str = node.kmer.to_string();
                        bytes.extend_from_slice(root_str.as_bytes());
                        break;
                    }
                }
            }
        }
        String::from_utf8(bytes).expect("SEQ_TO_BYTE always yields valid ASCII")
    }

    /// Returns `(sequence_scores, reached_end)`.
    /// `reached_end` is true only if at least one path reached `goal_kmer` (`'$' * k`)
    /// after `target_length + k` steps.
    pub fn beam_search(
        &self,
        k: usize,
        profile: &KMerProfile,
        target_length: usize,
        forward: bool,
    ) -> (FxHashMap<String, f64>, bool) {
        let init_kmer = KMer::from_str(k, &"$".repeat(k));
        let goal_kmer = init_kmer;

        let total_steps = target_length + k;
        let mut arena: Vec<BeamNode> = Vec::with_capacity(self.b * total_steps + 1);
        arena.push(BeamNode {
            kmer: init_kmer,
            parent: None,
        });

        let mut frontier: Vec<(usize, f64)> = Vec::with_capacity(self.b);
        frontier.push((0, 0.0));
        let new_frontier: Vec<(usize, f64)> = Vec::with_capacity(self.b * 4);

        let mut state = BeamState {
            arena,
            frontier,
            new_frontier,
        };

        if self.debug {
            for &(node_idx, score) in &state.frontier {
                println!(
                    "  Kmer vec: {}, score: {}",
                    Self::arena_path_to_sequence(&state.arena, node_idx, forward),
                    score
                );
            }
        }

        let mut completed = true;
        let mut made_progress = false;

        for step in 1..=total_steps {
            if self.debug {
                println!("Step {}: ", step);
            }
            self.beam_search_step(
                &mut state,
                profile,
                forward,
                step > target_length,
                goal_kmer,
            );
            if self.debug {
                for &(node_idx, score) in &state.new_frontier {
                    println!(
                        "  Kmer vec: {}, score: {}",
                        Self::arena_path_to_sequence(&state.arena, node_idx, forward),
                        score
                    );
                }
            }
            if state.new_frontier.is_empty() {
                completed = false;
                break;
            }
            made_progress = true;
            std::mem::swap(&mut state.frontier, &mut state.new_frontier);
        }

        if !made_progress {
            return (FxHashMap::default(), false);
        }

        let reached_end = completed
            && state
                .frontier
                .iter()
                .any(|&(node_idx, _)| state.arena[node_idx].kmer == goal_kmer);

        let mut sequence_scores: FxHashMap<String, f64> = FxHashMap::default();
        for &(node_idx, score) in &state.frontier {
            if reached_end && state.arena[node_idx].kmer != goal_kmer {
                continue;
            }
            let sequence = Self::arena_path_to_sequence(&state.arena, node_idx, forward);
            sequence_scores
                .entry(sequence)
                .and_modify(|current_score| {
                    if score > *current_score {
                        *current_score = score;
                    }
                })
                .or_insert(score);
        }

        (sequence_scores, reached_end)
    }

    pub fn path_to_sequence(&self, kmer_vec: &[KMer], forward: bool) -> String {
        if kmer_vec.is_empty() {
            return String::new();
        }

        if forward {
            let mut sequence =
                String::with_capacity(kmer_vec[0].to_string().len() + kmer_vec.len() - 1);
            sequence.push_str(&kmer_vec[0].to_string());
            for kmer in &kmer_vec[1..] {
                let base = kmer.last_nuc_as_u64();
                sequence.push(SEQ_TO_BYTE[base as usize] as char);
            }
            sequence
        } else {
            let mut bytes: Vec<u8> = Vec::with_capacity(kmer_vec.len() * 2);
            for kmer in kmer_vec[1..].iter().rev() {
                let base = kmer.first_nuc_as_u64();
                bytes.push(SEQ_TO_BYTE[base as usize]);
            }
            bytes.extend_from_slice(kmer_vec[0].to_string().as_bytes());
            String::from_utf8(bytes).expect("SEQ_TO_BYTE always yields valid ASCII")
        }
    }

    /// Reconstruct consensus sequence.
    /// Returns `(sequence, chosen_k, best_path_weight, confidence)`.
    /// If no path reaches both ends, confidence is reported as `0.0`.
    pub fn find_consensus(
        &self,
        target_length: usize,
        reads_vec: &[String],
    ) -> (String, usize, f64, f64) {
        if reads_vec.is_empty() {
            return (String::new(), 0, 0.0, 0.0);
        }

        let k = self.select_k(reads_vec);
        let chosen_k = k + 1;

        let profile = self.learn(chosen_k, reads_vec);

        let (fwd_scores, fwd_complete) = self.beam_search(chosen_k, &profile, target_length, true);

        let (joint_scores, reached_both_ends) = if self.double_sided {
            let (bwd_scores, bwd_complete) =
                self.beam_search(chosen_k, &profile, target_length, false);
            match (fwd_complete, bwd_complete) {
                (true, true) => {
                    let mut merged = fwd_scores;
                    for (sequence, score) in bwd_scores {
                        merged
                            .entry(sequence)
                            .and_modify(|current_score| {
                                if score > *current_score {
                                    *current_score = score;
                                }
                            })
                            .or_insert(score);
                    }
                    (merged, true)
                }
                (true, false) => (fwd_scores, true),
                (false, true) => (bwd_scores, true),
                (false, false) => {
                    let mut merged = fwd_scores;
                    for (sequence, score) in bwd_scores {
                        merged
                            .entry(sequence)
                            .and_modify(|current_score| {
                                if score > *current_score {
                                    *current_score = score;
                                }
                            })
                            .or_insert(score);
                    }
                    (merged, false)
                }
            }
        } else {
            (fwd_scores, fwd_complete)
        };

        if joint_scores.is_empty() {
            return (String::new(), chosen_k, 0.0, 0.0);
        }

        let (raw_seq, best_score) = joint_scores
            .iter()
            .max_by(|a, b| a.1.total_cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .map(|(sequence, score)| (sequence.clone(), *score))
            .unwrap();

        let seq = raw_seq.trim_matches('$').to_string();

        let confidence = if !reached_both_ends || seq.is_empty() {
            0.0
        } else {
            // Path scores are in log2. Multiplying by ln(2) converts to natural log,
            // and dividing by confidence_temp applies softmax temperature T.
            // When confidence_temp == ln(2), scale == 1.0 (exact original behavior).
            let scale = std::f64::consts::LN_2 / self.confidence_temp;
            let exp_sum: f64 = joint_scores
                .values()
                .map(|&score| ((score - best_score) * scale).exp())
                .sum();
            if exp_sum == 0.0 || !exp_sum.is_finite() {
                0.0
            } else {
                1.0 / exp_sum
            }
        };

        (seq, chosen_k, best_score, confidence)
    }
}