use std::collections::{HashMap, HashSet};

use crate::seeding::*;
use crate::types::*;

pub struct KMerProfile {
    pub kmer_profile: HashMap<KMer, u64>,
    pub kmer_set: HashSet<KMer>,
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
        }
    }

    /// Select k such that k-mers in each eligible read are unique.
    /// Reads shorter than k (or with no valid k-mers) are skipped so a single
    /// tiny/corrupted read does not force k all the way to k_max.
    fn select_k(&self, reads_vec: &[String]) -> usize {
        let mut passed: Vec<bool> = vec![false; reads_vec.len()];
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
                let mut seen: HashSet<KMer> = HashSet::with_capacity(kmer_vec_i.len());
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

            if eligible_count == 0 || passed_count == eligible_count {
                break;
            }
            k += 1;
        }

        k
    }

    pub fn learn(&self, k: usize, reads_vec: &[String]) -> KMerProfile {
        let mut kmer_profile: HashMap<KMer, u64> = HashMap::new();
        let mut kmer_set: HashSet<KMer> = HashSet::new();

        for read in reads_vec.iter() {
            let kmer_vec = seq_to_kmer_vec(read, k, true);
            for kmer in kmer_vec.iter() {
                kmer_set.insert(*kmer);
                *kmer_profile.entry(*kmer).or_insert(0) += 1;
            }
        }

        KMerProfile {
            kmer_profile,
            kmer_set,
        }
    }

    /* BEAM SEARCH UTILITIES */
    fn beam_search_step(
        &self,
        frontier: &[(Vec<KMer>, f64)],
        profile: &KMerProfile,
        forward: bool,
        next_base_end: bool,
        ending_kmer: KMer,
    ) -> Vec<(Vec<KMer>, f64)> {
        let mut new_frontier: Vec<(Vec<KMer>, f64)> = Vec::new();

        for (kmer_vec, score) in frontier.iter() {
            let current_kmer = *kmer_vec.last().unwrap();
            let mut total_count: f64 = 0.0;

            let next_kmers = if forward {
                if next_base_end {
                    current_kmer.next_kmers_at_end(ending_kmer)
                } else {
                    current_kmer.next_kmers()
                }
            } else if next_base_end {
                current_kmer.prev_kmers_at_end(ending_kmer)
            } else {
                current_kmer.prev_kmers()
            };

            let next_valid_kmers = if next_base_end {
                if forward {
                    vec![current_kmer.next_kmer_end()]
                } else {
                    vec![current_kmer.prev_kmer_end()]
                }
            } else {
                next_kmers.clone()
            };

            for next_kmer in &next_kmers {
                if let Some(&count) = profile.kmer_profile.get(next_kmer) {
                    total_count += count as f64;
                }
            }

            for next_kmer in &next_valid_kmers {
                if let Some(&raw_count) = profile.kmer_profile.get(next_kmer) {
                    let count = raw_count as f64;
                    if count > 0.0 {
                        let new_score = score
                            + ((count + self.alpha) / (total_count + 4.0 * self.alpha)).log2();
                        let mut kmer_vec_new = kmer_vec.clone();
                        kmer_vec_new.push(*next_kmer);
                        new_frontier.push((kmer_vec_new, new_score));
                    }
                }
            }
        }

        // Sort once per step with deterministic tie-breaking by k-mer path.
        new_frontier.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        new_frontier.truncate(self.b);

        new_frontier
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
    ) -> (HashMap<String, f64>, bool) {
        let init_kmer = KMer::from_str(k, &"$".repeat(k));
        let goal_kmer = init_kmer;
        let mut frontier: Vec<(Vec<KMer>, f64)> = vec![(vec![init_kmer], 0.0)];

        if self.debug {
            for (kmer_vec, score) in frontier.iter() {
                println!(
                    "  Kmer vec: {}, score: {}",
                    self.path_to_sequence(kmer_vec, forward),
                    score
                );
            }
        }

        let mut completed = true;
        let mut made_progress = false;

        for step in 1..=target_length + k {
            if self.debug {
                println!("Step {}: ", step);
            }
            let new_frontier = self.beam_search_step(
                &frontier,
                profile,
                forward,
                step > target_length,
                goal_kmer,
            );
            if self.debug {
                for (kmer_vec, score) in new_frontier.iter() {
                    println!(
                        "  Kmer vec: {}, score: {}",
                        self.path_to_sequence(kmer_vec, forward),
                        score
                    );
                }
            }
            if new_frontier.is_empty() {
                completed = false;
                break;
            }
            made_progress = true;
            frontier = new_frontier;
        }

        // Failed on step 1: never extended beyond the initial sentinel k-mer.
        if !made_progress {
            return (HashMap::new(), false);
        }

        let reached_end = completed
            && frontier
                .iter()
                .any(|(kmer_vec, _)| kmer_vec.last() == Some(&goal_kmer));

        let mut sequence_scores: HashMap<String, f64> = HashMap::new();
        for (kmer_vec, score) in frontier.iter() {
            if reached_end && kmer_vec.last() != Some(&goal_kmer) {
                continue;
            }
            let sequence = self.path_to_sequence(kmer_vec, forward);
            sequence_scores
                .entry(sequence)
                .and_modify(|current_score| {
                    if *score > *current_score {
                        *current_score = *score;
                    }
                })
                .or_insert(*score);
        }

        (sequence_scores, reached_end)
    }

    pub fn path_to_sequence(&self, kmer_vec: &[KMer], forward: bool) -> String {
        if kmer_vec.is_empty() {
            return String::new();
        }

        if forward {
            let mut sequence: String = kmer_vec[0].to_string();
            for kmer in &kmer_vec[1..] {
                let base = kmer.last_nuc_as_u64();
                sequence.push(SEQ_TO_BYTE[base as usize] as char);
            }
            sequence
        } else {
            let mut sequence: String = kmer_vec[0].to_string();
            for kmer in &kmer_vec[1..] {
                let base = kmer.first_nuc_as_u64();
                sequence.insert(0, SEQ_TO_BYTE[base as usize] as char);
            }
            sequence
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
                // Never let an incomplete dead-end path outscore a complete path.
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

        // Deterministic selection: highest score wins, ties broken by lexicographically smallest sequence.
        let (raw_seq, best_score) = joint_scores
            .iter()
            .max_by(|a, b| a.1.total_cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .map(|(sequence, score)| (sequence.clone(), *score))
            .unwrap();

        let seq = raw_seq.trim_matches('$').to_string();

        // Report confidence 0.0 if reconstruction failed to reach both ends or produced an empty sequence.
        let confidence = if !reached_both_ends || seq.is_empty() {
            0.0
        } else {
            // Note: path scores are in log2 while softmax uses exp(), which is equivalent
            // to natural-log softmax with temperature T = ln(2) ~= 0.693.
            let exp_sum: f64 = joint_scores
                .values()
                .map(|&score| (score - best_score).exp())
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