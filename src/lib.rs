pub mod seeding;
pub mod types;
pub mod consensus;
pub mod markov_chain;
pub mod cmdline;

#[cfg(test)]
mod tests {
    use crate::seeding::*;

    #[test]
    fn test_kmer_from_str() {
        let kmer_str = "ACGT";
        let kmer = KMer::from_str(4, kmer_str);
        assert_eq!(kmer.to_string(), "ACGT");
    }

    #[test]
    fn test_next_kmer() {
        let kmer_str = "$$$$";
        let kmer = KMer::from_str(4, kmer_str);
        let next_kmers: Vec<String> = kmer
            .next_kmers()
            .iter()
            .map(|k| k.to_string())
            .collect();
        assert_eq!(next_kmers, vec!["$$$A", "$$$C", "$$$G", "$$$T"]);
    }

    #[test]
    fn test_seq_to_kmer_vec_skips_n() {
        let kmers: Vec<String> = seq_to_kmer_vec("ACGTNCGTA", 4, false)
            .iter()
            .map(|k| k.to_string())
            .collect();
        // No k-mer containing 'N' (or silently converted to 'A') should appear.
        assert_eq!(kmers, vec!["ACGT", "CGTA"]);
    }

    #[test]
    fn test_kmer_max_length_63_and_64() {
        let s63 = "A".repeat(63);
        let k63 = KMer::from_str(63, &s63);
        assert_eq!(k63.to_string(), s63);
        assert_eq!(k63.next_kmers().len(), 4);

        let s64 = "C".repeat(64);
        let k64 = KMer::from_str(64, &s64);
        assert_eq!(k64.to_string(), s64);
        assert_eq!(k64.next_kmers().len(), 4);
    }

    #[test]
    fn test_short_read_does_not_give_confidence_one() {
        let kmc = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false);
        let reads = vec!["ACG".to_string()];
        let (seq, _k, _weight, conf) = kmc.find_consensus(20, &reads);
        assert!(seq.is_empty());
        assert_eq!(conf, 0.0);
    }

    #[test]
    fn test_short_read_mixed_with_good_reads() {
        let kmc = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false);
        let truth = "ACGTACGTACGTTGCATGCATGCA".to_string();
        let reads = vec![truth.clone(), truth.clone(), truth.clone(), "ACG".to_string()];
        let (seq, _k, _weight, conf) = kmc.find_consensus(truth.len(), &reads);
        assert_eq!(seq, truth);
        assert!(conf > 0.5);
    }

    #[test]
    fn test_target_length_shorter_than_true_flags_zero_confidence() {
        let kmc = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false);
        let truth = "ACGTACGTACGTTGCATGCATGCACTGACTGACTGACTGA".to_string();
        let reads = vec![truth.clone(), truth.clone(), truth.clone()];
        let (_seq, _k, _weight, conf) = kmc.find_consensus(15, &reads);
        assert_eq!(conf, 0.0);
    }

    #[test]
    fn test_deterministic_consensus() {
        let kmc = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false);
        // Two equally frequent reads force an exact score tie.
        let r1 = "ACGTACGTACGTTGCATGCA".to_string();
        let r2 = "TGCATGCATGCAACGTACGT".to_string();
        let reads = vec![r1, r2];
        let first = kmc.find_consensus(20, &reads);
        for _ in 0..10 {
            assert_eq!(kmc.find_consensus(20, &reads), first);
        }
    }
}