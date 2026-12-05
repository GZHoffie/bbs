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

    #[test]
    fn test_fractional_select_k_resists_repetitive_junk_read() {
        let truth = "ACGTCTGAAGCTTAGCGATCGTAGCTAACCGTTAGCGATC".to_string();
        let mut reads = vec![truth.clone(); 9];
        // One junk read consisting purely of repeats.
        reads.push("A".repeat(truth.len()));

        let strict_kmc = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false)
            .with_k_pass_ratio(1.0);
        let robust_kmc = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false)
            .with_k_pass_ratio(0.9);

        let (_strict_seq, strict_k, _, _) = strict_kmc.find_consensus(truth.len(), &reads);
        let (robust_seq, robust_k, _, robust_conf) = robust_kmc.find_consensus(truth.len(), &reads);

        assert_eq!(robust_seq, truth);
        assert!(robust_conf > 0.5);
        assert!(
            robust_k < strict_k,
            "Expected robust k ({}) < strict k ({})",
            robust_k,
            strict_k
        );
    }

    #[test]
    fn test_confidence_temperature_scaling() {
        // 3 copies of r1 vs 1 copy of r2 creates competing paths with unequal scores.
        let r1 = "ACGTCTGAAGCTTAGCGATC".to_string();
        let r2 = "ACGTCTGAACCTTAGCGATC".to_string();
        let reads = vec![r1.clone(), r1.clone(), r1, r2];

        let sharp = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false)
            .with_confidence_temp(0.2);
        let soft = crate::markov_chain::KMarkovChain::new(4, 62, 20, 1.0, true, false)
            .with_confidence_temp(2.0);

        let (seq_sharp, _, _, conf_sharp) = sharp.find_consensus(20, &reads);
        let (seq_soft, _, _, conf_soft) = soft.find_consensus(20, &reads);

        assert_eq!(seq_sharp, seq_soft);
        assert!(
            conf_sharp > conf_soft,
            "Lower temperature should yield higher confidence ({} vs {})",
            conf_sharp,
            conf_soft
        );
    }
}