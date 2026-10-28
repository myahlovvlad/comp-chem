//! Generic scoring and comparison utilities: molecular similarity (via
//! `core_chem`'s ECFP-style fingerprints) and rank aggregation across
//! multiple scoring methods. Pose-level docking scores live in the
//! `docking` crate; this crate stays decoupled from any particular
//! scoring origin — it can combine docking energies, similarity scores,
//! or anything else expressed as `Vec<f64>` per item.

use core_chem::{dice, ecfp, tanimoto, MolGraph};

/// A scoring function over some input, producing a comparable `Output`.
/// Implementations register under a stable `name()` so results from
/// different methods can be combined (e.g. via [`consensus_rank`]).
pub trait ScoringFunction {
    type Input;
    type Output;
    fn name(&self) -> &'static str;
    fn score(&self, input: &Self::Input) -> Self::Output;
}

/// ECFP-style Tanimoto similarity between two molecules.
pub struct TanimotoSimilarity {
    pub radius: u32,
    pub n_bits: usize,
}

impl Default for TanimotoSimilarity {
    fn default() -> Self {
        Self { radius: 2, n_bits: 1024 }
    }
}

impl ScoringFunction for TanimotoSimilarity {
    type Input = (MolGraph, MolGraph);
    type Output = f64;

    fn name(&self) -> &'static str {
        "Tanimoto"
    }

    fn score(&self, (a, b): &(MolGraph, MolGraph)) -> f64 {
        tanimoto(&ecfp(a, self.radius, self.n_bits), &ecfp(b, self.radius, self.n_bits))
    }
}

/// ECFP-style Dice similarity between two molecules.
pub struct DiceSimilarity {
    pub radius: u32,
    pub n_bits: usize,
}

impl Default for DiceSimilarity {
    fn default() -> Self {
        Self { radius: 2, n_bits: 1024 }
    }
}

impl ScoringFunction for DiceSimilarity {
    type Input = (MolGraph, MolGraph);
    type Output = f64;

    fn name(&self) -> &'static str {
        "Dice"
    }

    fn score(&self, (a, b): &(MolGraph, MolGraph)) -> f64 {
        dice(&ecfp(a, self.radius, self.n_bits), &ecfp(b, self.radius, self.n_bits))
    }
}

/// Among `candidates`, finds the index most similar to `query` by Tanimoto
/// similarity, and that similarity value. `None` if `candidates` is empty.
pub fn most_similar(query: &MolGraph, candidates: &[MolGraph], radius: u32, n_bits: usize) -> Option<(usize, f64)> {
    let query_fp = ecfp(query, radius, n_bits);
    candidates
        .iter()
        .map(|c| tanimoto(&query_fp, &ecfp(c, radius, n_bits)))
        .enumerate()
        .max_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap())
}

/// How to combine per-item scores from multiple methods into one ranking.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RankMethod {
    /// Average each item's rank (1 = best) across methods; lower is better.
    AverageRank,
    /// Borda count: each method awards `n_items - rank` points per item,
    /// summed across methods; higher is better.
    Borda,
}

/// Combines per-method scores for the same set of items into one ranking.
///
/// `scores[method_index][item_index]`; every method must score every item.
/// `higher_is_better[method_index]` says which direction that method's raw
/// scores run (docking binding energies are typically "lower is better";
/// similarity scores are "higher is better") — ranking is computed from
/// that, not from the raw score magnitude, so methods on different scales
/// combine meaningfully.
///
/// # Panics
/// Panics if `scores.len() != higher_is_better.len()`, or if the methods'
/// score vectors don't all have the same length.
pub fn consensus_rank(scores: &[Vec<f64>], higher_is_better: &[bool], method: RankMethod) -> Vec<f64> {
    assert_eq!(scores.len(), higher_is_better.len());
    let n_items = scores.first().map(|s| s.len()).unwrap_or(0);
    assert!(scores.iter().all(|s| s.len() == n_items), "every method must score every item");

    // ranks[method][item] = 1-based rank within that method (1 = best).
    let mut ranks: Vec<Vec<usize>> = Vec::with_capacity(scores.len());
    for (method_scores, &better_high) in scores.iter().zip(higher_is_better) {
        let mut order: Vec<usize> = (0..n_items).collect();
        order.sort_by(|&a, &b| {
            let (sa, sb) = (method_scores[a], method_scores[b]);
            if better_high { sb.partial_cmp(&sa).unwrap() } else { sa.partial_cmp(&sb).unwrap() }
        });
        let mut rank_of = vec![0usize; n_items];
        for (position, &item) in order.iter().enumerate() {
            rank_of[item] = position + 1;
        }
        ranks.push(rank_of);
    }

    (0..n_items)
        .map(|item| {
            let item_ranks: Vec<usize> = ranks.iter().map(|r| r[item]).collect();
            match method {
                RankMethod::AverageRank => item_ranks.iter().sum::<usize>() as f64 / item_ranks.len() as f64,
                RankMethod::Borda => item_ranks.iter().map(|&r| (n_items - r) as f64).sum(),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use core_chem::parse_smiles;

    #[test]
    fn most_similar_picks_the_homologous_alcohol_over_benzene() {
        let ethanol = parse_smiles("CCO").unwrap();
        let candidates = [parse_smiles("c1ccccc1").unwrap(), parse_smiles("CCCO").unwrap()];
        let (idx, score) = most_similar(&ethanol, &candidates, 2, 1024).unwrap();
        assert_eq!(idx, 1, "propanol (index 1) should beat benzene (index 0)");
        assert!(score > 0.0);
    }

    #[test]
    fn most_similar_on_empty_candidates_is_none() {
        let ethanol = parse_smiles("CCO").unwrap();
        assert!(most_similar(&ethanol, &[], 2, 1024).is_none());
    }

    #[test]
    fn consensus_rank_agrees_when_both_methods_agree() {
        // method0: docking energy, lower is better -> item2 best, item0 worst.
        // method1: similarity, higher is better -> item2 best, item0 worst.
        let scores = vec![vec![10.0, 5.0, 1.0], vec![0.1, 0.5, 0.9]];
        let higher_is_better = vec![false, true];

        let avg = consensus_rank(&scores, &higher_is_better, RankMethod::AverageRank);
        assert_eq!(avg, vec![3.0, 2.0, 1.0]); // lower average rank = better; item2 wins

        let borda = consensus_rank(&scores, &higher_is_better, RankMethod::Borda);
        assert_eq!(borda, vec![0.0, 2.0, 4.0]); // higher Borda score = better; item2 wins
    }
}
