//! False discovery rate control using double-competition (picked-peptide &
//! picked-protein) approaches
//!
//! Lin et al., https://pubmed.ncbi.nlm.nih.gov/36166314/
//! Savitski et al., https://pubmed.ncbi.nlm.nih.gov/25987413/

use crate::database::{IndexedDatabase, PeptideIx};
use crate::lfq::PrecursorId;
use crate::ml::kde::Estimator;
use crate::modification::ModId;
use crate::scoring::Feature;
use fnv::FnvHashMap;
use rayon::prelude::*;
use std::collections::HashMap;
use std::hash::BuildHasher;
use std::sync::Arc;

#[derive(Copy, Clone, Debug)]
pub struct Competition<Ix> {
    pub forward: f32,
    pub foward_ix: Option<Ix>,
    pub reverse: f32,
    pub reverse_ix: Option<Ix>,
}

struct Row<Ix> {
    ix: Ix,
    decoy: bool,
    score: f32,
    q: f32,
}

impl<Ix: Default + Send> Default for Competition<Ix> {
    fn default() -> Self {
        Self {
            forward: f32::MIN,
            reverse: f32::MIN,
            foward_ix: None,
            reverse_ix: None,
        }
    }
}

impl<Ix: Default + Send> Competition<Ix> {
    fn score(&self) -> f32 {
        self.forward.max(self.reverse)
    }

    fn is_decoy(&self) -> bool {
        self.reverse >= self.forward
    }

    fn fit_kde<K, B>(scores: &HashMap<K, Self, B>) -> Estimator {
        let (scores, decoys): (Vec<f64>, Vec<bool>) = scores
            .values()
            .map(|score| (score.score() as f64, score.is_decoy()))
            .unzip();
        crate::ml::kde::Builder::default().build(&scores, &decoys)
    }

    fn assign_q_value<K, B>(
        scores: HashMap<K, Self, B>,
        threshold: f32,
    ) -> (HashMap<Ix, f32, B>, usize)
    where
        K: Eq + std::hash::Hash + Send,
        Ix: Eq + std::hash::Hash,
        B: BuildHasher + Default + Send,
    {
        let estimator = Self::fit_kde(&scores);
        // When nearly every target beats its decoy, too few decoys are left to
        // fit a distribution. Count the winning decoys instead, unless the
        // search had no decoys at all: FDR can't be estimated in that case.
        let count_decoys =
            !estimator.is_finite() && scores.values().any(|comp| comp.reverse_ix.is_some());
        let mut scores = scores
            .into_par_iter()
            .flat_map(|(_, comp)| {
                let decoy_won = comp.is_decoy();
                [
                    (comp.foward_ix, false, comp.forward, false),
                    (comp.reverse_ix, true, comp.reverse, decoy_won),
                ]
            })
            .filter_map(|(ix, decoy, score, decoy_won)| {
                let pep = match count_decoys {
                    true => decoy_won as u8 as f32,
                    false => estimator.posterior_error(score as f64) as f32,
                };
                // `q` holds the PEP until it is replaced below
                ix.map(|ix| Row {
                    ix,
                    decoy,
                    score,
                    q: pep,
                })
            })
            .collect::<Vec<Row<Ix>>>();

        scores.par_sort_by(|a, b| b.score.total_cmp(&a.score));

        let mut decoy = 1.0;
        let mut target = 0.0;
        for score in scores.iter_mut() {
            // Cumulative sum of PEP ~ # of decoys
            decoy += score.q;
            if !score.decoy {
                target += 1.0;
            }
            score.q = decoy / target;
        }
        // Q-value is the minimum q-value at any given score threshold
        // `q = q[::-1].cummin()[::-1] in python`
        let mut q_min = 1.0f32;
        let mut passing = 0;
        for score in scores.iter_mut().rev() {
            q_min = q_min.min(score.q);
            score.q = q_min;
            if q_min <= threshold && !score.decoy {
                passing += 1;
            }
        }

        (
            scores
                .into_par_iter()
                .map(|score| (score.ix, score.q))
                .collect(),
            passing,
        )
    }
}

/// Sequence and modifications of a peptide, used to pair targets with decoys
type PeptideKey = (
    Arc<[u8]>,
    Box<[Option<ModId>]>,
    Option<ModId>,
    Option<ModId>,
);

pub fn picked_peptide(db: &IndexedDatabase, features: &mut [Feature]) -> usize {
    let mut map: FnvHashMap<PeptideKey, Competition<PeptideIx>> = FnvHashMap::default();
    for feat in features.iter() {
        let peptide = &db[feat.peptide_idx];
        // Only reverse the peptide sequence if we generated decoys ourselves
        let key = match db.generate_decoys && peptide.decoy {
            true => {
                let reversed = peptide.reverse();
                (
                    reversed.sequence,
                    reversed.modifications,
                    reversed.nterm,
                    reversed.cterm,
                )
            }
            false => (
                peptide.sequence.clone(),
                peptide.modifications.clone(),
                peptide.nterm,
                peptide.cterm,
            ),
        };

        let entry = map.entry(key).or_default();
        match peptide.decoy {
            true => {
                entry.reverse = entry.reverse.max(feat.discriminant_score);
                entry.reverse_ix = Some(feat.peptide_idx);
            }
            false => {
                entry.forward = entry.forward.max(feat.discriminant_score);
                entry.foward_ix = Some(feat.peptide_idx);
            }
        }
    }

    let (scores, passing) = Competition::assign_q_value(map, 0.01);

    features.par_iter_mut().for_each(|feat| {
        feat.peptide_q = scores[&feat.peptide_idx];
    });

    passing
}

pub fn picked_protein(db: &IndexedDatabase, features: &mut [Feature]) -> usize {
    // Critical: All non-proteotypic, non-unique, or shared peptides are discarded
    // else the assumptions of picked protein FDR are invalid. Shared peptides are
    // still reported, albeit with protein FDR = 1.0
    let mut map: FnvHashMap<_, Competition<String>> = FnvHashMap::default();
    for feat in features
        .iter()
        .filter(|x| db[x.peptide_idx].proteins.len() == 1)
    {
        let decoy = db[feat.peptide_idx].decoy;
        let entry = map.entry(&db[feat.peptide_idx].proteins).or_default();
        let proteins = db[feat.peptide_idx].proteins(&db.decoy_tag, db.generate_decoys);
        match decoy {
            true => {
                entry.reverse = entry.reverse.max(feat.discriminant_score);
                entry.reverse_ix = Some(proteins);
            }
            false => {
                entry.forward = entry.forward.max(feat.discriminant_score);
                entry.foward_ix = Some(proteins);
            }
        }
    }

    let (scores, passing) = Competition::assign_q_value(map, 0.01);

    features
        .par_iter_mut()
        .filter(|x| db[x.peptide_idx].proteins.len() == 1)
        .for_each(|feat| {
            let proteins = db[feat.peptide_idx].proteins(&db.decoy_tag, db.generate_decoys);
            feat.protein_q = scores[&proteins];
        });

    passing
}

pub fn picked_protein_group(db: &IndexedDatabase, features: &mut [Feature]) -> usize {
    // Critical: All non-proteotypic, non-unique, or shared peptides are discarded
    // else the assumptions of picked group FDR are invalid. Shared peptides are
    // still reported, albeit with protein group FDR = 1.0
    let mut map: FnvHashMap<_, Competition<String>> = FnvHashMap::default();
    for feat in features
        .iter()
        .filter(|x| x.num_protein_groups == 1 && x.protein_groups.is_some())
    {
        let decoy = db[feat.peptide_idx].decoy;
        let entry = map.entry(feat.protein_groups.clone()).or_default();
        match decoy {
            true => {
                entry.reverse = entry.reverse.max(feat.discriminant_score);
                entry.reverse_ix = feat.protein_groups.clone();
            }
            false => {
                entry.forward = entry.forward.max(feat.discriminant_score);
                entry.foward_ix = feat.protein_groups.clone();
            }
        }
    }

    let (scores, passing) = Competition::assign_q_value(map, 0.01);

    features
        .par_iter_mut()
        .filter(|x| x.num_protein_groups == 1 && x.protein_groups.is_some())
        .for_each(|feat| {
            let protein_groups = feat.protein_groups.as_deref().unwrap().to_string();
            feat.protein_group_q = scores[&protein_groups];
        });

    passing
}

pub fn picked_precursor(
    peaks: &mut FnvHashMap<(PrecursorId, bool), (crate::lfq::Peak, Vec<f64>)>,
) -> usize {
    // let mut map: FnvHashMap<PeptideIx, Competition<(PeptideIx, bool)>> = FnvHashMap::default();
    // for (key, (peak, _)) in peaks.iter() {
    //     let entry = map.entry(key.0).or_default();
    //     match key.1 {
    //         true => {
    //             entry.reverse = entry.reverse.max(peak.score as f32);
    //             entry.reverse_ix = Some(*key);
    //         }
    //         false => {
    //             entry.forward = entry.forward.max(peak.score as f32);
    //             entry.foward_ix = Some(*key);
    //         }
    //     }
    // }
    let mut scores = peaks
        .par_iter()
        .map(|(&(ix, decoy), (peak, _))| Row {
            ix,
            decoy,
            score: peak.score as f32,
            q: 1.0,
        })
        .collect::<Vec<_>>();

    scores.par_sort_by(|a, b| b.score.total_cmp(&a.score));

    let mut decoy = 1.0;
    let mut target = 0.0;
    for score in scores.iter_mut() {
        match score.decoy {
            true => decoy += 1.0,
            false => target += 1.0,
        };
        score.q = decoy / target;
    }
    // Q-value is the minimum q-value at any given score threshold
    // `q = q[::-1].cummin()[::-1] in python`
    let mut q_min = 1.0f32;
    let mut passing = 0;
    for score in scores.iter_mut().rev() {
        q_min = q_min.min(score.q);
        score.q = q_min;
        if q_min <= 0.05 && !score.decoy {
            passing += 1;
        }
    }

    let scores = scores
        .into_par_iter()
        .map(|score| ((score.ix, score.decoy), score.q))
        .collect::<FnvHashMap<_, _>>();

    peaks.par_iter_mut().for_each(|(ix, (peak, _))| {
        peak.q_value = scores[ix];
    });
    passing
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One competition per item, with the scores of the target and its decoy
    fn q_values(scores: &[(f32, Option<f32>)]) -> (FnvHashMap<String, f32>, usize) {
        let map = scores
            .iter()
            .enumerate()
            .map(|(ix, &(forward, reverse))| {
                let comp = Competition {
                    forward,
                    foward_ix: Some(format!("{}", ix)),
                    reverse: reverse.unwrap_or(f32::MIN),
                    reverse_ix: reverse.map(|_| format!("rev_{}", ix)),
                };
                (ix, comp)
            })
            .collect::<FnvHashMap<_, _>>();
        Competition::assign_q_value(map, 0.01)
    }

    #[test]
    fn every_target_beats_its_decoy() {
        let scores = (0..200)
            .map(|ix| (10.0 + ix as f32, Some(ix as f32 / 100.0)))
            .collect::<Vec<_>>();
        let (q, passing) = q_values(&scores);
        assert_eq!(passing, 200);
        assert!((0..200).all(|ix| q[&ix.to_string()] == 1.0 / 200.0));
    }

    #[test]
    fn single_decoy_wins() {
        let mut scores = (0..400)
            .map(|ix| (10.0 + ix as f32, Some(ix as f32 / 100.0)))
            .collect::<Vec<_>>();
        // The decoy outscores the 100 targets below it
        scores.push((1.0, Some(109.5)));
        let (q, passing) = q_values(&scores);
        assert_eq!(passing, 401);
        assert_eq!(q["399"], 1.0 / 300.0);
        assert_eq!(q["100"], 1.0 / 300.0);
        assert_eq!(q["99"], 2.0 / 401.0);
    }

    #[test]
    fn no_decoys_in_search() {
        let scores = (0..200).map(|ix| (ix as f32, None)).collect::<Vec<_>>();
        let (q, passing) = q_values(&scores);
        assert_eq!(passing, 0);
        assert!(q.values().all(|&q| q == 1.0));
    }
}
