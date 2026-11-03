//! Templates add only unanimous boundaries inside otherwise unresolved intervals.
use super::resources::{Knowledge, TemplateRegion};
use super::{catalog_match, fixed_match, sequence_entropy, Candidate};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Completion {
    pub status: String,
    pub added_boundaries: Vec<usize>,
    pub common_boundaries: Vec<usize>,
    pub alternative_ids: Vec<String>,
    pub supported_templates: usize,
    pub available_templates: usize,
}
fn normalized(regions: &[TemplateRegion]) -> Vec<TemplateRegion> {
    let mut result: Vec<TemplateRegion> = Vec::new();
    for r in regions {
        if let Some(last) = result.last_mut() {
            if let (Some(a), Some(b)) = (&mut last.sequence, &r.sequence) {
                if !a.is_empty() && !b.is_empty() {
                    a.push_str(b);
                    last.min_len += r.min_len;
                    last.max_len += r.max_len;
                    continue;
                }
            }
        }
        result.push(r.clone());
    }
    result
}
fn project(
    regions: &[TemplateRegion],
    extent: usize,
) -> (Vec<(usize, usize, TemplateRegion)>, BTreeSet<usize>) {
    let mut result = Vec::new();
    let mut boundaries = BTreeSet::new();
    let mut cursor = 0;
    for original in regions {
        if cursor >= extent {
            break;
        }
        if cursor > 0 {
            boundaries.insert(cursor);
        }
        let end = extent.min(cursor.saturating_add(original.min_len));
        if end > cursor {
            let mut r = original.clone();
            if let Some(s) = &mut r.sequence {
                s.truncate(end - cursor);
            }
            if r.min_len != r.max_len || end - cursor != r.min_len {
                r.catalogs.clear();
            }
            result.push((cursor, end, r));
        }
        if original.min_len != original.max_len {
            break;
        }
        cursor = cursor.saturating_add(original.min_len);
        if cursor < extent {
            boundaries.insert(cursor);
        }
    }
    (result, boundaries)
}
pub(super) fn complete(
    candidate: &mut Candidate,
    parts: &[Vec<&[u8]>; 2],
    knowledge: &Knowledge,
) -> Result<()> {
    let mut accepted = Vec::new();
    for template in &knowledge.templates {
        let (regions, _) = project(&normalized(&template.regions), candidate.observed_extent);
        let mut joint = parts.each_ref().map(|p| vec![true; p.len()]);
        let mut score = 0.;
        let mut count = 0;
        let mut supported = true;
        for (start, end, r) in regions {
            let width = end - start;
            let fixed = r
                .sequence
                .as_ref()
                .filter(|s| width >= 8 && sequence_entropy(s.as_bytes()) >= 1.);
            let catalogs: Vec<_> = knowledge
                .catalogs
                .iter()
                .filter(|c| r.catalogs.contains(&c.sha256) && c.width == width)
                .collect();
            let bits = if fixed.is_some() {
                2. * width as f64
            } else if !catalogs.is_empty() {
                (2. * width as f64
                    - (catalogs.iter().map(|c| c.codes.len()).sum::<usize>() as f64).log2())
                .max(0.)
            } else {
                0.
            };
            if fixed.is_none() && bits < 4. {
                continue;
            }
            count += 1;
            let masks = parts.each_ref().map(|p| {
                p.iter()
                    .map(|s| {
                        if let Some(word) = fixed {
                            fixed_match(s, start, word.as_bytes())
                        } else {
                            catalogs.iter().any(|c| {
                                catalog_match(
                                    s,
                                    start,
                                    c,
                                    r.orientation.as_deref() == Some("reverse_complement"),
                                )
                                .is_some()
                            })
                        }
                    })
                    .collect::<Vec<_>>()
            });
            let support = (0..2)
                .map(|i| masks[i].iter().filter(|b| **b).count() as f64 / parts[i].len() as f64)
                .fold(1., f64::min);
            supported &= support >= if fixed.is_some() { 0.25 } else { 0.5 };
            score += support * bits;
            for i in 0..2 {
                for (a, b) in joint[i].iter_mut().zip(&masks[i]) {
                    *a &= b;
                }
            }
        }
        supported &= count > 0
            && (0..2).all(|i| {
                joint[i].iter().filter(|b| **b).count() as f64 / parts[i].len() as f64 >= 0.1
            });
        if supported {
            accepted.push((template, score));
        }
    }
    accepted.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.id.cmp(&b.0.id)));
    let alternatives: Vec<_> = accepted
        .first()
        .map(|(_, best)| {
            accepted
                .iter()
                .filter(|(_, score)| best - score <= 1f64.max(best * 0.05))
                .collect()
        })
        .unwrap_or_default();
    let mut common = None;
    for (t, _) in &alternatives {
        let (_, boundaries) = project(&t.regions, candidate.observed_extent);
        common = Some(match common {
            None => boundaries,
            Some(previous) => boundaries.intersection(&previous).copied().collect(),
        });
    }
    let common = common.unwrap_or_default();
    let mut added = Vec::new();
    let mut regions = Vec::new();
    for r in &candidate.regions {
        let mut cuts = vec![r.start];
        if r.class == "unresolved" {
            cuts.extend(
                common
                    .iter()
                    .copied()
                    .filter(|p| r.start < *p && *p < r.end),
            );
        }
        cuts.push(r.end);
        for w in cuts.windows(2) {
            let mut r = r.clone();
            if w[0] != r.start {
                r.start_evidence = Some("template_prior".into());
                added.push(w[0]);
            }
            r.start = w[0];
            r.end = w[1];
            regions.push(r);
        }
    }
    candidate.regions = regions;
    candidate.template_completion = Completion {
        status: if alternatives.is_empty() {
            "fallback"
        } else if alternatives.len() > 1 {
            "ambiguous"
        } else {
            "supported"
        }
        .into(),
        added_boundaries: added,
        common_boundaries: common.into_iter().collect(),
        alternative_ids: alternatives.iter().map(|(t, _)| t.id.clone()).collect(),
        supported_templates: accepted.len(),
        available_templates: knowledge.templates.len(),
    };
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    fn region(minimum: usize, maximum: usize, sequence: Option<&str>) -> TemplateRegion {
        serde_json::from_value(json!({"min_len":minimum,"max_len":maximum,"sequence_type":if sequence.is_some(){"fixed"}else{"random"},"sequence":sequence})).unwrap()
    }
    #[test]
    fn normalization_preserves_empty_leaf_separators_and_original_boundaries() {
        let leaves = vec![
            region(4, 4, Some("ACGT")),
            region(0, 0, Some("")),
            region(4, 4, Some("ACGT")),
        ];
        assert_eq!(normalized(&leaves).len(), 3);
        let leaves = vec![region(4, 4, Some("ACGT")), region(4, 4, Some("ACGT"))];
        assert_eq!(normalized(&leaves)[0].sequence.as_deref(), Some("ACGTACGT"));
        assert_eq!(project(&leaves, 8).1, BTreeSet::from([4]));
    }
    #[test]
    fn projection_stops_at_zero_minimum_variable_regions() {
        let leaves = vec![
            region(8, 8, Some("ACGTACGT")),
            region(0, 100, None),
            region(8, 8, Some("ACGTACGT")),
        ];
        let (regions, bounds) = project(&leaves, 24);
        assert_eq!(regions.len(), 1);
        assert_eq!(bounds, BTreeSet::from([8]));
    }
}
