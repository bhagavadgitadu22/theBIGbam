//! Batch-local parent links and first-occurrence isoform selection.
//!
//! Cross-batch reconciliation remains in DbWriter::finish_annotation_import.

use std::collections::{HashMap, HashSet};

use crate::types::FeatureAnnotation;

pub(super) struct AnnotationRelationships {
    pub(super) ids: Vec<i64>,
    pub(super) parent_ids: Vec<Option<i64>>,
    pub(super) main_isoforms: Vec<Option<bool>>,
}

pub(super) fn resolve(annotations: &[FeatureAnnotation], offset: i64) -> AnnotationRelationships {
    let ids: Vec<i64> = (offset + 1..=offset + annotations.len() as i64).collect();
    let mut self_key_to_id: HashMap<String, i64> = HashMap::new();
    for (ann, &id) in annotations.iter().zip(ids.iter()) {
        if let Some(sk) = &ann.self_key {
            self_key_to_id.entry(sk.clone()).or_insert(id);
        }
    }

    let parent_ids: Vec<Option<i64>> = annotations
        .iter()
        .map(|ann| {
            ann.parent_key
                .as_ref()
                .and_then(|pk| self_key_to_id.get(pk).copied())
        })
        .collect();

    let main_isoforms = select_main_isoforms(annotations, &ids, &parent_ids);
    AnnotationRelationships {
        ids,
        parent_ids,
        main_isoforms,
    }
}

fn select_main_isoforms(
    annotations: &[FeatureAnnotation],
    ids: &[i64],
    parent_ids: &[Option<i64>],
) -> Vec<Option<bool>> {
    let main_mrna_ids = first_mrna_ids(annotations, ids);
    let main_flat_ids = first_flat_ids(annotations, ids, parent_ids);
    annotations
        .iter()
        .enumerate()
        .map(|(i, ann)| {
            if ann.qualifiers.get("locus_tag").is_none() {
                return None;
            }
            let id = ids[i];
            if ann.feature_type == "mRNA" {
                return Some(main_mrna_ids.contains(&id));
            }
            if let Some(pid) = parent_ids[i] {
                return Some(main_mrna_ids.contains(&pid));
            }
            Some(main_flat_ids.contains(&id))
        })
        .collect()
}

fn first_mrna_ids(annotations: &[FeatureAnnotation], ids: &[i64]) -> HashSet<i64> {
    let mut main_mrna_ids: HashSet<i64> = HashSet::new();
    let mut seen_mrna_locus: HashSet<String> = HashSet::new();
    for (ann, &id) in annotations.iter().zip(ids.iter()) {
        if ann.feature_type != "mRNA" {
            continue;
        }
        if let Some(lt) = ann.qualifiers.get("locus_tag") {
            if seen_mrna_locus.insert(lt.clone()) {
                main_mrna_ids.insert(id);
            }
        }
    }

    main_mrna_ids
}

fn first_flat_ids(
    annotations: &[FeatureAnnotation],
    ids: &[i64],
    parent_ids: &[Option<i64>],
) -> HashSet<i64> {
    let mut main_flat_ids: HashSet<i64> = HashSet::new();
    let mut seen_flat: HashSet<(String, String)> = HashSet::new();
    for (i, (ann, &id)) in annotations.iter().zip(ids.iter()).enumerate() {
        if parent_ids[i].is_some() || ann.feature_type == "mRNA" {
            continue;
        }
        if let Some(lt) = ann.qualifiers.get("locus_tag") {
            let key = (lt.clone(), ann.feature_type.clone());
            if seen_flat.insert(key) {
                main_flat_ids.insert(id);
            }
        }
    }

    main_flat_ids
}
