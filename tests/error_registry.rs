use serde::Deserialize;
use std::collections::{HashMap, HashSet};

const REGISTRY_JSON: &str = include_str!("../registry/mechanical_errors.json");
const ERROR_CLASSIFICATION_MD: &str = include_str!("../docs/ERROR_CLASSIFICATION.md");

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Registry {
    registry_version: String,
    namespace: String,
    scope: String,
    causal_claims: bool,
    operators: Vec<Operator>,
    discrepancies: Vec<Discrepancy>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Operator {
    id: String,
    name: String,
    layer: String,
    object: String,
    kind: String,
    definition: String,
    parameters: Vec<String>,
    invariants: Vec<String>,
    basis: Vec<String>,
    #[serde(default)]
    domains: Vec<String>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Discrepancy {
    id: String,
    name: String,
    definition: String,
    unit: String,
    seqcheck_checks: Vec<String>,
    metrics: Vec<String>,
    compatible_operators: Vec<String>,
    limitation: String,
}

fn registry() -> Registry {
    serde_json::from_str(REGISTRY_JSON).expect("mechanical error registry must be valid JSON")
}

#[test]
fn registry_has_a_stable_noncausal_contract() {
    let registry = registry();

    assert_eq!(registry.registry_version, "0.2.0");
    assert_eq!(registry.namespace, "ERR");
    assert!(registry.scope.contains("Mechanical transformations"));
    assert!(!registry.causal_claims);
    assert!(!registry.operators.is_empty());
    assert!(!registry.discrepancies.is_empty());
}

#[test]
fn operator_ids_and_references_are_closed() {
    let registry = registry();
    let allowed_layer_objects = HashMap::from([
        ("assignment", HashSet::from(["file_read_binding"])),
        ("declaration", HashSet::from(["seqspec_tree"])),
        ("nucleotide", HashSet::from(["nucleotide_string"])),
        ("region", HashSet::from(["oriented_region_word"])),
        ("projection", HashSet::from(["read_geometry"])),
        ("base_call", HashSet::from(["fastq_record"])),
        (
            "source",
            HashSet::from(["record_source_map", "molecule_pool"]),
        ),
        ("dataset", HashSet::from(["fastq_multiset"])),
        ("relation", HashSet::from(["record_link"])),
    ]);

    let mut operator_ids = HashSet::new();
    let mut primitive_ids = HashSet::new();
    for operator in &registry.operators {
        assert!(operator.id.starts_with("ERR:operator:"), "{}", operator.id);
        assert!(operator_ids.insert(operator.id.as_str()), "{}", operator.id);
        assert!(!operator.name.trim().is_empty(), "{}", operator.id);
        assert!(!operator.definition.trim().is_empty(), "{}", operator.id);
        assert!(!operator.parameters.is_empty(), "{}", operator.id);
        assert_eq!(
            operator.parameters.iter().collect::<HashSet<_>>().len(),
            operator.parameters.len(),
            "duplicate parameter in {}",
            operator.id
        );
        let objects = allowed_layer_objects
            .get(operator.layer.as_str())
            .unwrap_or_else(|| panic!("unknown layer in {}", operator.id));
        assert!(
            objects.contains(operator.object.as_str()),
            "{}",
            operator.id
        );
        assert!(operator
            .invariants
            .iter()
            .all(|value| !value.trim().is_empty()));
        assert!(operator
            .domains
            .iter()
            .all(|value| matches!(value.as_str(), "molecule" | "read_call")));

        match operator.kind.as_str() {
            "primitive" => {
                assert!(operator.basis.is_empty(), "{}", operator.id);
                primitive_ids.insert(operator.id.as_str());
            }
            "derived" => assert!(!operator.basis.is_empty(), "{}", operator.id),
            other => panic!("unknown operator kind '{other}' in {}", operator.id),
        }
    }

    for operator in registry
        .operators
        .iter()
        .filter(|operator| operator.kind == "derived")
    {
        for basis_id in &operator.basis {
            assert!(
                primitive_ids.contains(basis_id.as_str()),
                "{} refers to non-primitive or missing basis {}",
                operator.id,
                basis_id
            );
        }
    }
}

#[test]
fn discrepancies_reference_current_checks_and_registered_operators() {
    let registry = registry();
    let operator_ids = registry
        .operators
        .iter()
        .map(|operator| operator.id.as_str())
        .collect::<HashSet<_>>();
    let allowed_checks = HashSet::from([
        "input_check",
        "length",
        "coverage",
        "quality",
        "overlap",
        "primer",
        "fixed",
        "onlist",
        "random",
    ]);
    let mut discrepancy_ids = HashSet::new();
    let mut represented_checks = HashSet::new();
    let mut referenced_operators = HashSet::new();

    for discrepancy in &registry.discrepancies {
        assert!(
            discrepancy.id.starts_with("ERR:discrepancy:"),
            "{}",
            discrepancy.id
        );
        assert!(
            discrepancy_ids.insert(discrepancy.id.as_str()),
            "{}",
            discrepancy.id
        );
        assert!(!discrepancy.name.trim().is_empty(), "{}", discrepancy.id);
        assert!(
            !discrepancy.definition.trim().is_empty(),
            "{}",
            discrepancy.id
        );
        assert!(!discrepancy.unit.trim().is_empty(), "{}", discrepancy.id);
        assert!(
            !discrepancy.seqcheck_checks.is_empty(),
            "{}",
            discrepancy.id
        );
        assert!(!discrepancy.metrics.is_empty(), "{}", discrepancy.id);
        assert!(
            !discrepancy.compatible_operators.is_empty(),
            "{}",
            discrepancy.id
        );
        assert!(
            !discrepancy.limitation.trim().is_empty(),
            "{}",
            discrepancy.id
        );

        for check in &discrepancy.seqcheck_checks {
            assert!(
                allowed_checks.contains(check.as_str()),
                "{}",
                discrepancy.id
            );
            represented_checks.insert(check.as_str());
        }
        for operator_id in &discrepancy.compatible_operators {
            assert!(
                operator_ids.contains(operator_id.as_str()),
                "{}",
                discrepancy.id
            );
            referenced_operators.insert(operator_id.as_str());
        }
    }

    assert_eq!(represented_checks, allowed_checks);
    assert_eq!(referenced_operators, operator_ids);
}

#[test]
fn discrepancy_metrics_exist_in_their_seqcheck_checks() {
    let registry = registry();
    let check_sources = HashMap::from([
        ("input_check", include_str!("../src/report.rs")),
        ("length", include_str!("../src/commands/length.rs")),
        ("coverage", include_str!("../src/commands/coverage.rs")),
        ("quality", include_str!("../src/commands/quality.rs")),
        ("overlap", include_str!("../src/commands/overlap.rs")),
        ("primer", include_str!("../src/commands/primer.rs")),
        ("fixed", include_str!("../src/commands/fixed.rs")),
        ("onlist", include_str!("../src/commands/onlist.rs")),
        ("random", include_str!("../src/commands/random.rs")),
    ]);

    for discrepancy in &registry.discrepancies {
        for metric in &discrepancy.metrics {
            let literal = format!("\"{metric}\"");
            assert!(
                discrepancy.seqcheck_checks.iter().any(|check| {
                    check_sources
                        .get(check.as_str())
                        .is_some_and(|source| source.contains(&literal))
                }),
                "metric '{}' is not emitted by any check for {}",
                metric,
                discrepancy.id
            );
        }
    }
}

#[test]
fn error_classification_covers_every_registered_operator() {
    let registry = registry();

    for operator in &registry.operators {
        let short_id = operator
            .id
            .strip_prefix("ERR:operator:")
            .expect("operator ID prefix was already validated");
        let reference = format!("`{short_id}`");
        assert!(
            ERROR_CLASSIFICATION_MD.contains(&reference),
            "{} is missing from docs/ERROR_CLASSIFICATION.md",
            operator.id
        );
    }
}
