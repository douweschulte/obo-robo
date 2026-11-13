use std::collections::HashSet;

use mzcore::chemistry::MolecularFormula;
use mzcv::{OboIdentifier, OboOntology, OboValue};

use crate::ErrorLevel;

pub fn fix_xlmod(
    ontology: &mut OboOntology,
    subset: Option<&HashSet<OboIdentifier>>,
    fix_all: bool,
) -> Vec<(ErrorLevel, OboIdentifier, String)> {
    let mut errors = Vec::new();
    for obj in &mut ontology.objects {
        if !fix_all && subset.is_some_and(|s| !s.contains(&obj.id)) {
            continue;
        }
        let formula_key = if obj.property_values.contains_key("bridgeFormula") {
            "bridgeFormula"
        } else {
            "deadEndFormula"
        };

        if let Some(entry) = obj.property_values.get_mut(formula_key) {
            if entry.len() != 1 {
                errors.push((
                    ErrorLevel::Error,
                    obj.id.clone(),
                    format!("Too many {formula_key}s, can only have 1"),
                ));
            }
            match MolecularFormula::xlmod(&entry[0].0.to_string()) {
                Ok(formula) => {
                    entry[0].0 = OboValue::String(
                        formula
                            .hill_notation_xlmod()
                            .expect("Charged or additional mass in formula in XLMOD"),
                    );

                    let mass = formula.monoisotopic_mass().value;
                    if let Some(v) = obj.property_values.insert(
                        "monoIsotopicMass".into(),
                        vec![(OboValue::Float(mass, "double", Some(6)), Vec::new(), None)],
                    ) && let OboValue::Float(v, _, _) = v[0].0
                        && (v - mass).abs() > 1.0
                    {
                        errors.push((
                            ErrorLevel::Error,
                            obj.id.clone(),
                            format!(
                                "The monoIsotopicMass value has changed drastically: before {v} now {mass}"
                            ),
                        ));
                    }
                }
                Err(err) => errors.push((
                    ErrorLevel::Error,
                    obj.id.clone(),
                    format!("Invalid {formula_key}: {err}"),
                )),
            }
        }

        if let Some(entries) = obj.property_values.get_mut("neutralLossFormula") {
            for entry in entries {
                match MolecularFormula::xlmod(&entry.0.to_string()) {
                    Ok(formula) => {
                        entry.0 = OboValue::String(
                            formula
                                .hill_notation_xlmod()
                                .expect("Charged or additional mass in formula in XLMOD"),
                        );
                    }
                    Err(err) => {
                        errors.push((
                            ErrorLevel::Error,
                            obj.id.clone(),
                            format!("Invalid neutralLossFormula: {err}"),
                        ));
                    }
                }
            }
        }

        if let Some(entry) = obj.property_values.get_mut("reactionSites") {
            if entry.len() != 1 {
                errors.push((
                    ErrorLevel::Error,
                    obj.id.clone(),
                    "Too many reactionSites entries, can only have 1".to_string(),
                ));
            }
            if let OboValue::Integer(n, _) = entry[0].0 {
                if n < 0 {
                    errors.push((
                        ErrorLevel::Error,
                        obj.id.clone(),
                        "reactionSites is negative".to_string(),
                    ));
                } else {
                    entry[0].0 = OboValue::Integer(n, "nonNegativeInteger");
                    if n > 10 {
                        errors.push((
                            ErrorLevel::Error,
                            obj.id.clone(),
                            "Too high number of reactionSites, has to be below 10".to_string(),
                        ));
                    }
                }
            }
        }

        if let Some(entry) = obj.property_values.get_mut("hydrophilicPEGchain") {
            if entry.len() != 1 {
                errors.push((
                    ErrorLevel::Error,
                    obj.id.clone(),
                    "Too many hydrophilicPEGchain entries, can only have 1".to_string(),
                ));
            }
            if let OboValue::Integer(n, _) = entry[0].0 {
                if n < 0 {
                    errors.push((
                        ErrorLevel::Error,
                        obj.id.clone(),
                        "hydrophilicPEGchain is negative".to_string(),
                    ));
                } else {
                    entry[0].0 = OboValue::Integer(n, "nonNegativeInteger");
                }
            }
        }
    }

    errors
}
