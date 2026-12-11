use std::path::PathBuf;

use mzcore::chemistry::MolecularFormula;
use mzcv::{OboIdentifier, OboOntology, OboStanzaType, OboValue};

use crate::ErrorLevel;

pub fn link(
    ontology: &OboOntology,
    chebi: Option<PathBuf>,
) -> Vec<(ErrorLevel, OboIdentifier, String)> {
    let mut errors = Vec::new();
    let chebi = chebi.and_then(|p| {
        OboOntology::from_file(p)
            .map_err(|err| {
                errors.push((
                    ErrorLevel::Warning,
                    OboIdentifier::default(),
                    err.to_string(),
                ))
            })
            .ok()
    });

    if let Some(chebi) = &chebi {
        for item in &chebi.objects {
            if item.stanza_type != OboStanzaType::Term {
                continue;
            }

            let mut formula = None;
            let mut monoisotopic = None;

            for (key, value) in &item.property_values {
                if key.as_ref() == "chemrof:generalized_empirical_formula" {
                    match MolecularFormula::chebi(&value[0].0.to_string()) {
                        Ok(f) => formula = Some((f, value[0].0.to_string())),
                        Err(e) => errors.push((ErrorLevel::Error, item.id.clone(), e.to_string())),
                    }
                }
                if key.as_ref() == "chemrof:monoisotopic_mass" {
                    match value[0].0 {
                        OboValue::Float(f, _, _) => monoisotopic = Some(f),
                        _ => errors.push((
                            ErrorLevel::Error,
                            item.id.clone(),
                            "Invalid monoisotopic mass datatype".to_string(),
                        )),
                    }
                }
            }

            if let Some((formula, original)) = formula
                && let Some(mono) = monoisotopic
            {
                let am = formula.monoisotopic_mass().value;
                if (am - mono).abs() > 1e-1 {
                    errors.push((
                        ErrorLevel::Warning,
                        item.id.clone(),
                        format!("`{original}` is parsed as `{formula}` and so has mass `{am:.6}` but it is defined as `{mono:.6}` in the definition"),
                    ))
                }
            }
        }
    }

    errors
}
