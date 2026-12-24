use std::path::PathBuf;

use mzcore::{
    chemistry::{MolecularFormula, StructuralFormula},
    sequence::CrossId,
};
use mzcv::{OboIdentifier, OboOntology, OboStanzaType, OboValue};

use crate::ErrorLevel;

pub fn link(
    psimod: &OboOntology,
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

    let chebi = if let Some(chebi) = &chebi {
        let mut items = std::collections::HashMap::new();
        for item in &chebi.objects {
            if item.stanza_type != OboStanzaType::Term {
                continue;
            }

            let mut smiles = None;
            let mut formula = None;
            let mut monoisotopic = None;

            for (key, value) in &item.property_values {
                if key.as_ref() == "chemrof:smiles_string" {
                    match StructuralFormula::from_smiles(&value[0].0.to_string()) {
                        Ok(f) => smiles = Some((f, value[0].0.to_string())),
                        Err(e) => errors.push((ErrorLevel::Error, item.id.clone(), e.to_string())),
                    }
                }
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

            if let Some((formula, original)) = &formula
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

            if let Ok(id) = item.id.1.parse::<usize>()
                && (smiles.is_some() || formula.is_some() || monoisotopic.is_some())
            {
                items.insert(id, (smiles.clone(), formula.clone(), monoisotopic, None));
                if let Some(alt_ids) = item.lines.get("alt_id") {
                    for (alt_id, _, _) in alt_ids {
                        if let Ok(alt_id) =
                            alt_id.trim().trim_start_matches("CHEBI:").parse::<usize>()
                        {
                            items.insert(
                                alt_id,
                                (smiles.clone(), formula.clone(), monoisotopic, Some(id)),
                            );
                        }
                    }
                }
            }
        }
        Some(items)
    } else {
        None
    };

    for item in &psimod.objects {
        if item.stanza_type != OboStanzaType::Term {
            continue;
        }

        let smiles = if let Some(entry) = item
            .xref
            .iter()
            .find(|x| x.0.0.as_ref().is_some_and(|t| t.as_ref() == "Smiles"))
        {
            let trimmed = entry.0.1.trim().trim_matches('\"');
            match StructuralFormula::from_smiles(trimmed) {
                Ok(structure) => Some((structure, trimmed)),
                Err(err) => {
                    errors.push((
                        ErrorLevel::Error,
                        item.id.clone(),
                        format!("Invalid Smiles: {err}"),
                    ));
                    None
                }
            }
        } else {
            None
        };

        let formula = if let Some(entry) = item
            .xref
            .iter()
            .find(|x| x.0.0.as_ref().is_some_and(|t| t.as_ref() == "Formula"))
        {
            let trimmed = entry.0.1.trim().trim_matches('\"');
            if trimmed.eq_ignore_ascii_case("none") {
                None
            } else {
                match MolecularFormula::psi_mod(trimmed) {
                    Ok(formula) => Some(formula),
                    Err(err) => {
                        errors.push((
                            ErrorLevel::Error,
                            item.id.clone(),
                            format!("Invalid Formula: {err}"),
                        ));
                        None
                    }
                }
            }
        } else {
            None
        };

        let monoisotopic = if let Some(entry) = item
            .xref
            .iter()
            .find(|x| x.0.0.as_ref().is_some_and(|t| t.as_ref() == "MassMono"))
        {
            let trimmed = entry.0.1.trim().trim_matches('\"');
            if trimmed.eq_ignore_ascii_case("none") {
                None
            } else {
                match trimmed.parse::<f64>() {
                    Ok(mass) => Some(mass),
                    Err(err) => {
                        errors.push((
                            ErrorLevel::Error,
                            item.id.clone(),
                            format!("Invalid MassMono: {err}"),
                        ));
                        None
                    }
                }
            }
        } else {
            None
        };

        if let Some(def) = &item.definition {
            for cid in &def.1 {
                match CrossId::try_from(cid.clone()) {
                    Ok(CrossId::ChEBI(chebi_id)) => {
                        if let Some(chebi_item) = chebi.as_ref().and_then(|c| c.get(&chebi_id)) {
                            if let Some(actual_id) = chebi_item.3 {
                                errors.push((
                                    ErrorLevel::Warning,
                                    item.id.clone(),
                                    format!("Cross-id 'CHEBI:{chebi_id}' is an alternate ID for 'CHEBI:{actual_id}'"),
                                ))
                            }
                        } else {
                            errors.push((
                                ErrorLevel::Error,
                                item.id.clone(),
                                format!("Cross-id 'CHEBI:{chebi_id}' does not exist in ChEBI"),
                            ))
                        }
                    }
                    _ => (),
                }
            }
        }

        for (xref, _modifiers, _comment) in &item.xref {
            if xref.0.as_ref().is_some_and(|t| t.as_ref() == "ChEBI") {
                if let Ok(chebi_id) = xref.1.trim().parse::<usize>() {
                    if let Some(chebi) = chebi.as_ref() {
                        if let Some(chebi_item) = chebi.get(&chebi_id) {
                            if let (Some(smiles), Some(smiles_chebi)) = (&smiles, &chebi_item.0) {
                                if smiles.0.composition() != smiles_chebi.0.composition() {
                                    errors.push((
                                        ErrorLevel::Error,
                                        item.id.clone(),
                                        format!("SMILES `{}` has a different composition from the SMILES in ChEBI `{}`", smiles.1, smiles_chebi.1),
                                    ));
                                    continue;
                                }
                            }
                            if let (Some(formula), Some(formula_chebi)) = (&formula, &chebi_item.1)
                            {
                                if *formula != formula_chebi.0 {
                                    errors.push((
                                        ErrorLevel::Error,
                                        item.id.clone(),
                                        format!("Formula `{formula}` is not identical to formula in ChEBI `{}`", formula_chebi.1),
                                    ));
                                    continue;
                                }
                            }
                            if let (Some(mono), Some(mono_chebi)) = (&monoisotopic, &chebi_item.2) {
                                if (mono - mono_chebi).abs() > 0.1 {
                                    errors.push((
                                        ErrorLevel::Error,
                                        item.id.clone(),
                                        format!("Monoisotopic mass `{mono}` is more than 0.1 Da different from monoisotopic mass in ChEBI `{mono_chebi}`"),
                                    ));
                                }
                            }
                            if let Some(actual_id) = chebi_item.3 {
                                errors.push((
                                    ErrorLevel::Warning,
                                    item.id.clone(),
                                    format!("Cross-id 'CHEBI:{chebi_id}' is an alternate ID for 'CHEBI:{actual_id}'"),
                                ))
                            }
                        } else {
                            errors.push((
                                ErrorLevel::Error,
                                item.id.clone(),
                                format!("Cross-id 'CHEBI:{chebi_id}' does not exist in ChEBI"),
                            ))
                        }
                    }
                } else {
                    errors.push((
                        ErrorLevel::Error,
                        item.id.clone(),
                        format!("Invalid identifier for ChEBI in xref: '{}'", xref.1),
                    ))
                }
            }
        }
    }

    errors
}
