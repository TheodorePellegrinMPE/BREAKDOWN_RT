//! Formulas, masses and keys of the fragments in a SMILES string.

use crate::canon::canonical_smiles;
use crate::elements::ELEMENTS;
use crate::graph::Graph;
use crate::sha1::sha1_hex;
use std::cmp::Ordering;

const KEY_LENGTH: usize = 12;

/// The atoms of one fragment: element and number, in the order in which the elements appear.
pub struct Fragment {
    pub counts: Vec<(u8, usize)>,
}

pub fn symbol(atom: u8) -> &'static str {
    ELEMENTS[atom as usize].symbol
}

/// Letters in a SMILES string, by which the Python code orders fragments.
pub fn count_letters(text: &str) -> usize {
    text.bytes().filter(|c| c.is_ascii_alphabetic()).count()
}

pub fn parse_smiles(smiles: &str) -> Result<Graph, String> {
    match Graph::from_smiles(smiles.as_bytes()) {
        Some(graph) => Ok(graph),
        None => Err(format!("Invalid SMILES string: {smiles}")),
    }
}

impl Fragment {
    pub fn new(smiles: &str) -> Result<Fragment, String> {
        let graph = parse_smiles(smiles)?;
        let mut counts: Vec<(u8, usize)> = Vec::new();
        for &atom in &graph.atoms {
            match counts.iter_mut().find(|item| item.0 == atom) {
                Some(item) => item.1 += 1,
                None => counts.push((atom, 1)),
            }
        }
        Ok(Fragment { counts })
    }

    pub fn count(&self, element: u8) -> usize {
        for &(atom, count) in &self.counts {
            if atom == element {
                return count;
            }
        }
        0
    }

    pub fn atoms(&self) -> usize {
        self.counts.iter().map(|item| item.1).sum()
    }

    pub fn heavy_atoms(&self) -> usize {
        self.atoms() - self.count(1)
    }

    /// Chemical formula. Only the given elements are written if there are any, otherwise all of them.
    pub fn formula(&self, elements: Option<&[String]>) -> String {
        let own;
        let elements = match elements {
            Some(elements) => elements,
            None => {
                own = order_elements(self.counts.iter().map(|item| item.0).collect());
                &own
            }
        };
        let mut text = String::new();
        for element in elements {
            for &(atom, count) in &self.counts {
                if symbol(atom) == element.as_str() {
                    text.push_str(element);
                    if count > 1 {
                        text.push_str(&count.to_string());
                    }
                }
            }
        }
        text
    }

    pub fn nominal_mass(&self) -> i64 {
        self.counts.iter().map(|&(atom, count)| ELEMENTS[atom as usize].mass as i64 * count as i64).sum()
    }
}

/// Symbols of the distinct elements: C, H, then the others by alphabet.
pub fn order_elements(mut atoms: Vec<u8>) -> Vec<String> {
    let place = |atom: u8| if atom == 6 { 0 } else if atom == 1 { 1 } else { 2 };
    atoms.sort_by(|&a, &b| match place(a).cmp(&place(b)) {
        Ordering::Equal => symbol(a).cmp(symbol(b)),
        unequal => unequal,
    });
    atoms.dedup();
    atoms.iter().map(|&atom| symbol(atom).to_string()).collect()
}

pub fn fragments(smiles: &str) -> Result<Vec<Fragment>, String> {
    let mut found = Vec::new();
    for part in smiles.split('.') {
        found.push(Fragment::new(part)?);
    }
    Ok(found)
}

/// Key of a state's connectivity, the same for every atom order and choice of bond orders.
pub fn state_key(smiles: &str) -> Result<String, String> {
    let canonical = canonical_smiles(&parse_smiles(smiles)?.connectivity());
    Ok(sha1_hex(&canonical)[..KEY_LENGTH].to_string())
}

/// The fragment with the most heavy atoms, then the most atoms, then the smallest key.
pub fn largest_fragment(smiles: &str) -> Result<&str, String> {
    let mut best = "";
    let mut best_size = (0, 0);
    let mut best_key = String::new();
    for part in smiles.split('.') {
        let fragment = Fragment::new(part)?;
        let size = (fragment.heavy_atoms(), fragment.atoms());
        let key = state_key(part)?;
        if best.is_empty() || size > best_size || (size == best_size && key < best_key) {
            best = part;
            best_size = size;
            best_key = key;
        }
    }
    Ok(best)
}
