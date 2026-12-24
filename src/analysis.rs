//! From a trajectory to its run log: `<name>_log.txt`.

use crate::bonds::BondFinder;
use crate::canon::canonical_smiles;
use crate::formula::{Fragment, count_letters, order_elements, parse_smiles};
use crate::graph::Graph;
use crate::groups::analyse_isomer;
use crate::json::Json;
use crate::mol::{Sink, read_trajectory};
use std::collections::HashMap;

/// Written in the logs, so that they show which program made them.
pub const VERSION: &str = "1.1.0-rattle";
const MANY_FRAGMENTS_LIMIT: usize = 20;
/// Raised when the same file and options give another result, as in the Python program. 2: hydrogens never have two
/// bonds, C-S bonds form up to 1.99 A, --min_lifetime compares molecules, all ketenes are found.
const ANALYSIS_RULES: i64 = 2;
const BLANK_EVENT: &str = "             ";

#[derive(Clone)]
pub struct Options {
    pub molecule_size: Option<usize>,
    pub elements: Vec<String>,
    pub formation: f64,
    pub breaking: f64,
    pub min_lifetime: i64,
}

impl Options {
    pub fn new() -> Options {
        Options {
            molecule_size: None,
            elements: Vec::new(),
            formation: 1.63,
            breaking: 2.5,
            min_lifetime: 1,
        }
    }
}

/// The state at every step, as numbers, with the SMILES string of each distinct one.
pub struct States {
    finder: Option<BondFinder>,
    options: Options,
    current: Vec<u32>,
    previous: Vec<u32>,
    known: HashMap<Vec<u32>, u32>,
    /// Bond pattern number of every step, and the number of the SMILES string of each pattern.
    pub patterns: Vec<u32>,
    pub smiles_of: Vec<u32>,
    pub smiles: Vec<String>,
}

impl States {
    pub fn new(options: &Options) -> States {
        States {
            finder: None,
            options: options.clone(),
            current: Vec::new(),
            previous: Vec::new(),
            known: HashMap::new(),
            patterns: Vec::new(),
            smiles_of: Vec::new(),
            smiles: Vec::new(),
        }
    }

    pub fn pairs(&self, bonds: &[u32]) -> Vec<(usize, usize)> {
        let mut pairs = Vec::new();
        if let Some(finder) = &self.finder {
            for &bond in bonds {
                let pair = &finder.pairs[bond as usize];
                pairs.push((pair.first, pair.second));
            }
        }
        pairs
    }

    /// The bonds of the step that was added last.
    pub fn last_bonds(&self) -> Vec<(usize, usize)> {
        self.pairs(&self.previous)
    }

    /// The number of the SMILES string at every step of the log. The log leaves out short visits, and stops when the
    /// molecule is in many fragments.
    pub fn take_steps(&mut self) -> Vec<u32> {
        let mut steps = std::mem::take(&mut self.patterns);
        // The same molecule can have several bond patterns, when equivalent atoms trade places
        for step in 0..steps.len() {
            steps[step] = self.smiles_of[steps[step] as usize];
        }
        if self.options.min_lifetime > 1 {
            remove_short_lived(&mut steps, self.options.min_lifetime);
        }
        let many: Vec<bool> = self.smiles.iter().map(|text| has_many_fragments(text)).collect();
        let mut fragmented_steps = 0;
        for step in 0..steps.len() {
            if many[steps[step] as usize] {
                fragmented_steps += 1;
            }
            if fragmented_steps > MANY_FRAGMENTS_LIMIT {
                steps.truncate(step + 1);
                break;
            }
        }
        steps
    }

    fn add_pattern(&mut self, atoms: &[u8]) -> u32 {
        let graph = Graph::from_bonds(atoms, &self.pairs(&self.current));
        let text = String::from_utf8(canonical_smiles(&graph)).unwrap();
        let mut number = 0;
        while number < self.smiles.len() && self.smiles[number] != text {
            number += 1;
        }
        if number == self.smiles.len() {
            self.smiles.push(text);
        }
        self.smiles_of.push(number as u32);
        let pattern = self.smiles_of.len() as u32 - 1;
        self.known.insert(self.current.clone(), pattern);
        pattern
    }
}

impl Sink for States {
    fn frame(&mut self, atoms: &[u8], step: usize, xyz: &[f64]) {
        let options = &self.options;
        let finder =
            self.finder.get_or_insert_with(|| BondFinder::new(atoms, options.formation, options.breaking));
        finder.step(xyz, &mut self.current);
        // The bonds rarely change from one step to the next
        let pattern = if step > 0 && self.current == self.previous {
            self.patterns[step - 1]
        } else {
            let known = self.known.get(&self.current).copied();
            let pattern = match known {
                Some(pattern) => pattern,
                None => self.add_pattern(atoms),
            };
            std::mem::swap(&mut self.current, &mut self.previous);
            pattern
        };
        self.patterns.push(pattern);
    }
}

/// Replaces states that last for less than `shortest` steps with the state before them.
fn remove_short_lived(states: &mut [u32], shortest: i64) {
    let mut starts = vec![0];
    for step in 1..states.len() {
        if states[step] != states[step - 1] {
            starts.push(step);
        }
    }
    // The last stretch may just have been cut off by the end of the run, so it stays
    for i in 1..starts.len().saturating_sub(1) {
        let (start, end) = (starts[i], starts[i + 1]);
        if ((end - start) as i64) < shortest {
            let before = states[start - 1];
            for step in start..end {
                states[step] = before;
            }
        }
    }
}

/// Whether more than 3 fragments have carbon.
fn has_many_fragments(smiles: &str) -> bool {
    let has_carbon = |part: &str| {
        let bytes = part.as_bytes();
        // Not the C of Cl
        (0..bytes.len())
            .any(|i| bytes[i] == b'C' && !(i + 1 < bytes.len() && bytes[i + 1].is_ascii_lowercase()))
    };
    smiles.split('.').filter(|part| has_carbon(part)).count() > 3
}

pub fn event_between(before: usize, after: usize) -> &'static str {
    if after > before {
        "Fragmentation"
    } else if after < before {
        "Recombination"
    } else {
        "Isomerization"
    }
}

/// Formulas of the fragments in a SMILES string, the biggest first.
pub fn final_molecules(smiles: &str, elements: Option<&[String]>) -> Result<Vec<String>, String> {
    let mut parts: Vec<&str> = smiles.split('.').collect();
    parts.sort_by(|a, b| count_letters(b).cmp(&count_letters(a)));
    let mut formulas = Vec::new();
    for part in parts {
        formulas.push(Fragment::new(part)?.formula(elements));
    }
    Ok(formulas)
}

/// The log of one trajectory.
pub fn run_log(path: &str, file_name: &str, options: &Options) -> Result<Vec<u8>, String> {
    let mut states = States::new(options);
    let atoms = read_trajectory(path, options.molecule_size, &mut states)?;
    let present = order_elements(atoms.clone());
    let mut elements = options.elements.clone();
    if elements.is_empty() {
        elements = present;
    } else {
        let missing: Vec<String> = present.into_iter().filter(|e| !elements.contains(e)).collect();
        if !missing.is_empty() {
            eprintln!(
                "Warning: Elements {} are in {file_name} but not in the list of elements, they will be missing from formulas.",
                missing.join(", ")
            );
        }
    }
    let steps = states.take_steps();

    let settings = vec![
        ("break_distance".to_string(), Json::Float(options.breaking)),
        ("breakdown".to_string(), Json::text(VERSION)),
        ("elements".to_string(), Json::List(elements.iter().map(|e| Json::text(e)).collect())),
        ("formation_distance".to_string(), Json::Float(options.formation)),
        ("min_lifetime".to_string(), Json::Int(options.min_lifetime)),
        ("molecule_size".to_string(), Json::Int(atoms.len() as i64)),
        ("rules".to_string(), Json::Int(ANALYSIS_RULES)),
    ];

    let smiles = &states.smiles;
    let dots: Vec<usize> = smiles.iter().map(|text| text.bytes().filter(|&c| c == b'.').count()).collect();
    let mut analyses: Vec<Option<String>> = vec![None; smiles.len()];
    let mut log = Vec::with_capacity(steps.len() * (40 + smiles[0].len()));
    log.extend_from_slice(format!("In file: {file_name} \nSettings: {}\n", Json::Map(settings).compact()).as_bytes());
    let mut counter = Counter::new();
    let mut last = 0;
    for step in 0..steps.len() {
        let state = steps[step] as usize;
        let previous = if step > 0 { steps[step - 1] as usize } else { state };
        let event = if state == previous { BLANK_EVENT } else { event_between(dots[previous], dots[state]) };
        log.extend_from_slice(b"At step ");
        log.extend_from_slice(counter.next());
        log.extend_from_slice(b": ");
        log.extend_from_slice(event.as_bytes());
        log.push(b' ');
        log.extend_from_slice(smiles[state].as_bytes());
        log.push(b'\n');
        if state != previous {
            if analyses[state].is_none() {
                analyses[state] = Some(analyse_isomer(&parse_smiles(&smiles[state])?));
            }
            if let Some(analysis) = &analyses[state] {
                log.extend_from_slice(analysis.as_bytes());
            }
            log.push(b'\n');
        }
        last = state;
    }
    let formulas = final_molecules(&smiles[last], Some(&elements))?;
    log.extend_from_slice(b"Final molecules present: ");
    log.extend_from_slice(formulas.join(", ").as_bytes());
    Ok(log)
}

/// Counts 0, 1, 2, .. as decimal text.
struct Counter {
    digits: [u8; 20],
    start: usize,
    begun: bool,
}

impl Counter {
    fn new() -> Counter {
        Counter { digits: [b'0'; 20], start: 19, begun: false }
    }

    fn next(&mut self) -> &[u8] {
        if self.begun {
            let mut at = 19;
            while at > 0 && self.digits[at] == b'9' {
                self.digits[at] = b'0';
                at -= 1;
            }
            self.digits[at] += 1;
            if at < self.start {
                self.start = at;
            }
        }
        self.begun = true;
        &self.digits[self.start..]
    }
}
