//! Statistics over the runs of a folder: `full_log.txt` and `run_summary.json`.

use crate::analysis::VERSION;
use crate::formula::{Fragment, fragments, largest_fragment, order_elements, state_key};
use crate::json::Json;
use crate::runs::{Event, FULL_LOG_FILE, Run, Runs, Texts, is_complete, list_run_logs, parse_runs};
use std::collections::HashMap;
use std::fs::File;
use std::io::Write;

pub const SUMMARY_FILE: &str = "run_summary.json";
pub const CHART_DATA_FILE: &str = "chart_data.json";
const SUMMARY_VERSION: i64 = 1;
const OXYGEN_GROUPS: [&str; 7] = ["hydroxyl", "ketone", "ketene", "ether", "aldehyde", "carboxyl", "epoxide"];
const SULFUR_GROUPS: [&str; 6] = ["thiol", "thioketone", "thioaldehyde", "thioether", "thiirane", "disulfide"];

pub struct StatsOptions {
    pub folder: String,
    pub chart_name: String,
    pub molecule_name: String,
    pub num_carbons: Option<i64>,
    pub elements: Option<Vec<String>>,
    pub group: Option<String>,
    pub legend_carbons: Option<Vec<i64>>,
    pub time_per_step_fs: f64,
    pub draw: bool,
    pub coordinates: bool,
    pub jobs: usize,
    /// Also write what the plots need, for the scripts that draw them.
    pub chart_data: bool,
}

/// Heading of a statistics block. Files of older versions are found by these, so the text never changes.
pub fn heading(key: &str, group: &str, heteroatom: &str) -> String {
    let element = if heteroatom == "S" { "sulfur" } else { "oxygen" };
    let text = match key {
        "isomerNames" => "Automatically generated molecule names.",
        "isomerStats" => "Total number of steps at which an isomer is present.",
        "isomerRuns" => "Total number of runs in which an isomer appeared.",
        "endFragmentStats" => "Number of runs at which each chemical fragment was present at the end.",
        "isomerizationStats" => "Total number of transitions to an isomer from an isomer.",
        "netIsomerizationStats" => "Net number of transitions to an isomer from an isomer.",
        "fragmentationStats" => "Number of transitions only including fragmentation.",
        "isomerChemicalNames" => "Chemical names of fragments of this isomerization state.",
        "isomerMasses" => "Molecular masses of different observed isomers.",
        "groupSteps" => return format!("Runs containing original functional group {group} at step."),
        "endingGroups" => return format!("Runs with each {element} in each final group and/or fragment."),
        "firstEvents" => "First step of each event type in each run.",
        "stateKeys" => "Connectivity key of each molecule state.",
        "runSequences" => "States visited in each run, by the step they were entered.",
        _ => "Settings used for these results.",
    };
    text.to_string()
}

fn int(value: usize) -> Json {
    Json::Int(value as i64)
}

/// Sets a key as a Python dictionary does: a key that is there keeps its place.
fn set(items: &mut Vec<(String, Json)>, key: String, value: Json) {
    for item in items.iter_mut() {
        if item.0 == key {
            item.1 = value;
            return;
        }
    }
    items.push((key, value));
}

/// Numbers of transitions, by the state that is entered and then by the one that is left.
struct Transitions {
    into: Vec<(u32, Vec<(u32, i64)>)>,
    place: HashMap<u32, usize>,
}

const NOTHING: u32 = u32::MAX;

impl Transitions {
    fn of(runs: &[Run]) -> Transitions {
        let mut all = Transitions { into: Vec::new(), place: HashMap::new() };
        for run in runs {
            let mut last = NOTHING;
            for visit in &run.visits {
                if visit.event != Event::None {
                    let place = match all.place.get(&visit.state) {
                        Some(&place) => place,
                        None => {
                            all.into.push((visit.state, Vec::new()));
                            all.place.insert(visit.state, all.into.len() - 1);
                            all.into.len() - 1
                        }
                    };
                    let from = &mut all.into[place].1;
                    match from.iter_mut().find(|item| item.0 == last) {
                        Some(item) => item.1 += 1,
                        None => from.push((last, 1)),
                    }
                }
                last = visit.state;
            }
        }
        all
    }

    fn count(&self, into: u32, from: u32) -> i64 {
        if let Some(&place) = self.place.get(&into) {
            for &(state, count) in &self.into[place].1 {
                if state == from {
                    return count;
                }
            }
        }
        0
    }

    /// What is left after subtracting the transitions back, without the ones that are not positive.
    fn net(&self) -> Vec<(u32, Vec<(u32, i64)>)> {
        let mut net = Vec::new();
        for (into, from) in &self.into {
            let mut left = Vec::new();
            for &(state, count) in from {
                let rest = count - self.count(state, *into);
                if rest > 0 {
                    left.push((state, rest));
                }
            }
            if !left.is_empty() {
                net.push((*into, left));
            }
        }
        net
    }
}

/// A number per step, as a dictionary that keeps the steps in the order in which they were first seen.
struct StepCounts {
    place: Vec<usize>,
    steps: Vec<usize>,
    /// Differences between the counts of steps that follow each other in `steps`.
    counts: Vec<i64>,
}

const UNSEEN: usize = usize::MAX;

impl StepCounts {
    fn new() -> StepCounts {
        StepCounts { place: Vec::new(), steps: Vec::new(), counts: Vec::new() }
    }

    fn add(&mut self, first: usize, count: usize, value: i64) {
        if self.place.len() < first + count {
            self.place.resize(first + count, UNSEEN);
        }
        for step in first..first + count {
            let mut place = self.place[step];
            if place == UNSEEN {
                place = self.steps.len();
                self.place[step] = place;
                self.steps.push(step);
                self.counts.push(0);
            }
            self.counts[place] += value;
        }
    }

    fn json(&self) -> Json {
        let mut items = Vec::with_capacity(self.steps.len());
        for i in 0..self.steps.len() {
            items.push((self.steps[i].to_string(), Json::Int(self.counts[i])));
        }
        Json::Map(items)
    }
}

/// Whether the text has the lower case word at the start of a word, and the number after `<word> count: ` if there
/// is one. The word `group` may stand between, as in `Hydroxyl group count: 2`.
fn group_count(analysis: &str, word: &str) -> (bool, Option<i64>) {
    let line = analysis.to_lowercase();
    let mut found = false;
    let mut from = 0;
    while let Some(at) = line[from..].find(word) {
        let start = from + at;
        let before = line[..start].chars().next_back();
        let boundary = match before {
            Some(c) => !(c.is_alphanumeric() || c == '_'),
            None => true,
        };
        from = start + word.len();
        if boundary {
            found = true;
            let rest = &line[from..];
            let rest = rest.strip_prefix(" group").unwrap_or(rest);
            if let Some(number) = rest.strip_prefix(" count: ") {
                let digits: String = number.chars().take_while(|c| c.is_ascii_digit()).collect();
                if let Ok(count) = digits.parse::<i64>() {
                    return (true, Some(count));
                }
            }
        }
        if word.is_empty() {
            break;
        }
    }
    (found, None)
}

/// Number of atoms of an element in a formula like C6H5O2.
fn formula_count(formula: &str, element: &str) -> i64 {
    let mut from = 0;
    while let Some(at) = formula[from..].find(element) {
        let rest = &formula[from + at + element.len()..];
        if !rest.starts_with(|c: char| c.is_ascii_lowercase()) {
            let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            return digits.parse::<i64>().unwrap_or(1);
        }
        from += at + element.len();
    }
    0
}

/// Formulas at the end of a run with the heteroatom, without the one that has the most carbon.
fn heteroatom_fragments(end: &[String], heteroatom: &str) -> Vec<String> {
    let mut parent = usize::MAX;
    let mut most = 0;
    for i in 0..end.len() {
        let carbons = formula_count(&end[i], "C");
        if carbons > most {
            most = carbons;
            parent = i;
        }
    }
    let mut found = Vec::new();
    for i in 0..end.len() {
        if i != parent && formula_count(&end[i], heteroatom) > 0 {
            found.push(end[i].clone());
        }
    }
    found
}

struct Statistics<'a> {
    runs: &'a [Run],
    states: &'a Texts,
    analyses: &'a Texts,
    /// Numbers of the states, the most common first.
    order: Vec<u32>,
    steps: Vec<usize>,
    names: Vec<String>,
    fragments: Vec<Vec<Fragment>>,
}

impl<'a> Statistics<'a> {
    fn new(read: &'a Runs, molecule: &str) -> Result<Statistics<'a>, String> {
        let count = read.states.list.len();
        let mut steps = vec![0; count];
        for run in &read.runs {
            for visit in &run.visits {
                steps[visit.state as usize] += visit.count;
            }
        }
        // States are numbered by their first appearance, and a stable sort keeps that for equal counts
        let mut order: Vec<u32> = (0..count as u32).collect();
        order.sort_by(|&a, &b| steps[b as usize].cmp(&steps[a as usize]));
        let mut parts = Vec::with_capacity(count);
        for smiles in &read.states.list {
            parts.push(fragments(smiles)?);
        }
        let mut names = vec![String::new(); count];
        let mut used: Vec<(String, usize)> = Vec::new();
        for &state in &order {
            let mut total = 0;
            let mut most = 0;
            for fragment in &parts[state as usize] {
                let carbons = fragment.count(6);
                total += carbons;
                most = most.max(carbons);
            }
            let lost = total - most;
            let letter = if lost > 25 { format!("Z{lost}") } else { ((b'A' + lost as u8) as char).to_string() };
            let name = format!("{molecule}_{letter}");
            let number = match used.iter_mut().find(|item| item.0 == name) {
                Some(item) => {
                    item.1 += 1;
                    item.1
                }
                None => {
                    used.push((name.clone(), 1));
                    1
                }
            };
            names[state as usize] = format!("{name}{number}");
        }
        Ok(Statistics {
            runs: &read.runs,
            states: &read.states,
            analyses: &read.analyses,
            order,
            steps,
            names,
            fragments: parts,
        })
    }

    fn name(&self, state: u32) -> String {
        if state == NOTHING { String::new() } else { self.names[state as usize].clone() }
    }

    fn smiles(&self, state: u32) -> &str {
        &self.states.list[state as usize]
    }

    /// The name of a state with this SMILES string, or the text itself.
    fn renamed(&self, text: &str) -> String {
        for &state in &self.order {
            if self.smiles(state) == text {
                return self.name(state);
            }
        }
        text.to_string()
    }

    fn isomer_names(&self) -> Json {
        Json::Map(self.order.iter().map(|&s| (self.smiles(s).to_string(), Json::Text(self.name(s)))).collect())
    }

    fn isomer_stats(&self) -> Json {
        Json::Map(self.order.iter().map(|&s| (self.name(s), int(self.steps[s as usize]))).collect())
    }

    fn isomer_runs(&self) -> Json {
        let count = self.names.len();
        let mut runs = vec![0usize; count];
        let mut last_run = vec![usize::MAX; count];
        for i in 0..self.runs.len() {
            for visit in &self.runs[i].visits {
                let state = visit.state as usize;
                if last_run[state] != i {
                    last_run[state] = i;
                    runs[state] += 1;
                }
            }
        }
        let mut order: Vec<u32> = (0..count as u32).collect();
        order.sort_by(|&a, &b| runs[b as usize].cmp(&runs[a as usize]));
        Json::Map(order.iter().map(|&s| (self.name(s), int(runs[s as usize]))).collect())
    }

    fn end_fragments(&self) -> Json {
        let mut counts: Vec<(String, usize)> = Vec::new();
        for run in self.runs {
            if let Some(end) = &run.end {
                for (i, formula) in end.iter().enumerate() {
                    // A run with two of the same fragment counts once
                    if end[..i].contains(formula) {
                        continue;
                    }
                    match counts.iter_mut().find(|item| item.0 == *formula) {
                        Some(item) => item.1 += 1,
                        None => counts.push((formula.clone(), 1)),
                    }
                }
            }
        }
        let mut items = Vec::new();
        for (formula, count) in counts {
            set(&mut items, self.renamed(&formula), int(count));
        }
        Json::Map(items)
    }

    fn transitions(&self, all: &[(u32, Vec<(u32, i64)>)], fragmentation: bool) -> Json {
        let dots = |state: u32| if state == NOTHING { 0 } else { self.fragments[state as usize].len() - 1 };
        let mut items = Vec::new();
        for (into, from) in all {
            let mut inner = Vec::new();
            for &(state, count) in from {
                if !fragmentation || dots(state) != dots(*into) {
                    inner.push((self.name(state), Json::Int(count)));
                }
            }
            if !inner.is_empty() {
                items.push((self.name(*into), Json::Map(inner)));
            }
        }
        Json::Map(items)
    }

    fn chemical_names(&self) -> Json {
        let mut items = Vec::new();
        for &state in &self.order {
            let mut formulas = Vec::new();
            for fragment in &self.fragments[state as usize] {
                let formula = Json::Text(fragment.formula(None));
                if !formulas.contains(&formula) {
                    formulas.push(formula);
                }
            }
            items.push((self.name(state), Json::List(formulas)));
        }
        Json::Map(items)
    }

    fn masses(&self) -> Json {
        let mut masses: Vec<(i64, Vec<Json>)> = Vec::new();
        for &state in &self.order {
            for fragment in &self.fragments[state as usize] {
                let formula = Json::Text(fragment.formula(None));
                let mass = fragment.nominal_mass();
                match masses.iter_mut().find(|item| item.0 == mass) {
                    Some(item) => {
                        if !item.1.contains(&formula) {
                            item.1.push(formula);
                        }
                    }
                    None => masses.push((mass, vec![formula])),
                }
            }
        }
        masses.sort_by(|a, b| b.0.cmp(&a.0));
        Json::Map(masses.into_iter().map(|(mass, formulas)| (mass.to_string(), Json::List(formulas))).collect())
    }

    /// Number of runs that still have the starting group, at every step.
    fn group_steps(&self, group: &str) -> Json {
        let mut word = group.to_lowercase();
        let mut least = 1;
        if let Some((rest, last)) = word.clone().rsplit_once('_') {
            if !last.is_empty() && last.bytes().all(|c| c.is_ascii_digit()) {
                least = last.parse::<i64>().unwrap_or(i64::MAX);
                word = rest.to_string();
            }
        }
        let mut counts = StepCounts::new();
        for run in self.runs {
            let mut present = true;
            for visit in &run.visits {
                if visit.event != Event::None {
                    let analysis = &self.analyses.list[visit.analysis as usize];
                    present = match group_count(analysis, &word) {
                        (false, _) => false,
                        (true, Some(count)) => count >= least,
                        (true, None) => least <= 1,
                    };
                }
                counts.add(visit.first, visit.count, present as i64);
            }
        }
        counts.json()
    }

    /// Number of runs that end with each combination of groups and fragments of the heteroatom.
    fn ending_groups(&self, group: &str, heteroatom: &str) -> Json {
        let groups: &[&str] = if heteroatom == "S" { &SULFUR_GROUPS } else { &OXYGEN_GROUPS };
        let mut endings: Vec<(String, usize)> = Vec::new();
        for run in self.runs {
            if run.visits.is_empty() {
                continue;
            }
            let mut last = None;
            for visit in &run.visits {
                if visit.event != Event::None {
                    last = Some(&self.analyses.list[visit.analysis as usize]);
                }
            }
            let key = match last {
                None => group.to_string(),
                Some(analysis) => {
                    let mut features = Vec::new();
                    for name in groups {
                        if let (_, Some(count)) = group_count(analysis, name) {
                            for _ in 0..count {
                                features.push(name.to_string());
                            }
                        }
                    }
                    if let Some(end) = &run.end {
                        features.append(&mut heteroatom_fragments(end, heteroatom));
                    }
                    features.sort();
                    if features.is_empty() { "other".to_string() } else { features.join(" / ") }
                }
            };
            match endings.iter_mut().find(|item| item.0 == key) {
                Some(item) => item.1 += 1,
                None => endings.push((key, 1)),
            }
        }
        let mut items = Vec::new();
        for (key, count) in endings {
            set(&mut items, self.renamed(&key), int(count));
        }
        Json::Map(items)
    }

    fn first_events(&self) -> Json {
        let mut items = Vec::new();
        for run in self.runs {
            if run.visits.is_empty() {
                continue;
            }
            let first = |event: Event| {
                for visit in &run.visits {
                    if visit.event != Event::None && (event == Event::None || visit.event == event) {
                        return int(visit.first);
                    }
                }
                Json::Null
            };
            let record = vec![
                ("isomerization".to_string(), first(Event::Isomerization)),
                ("fragmentation".to_string(), first(Event::Fragmentation)),
                ("recombination".to_string(), first(Event::Recombination)),
                ("anyChange".to_string(), first(Event::None)),
                ("lastStep".to_string(), int(run.last_step())),
            ];
            set(&mut items, run.name.clone(), Json::Map(record));
        }
        Json::Map(items)
    }

    fn state_keys(&self) -> Result<Json, String> {
        let mut items = Vec::new();
        for &state in &self.order {
            items.push((self.name(state), key_record(self.smiles(state))?));
        }
        Ok(Json::Map(items))
    }

    fn run_sequences(&self) -> Json {
        let mut items = Vec::new();
        for run in self.runs {
            let mut sequence = Vec::new();
            for i in 0..run.visits.len() {
                let visit = &run.visits[i];
                if i == 0 || visit.event != Event::None {
                    set_last(&mut sequence, visit.first.to_string(), Json::Text(self.name(visit.state)));
                }
            }
            if !sequence.is_empty() {
                set(&mut items, run.name.clone(), Json::Map(sequence));
            }
        }
        Json::Map(items)
    }

    /// Number of runs, at every step, in which each element is only in the largest piece.
    fn elemental_intact(&self, elements: &[String]) -> Json {
        // For every state the elements of its smaller fragments
        let mut lost: Vec<Vec<u8>> = Vec::new();
        for parts in &self.fragments {
            let mut parent = 0;
            for i in 0..parts.len() {
                if parts[i].heavy_atoms() > parts[parent].heavy_atoms() {
                    parent = i;
                }
            }
            let mut found = Vec::new();
            for i in 0..parts.len() {
                if i != parent {
                    found.extend(parts[i].counts.iter().map(|item| item.0));
                }
            }
            lost.push(found);
        }
        let mut items = Vec::new();
        let mut tracked = vec!["C".to_string()];
        tracked.extend_from_slice(elements);
        for element in tracked {
            let atom = crate::elements::atomic_number(element.as_bytes()).unwrap_or(0);
            let mut counts = StepCounts::new();
            for run in self.runs {
                for visit in &run.visits {
                    let intact = !lost[visit.state as usize].contains(&atom);
                    counts.add(visit.first, visit.count, intact as i64);
                }
            }
            set(&mut items, element, counts.json());
        }
        let mut counts = StepCounts::new();
        for run in self.runs {
            for visit in &run.visits {
                counts.add(visit.first, visit.count, 1);
            }
        }
        items.push(("runsAtStep".to_string(), counts.json()));
        Json::Map(items)
    }

    /// What the plots need of every run, without a line for every step.
    fn chart_data(&self) -> Json {
        let mut runs = Vec::new();
        for run in self.runs {
            let visits = run.visits.iter().map(|v| Json::List(vec![int(v.state as usize), int(v.count)])).collect();
            let last = run.visits.last();
            let pieces = match last {
                Some(visit) => self.fragments[visit.state as usize].len(),
                None => 0,
            };
            let end = match &run.end {
                Some(end) => Json::List(end.iter().map(|formula| Json::text(formula)).collect()),
                None => Json::Null,
            };
            runs.push(Json::Map(vec![
                ("name".to_string(), Json::text(&run.name)),
                ("final".to_string(), end),
                ("isomerized".to_string(), Json::Bool(run.has(Event::Isomerization))),
                ("fragmentedAtEnd".to_string(), Json::Bool(pieces > 1)),
                ("visits".to_string(), Json::List(visits)),
            ]));
        }
        let smiles = self.states.list.iter().map(|text| Json::text(text)).collect();
        Json::Map(vec![("smiles".to_string(), Json::List(smiles)), ("runs".to_string(), Json::List(runs))])
    }
}

/// As `set`, for keys that only repeat at the end.
fn set_last(items: &mut Vec<(String, Json)>, key: String, value: Json) {
    if let Some(item) = items.last_mut() {
        if item.0 == key {
            item.1 = value;
            return;
        }
    }
    items.push((key, value));
}

/// Keys and formulas of a state and of its largest fragment.
pub fn key_record(smiles: &str) -> Result<Json, String> {
    let largest = largest_fragment(smiles)?;
    let mut parts = fragments(smiles)?;
    parts.sort_by(|a, b| b.atoms().cmp(&a.atoms()));
    let formulas: Vec<String> = parts.iter().map(|part| part.formula(None)).collect();
    Ok(Json::Map(vec![
        ("key".to_string(), Json::Text(state_key(smiles)?)),
        ("largestFragmentKey".to_string(), Json::Text(state_key(largest)?)),
        ("formula".to_string(), Json::Text(formulas.join(" + "))),
        ("largestFragmentFormula".to_string(), Json::Text(Fragment::new(largest)?.formula(None))),
    ]))
}

fn collect_settings(runs: &[Run], options: &StatsOptions, carbons: i64, elements: &[String]) -> Json {
    let mut distinct: Vec<Json> = Vec::new();
    let mut known = 0;
    for run in runs {
        if let Some(settings) = &run.settings {
            known += 1;
            if !distinct.contains(settings) {
                distinct.push(settings.clone());
            }
        }
    }
    if distinct.len() > 1 {
        eprintln!(
            "Warning: The runs in {} were analysed with {} different sets of settings (bond distances, minimum \
             lifetime), the statistics mix them. See the settings block in full_log.txt.",
            options.folder,
            distinct.len()
        );
    }
    if known < runs.len() {
        eprintln!("Warning: {} logs have no recorded settings (made by an older version).", runs.len() - known);
    }
    let text = |value: &Option<String>| match value {
        Some(value) => Json::text(value),
        None => Json::Null,
    };
    let legend = match &options.legend_carbons {
        Some(carbons) => Json::List(carbons.iter().map(|&count| Json::Int(count)).collect()),
        None => Json::Null,
    };
    let statistics = vec![
        ("chart_name".to_string(), Json::text(&options.chart_name)),
        ("molecule_name".to_string(), Json::text(&options.molecule_name)),
        ("num_carbons".to_string(), Json::Int(carbons)),
        ("elements".to_string(), Json::List(elements.iter().map(|e| Json::text(e)).collect())),
        ("func_group".to_string(), text(&options.group)),
        ("legend_carbons".to_string(), legend),
        ("time_per_step_fs".to_string(), Json::Float(options.time_per_step_fs)),
        ("draw".to_string(), Json::Bool(options.draw)),
        ("coordinates".to_string(), Json::Bool(options.coordinates)),
    ];
    Json::Map(vec![
        (
            "program".to_string(),
            Json::Map(vec![
                ("breakdown".to_string(), Json::text(VERSION)),
                ("git".to_string(), Json::Null),
                ("rdkit".to_string(), Json::text("2026.09.3 (ported)")),
                ("python".to_string(), Json::Null),
            ]),
        ),
        ("analysis".to_string(), Json::List(distinct.clone())),
        ("runsWithoutRecordedSettings".to_string(), int(runs.len() - known)),
        ("analysisConsistent".to_string(), Json::Bool(distinct.len() <= 1 && known == runs.len())),
        ("statistics".to_string(), Json::Map(statistics)),
        ("created".to_string(), Json::Text(utc_now())),
    ])
}

/// The time now as 2026-12-24T13:05:09+00:00.
fn utc_now() -> String {
    let seconds = match std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH) {
        Ok(time) => time.as_secs(),
        Err(_) => 0,
    };
    let (day, rest) = (seconds / 86400, seconds % 86400);
    // Years that start in March, so that a leap day is the last day of one
    let days = day + 719468;
    let era = days / 146097;
    let in_era = days % 146097;
    let year_in_era = (in_era - in_era / 1460 + in_era / 36524 - in_era / 146096) / 365;
    let in_year = in_era - (365 * year_in_era + year_in_era / 4 - year_in_era / 100);
    let shifted = (5 * in_year + 2) / 153;
    let date = in_year - (153 * shifted + 2) / 5 + 1;
    let month = if shifted < 10 { shifted + 3 } else { shifted - 9 };
    let year = year_in_era + era * 400 + (month <= 2) as u64;
    format!("{year:04}-{month:02}-{date:02}T{:02}:{:02}:{:02}+00:00", rest / 3600, rest / 60 % 60, rest % 60)
}

fn read_logs(folder: &str, names: &[String], jobs: usize) -> Result<Vec<(Vec<u8>, Runs)>, String> {
    let results = crate::parallel(names.len(), jobs, |i| {
        let path = format!("{folder}/{}", names[i]);
        let text = std::fs::read(&path).map_err(|error| format!("{path}: {error}"))?;
        if !is_complete(&text) {
            eprintln!("Warning: {} is incomplete and is ignored.", names[i]);
            return Ok(None);
        }
        let runs = parse_runs(&text, i).map_err(|error| format!("{path}: {error}"))?;
        Ok(Some((text, runs)))
    });
    let mut read = Vec::new();
    for result in results {
        let result: Result<Option<(Vec<u8>, Runs)>, String> = result;
        if let Some(log) = result? {
            read.push(log);
        }
    }
    Ok(read)
}

/// Number of carbons and elements at the first step of the first log.
pub fn infer_molecule(folder: &str) -> Result<(i64, Vec<String>), String> {
    for name in list_run_logs(folder)? {
        let path = format!("{folder}/{name}");
        let text = std::fs::read(&path).map_err(|error| format!("{path}: {error}"))?;
        let mut end = text.len().min(1 << 16);
        while end < text.len() && text[end - 1] != b'\n' {
            end += 1;
        }
        let read = parse_runs(&text[..end], 0)?;
        for run in &read.runs {
            if let Some(visit) = run.visits.first() {
                let mut atoms = Vec::new();
                let mut carbons = 0;
                for fragment in fragments(&read.states.list[visit.state as usize])? {
                    carbons += fragment.count(6) as i64;
                    atoms.extend(fragment.counts.iter().map(|item| item.0));
                }
                return Ok((carbons, order_elements(atoms)));
            }
        }
    }
    Err(format!("No _log.txt files with steps found in {folder}."))
}

pub fn make_statistics(options: &StatsOptions) -> Result<(), String> {
    let folder = &options.folder;
    let names = list_run_logs(folder)?;
    if names.is_empty() {
        println!("No _log.txt files found in {folder}.");
        return Ok(());
    }
    let (mut carbons, mut elements) = (0, Vec::new());
    if options.num_carbons.is_none() || options.elements.is_none() {
        (carbons, elements) = infer_molecule(folder)?;
    }
    if let Some(given) = options.num_carbons {
        carbons = given;
    }
    if let Some(given) = &options.elements {
        elements = given.clone();
    }
    if options.num_carbons.is_none() || options.elements.is_none() {
        println!("Using {carbons} carbons and elements {}.", elements.join(","));
    }
    let heteroatom = if elements.iter().any(|e| e == "S") { "S" } else { "O" };
    let logs = read_logs(folder, &names, options.jobs)?;
    let mut all = Runs { runs: Vec::new(), states: Texts::new(), analyses: Texts::new() };
    let mut texts = Vec::new();
    for (text, runs) in logs {
        texts.push(text);
        all.append(runs);
    }
    let statistics = Statistics::new(&all, &options.molecule_name)?;
    let settings = collect_settings(&all.runs, options, carbons, &elements);
    let transitions = Transitions::of(&all.runs);
    let net = transitions.net();
    let first_events = statistics.first_events();
    let mut blocks = vec![
        ("isomerNames", statistics.isomer_names()),
        ("isomerStats", statistics.isomer_stats()),
        ("isomerRuns", statistics.isomer_runs()),
        ("endFragmentStats", statistics.end_fragments()),
        ("isomerizationStats", statistics.transitions(&transitions.into, false)),
        ("netIsomerizationStats", statistics.transitions(&net, false)),
        ("fragmentationStats", statistics.transitions(&net, true)),
        ("isomerChemicalNames", statistics.chemical_names()),
        ("isomerMasses", statistics.masses()),
    ];
    let mut group_name = "";
    if let Some(group) = &options.group {
        group_name = group;
        blocks.push(("groupSteps", statistics.group_steps(group)));
        blocks.push(("endingGroups", statistics.ending_groups(group, heteroatom)));
    }
    blocks.push(("firstEvents", first_events.clone()));
    blocks.push(("stateKeys", statistics.state_keys()?));
    blocks.push(("runSequences", statistics.run_sequences()));
    blocks.push(("settings", settings.clone()));

    let mut end = String::new();
    let mut sections = Vec::new();
    for (key, block) in blocks {
        let heading = heading(key, group_name, heteroatom);
        end.push_str(&heading);
        end.push('\n');
        block.write(&mut end, Some(0));
        end.push('\n');
        sections.push((heading, block));
    }
    let path = format!("{folder}/{FULL_LOG_FILE}");
    let failed = |error: std::io::Error| format!("{path}: {error}");
    let mut file = File::create(&path).map_err(failed)?;
    for text in &texts {
        file.write_all(text).map_err(failed)?;
        file.write_all(b"\n\n").map_err(failed)?;
    }
    file.write_all(end.as_bytes()).map_err(failed)?;
    drop(file);

    let tracked: Vec<String> = elements.iter().filter(|e| *e != "C" && *e != "H").cloned().collect();
    let summary = Json::Map(vec![
        ("molecule".to_string(), Json::text(&options.molecule_name)),
        ("heteroatom".to_string(), Json::text(heteroatom)),
        ("timePerStepFs".to_string(), Json::Float(options.time_per_step_fs)),
        ("numRuns".to_string(), int(all.runs.len())),
        ("sections".to_string(), Json::Map(sections)),
        ("settings".to_string(), settings),
        ("firstEvents".to_string(), first_events),
        ("elementalIntact".to_string(), statistics.elemental_intact(&tracked)),
        ("version".to_string(), Json::Int(SUMMARY_VERSION)),
    ]);
    write_json(&format!("{folder}/{SUMMARY_FILE}"), &summary)?;
    if options.chart_data {
        write_json(&format!("{folder}/{CHART_DATA_FILE}"), &statistics.chart_data())?;
    }
    Ok(())
}

fn write_json(path: &str, value: &Json) -> Result<(), String> {
    std::fs::write(path, value.compact()).map_err(|error| format!("{path}: {error}"))
}

/// The summary of a folder, if there is one that is not older than full_log.txt.
pub fn load_summary(folder: &str) -> Option<Json> {
    let path = format!("{folder}/{SUMMARY_FILE}");
    let made = std::fs::metadata(&path).ok()?.modified().ok()?;
    if let Ok(full) = std::fs::metadata(format!("{folder}/{FULL_LOG_FILE}")) {
        if made < full.modified().ok()? {
            return None;
        }
    }
    let summary = Json::parse(&std::fs::read(&path).ok()?)?;
    if summary.get("version")?.as_int()? == SUMMARY_VERSION { Some(summary) } else { None }
}

/// A statistics block, from the summary or, without one, from the end of full_log.txt.
pub fn load_block(folder: &str, summary: &Option<Json>, key: &str) -> Option<Json> {
    let heading = heading(key, "", "O");
    if let Some(summary) = summary {
        return summary.get("sections")?.get(&heading).cloned();
    }
    let text = std::fs::read(format!("{folder}/{FULL_LOG_FILE}")).ok()?;
    let title = format!("\n{heading}\n");
    let title = title.as_bytes();
    let mut at = 0;
    while at + title.len() <= text.len() {
        if text[at] == b'\n' && text[at..].starts_with(title) {
            let start = at + title.len();
            let mut end = start;
            loop {
                let next = match crate::mol::find_newline(&text, end) {
                    Some(next) => next,
                    None => text.len(),
                };
                let line = &text[end..next];
                if line == b"}" || line == b"{}" || next == text.len() {
                    return Json::parse(&text[start..next]);
                }
                end = next + 1;
            }
        }
        at = crate::mol::find_newline(&text, at + 1)?;
    }
    None
}
