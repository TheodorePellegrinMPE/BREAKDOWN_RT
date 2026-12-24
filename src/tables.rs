//! The csv tables: states that several folders share, and energies from .out files.

use crate::json::{Json, python_float};
use crate::runs::list_files;
use crate::stats::{key_record, load_block, load_summary};
use std::collections::HashMap;

fn cell(text: &str) -> String {
    if text.contains(|c| c == ',' || c == '"' || c == '\n' || c == '\r') {
        return format!("\"{}\"", text.replace("\"", "\"\""));
    }
    text.to_string()
}

fn csv_line(cells: &[String]) -> String {
    let cells: Vec<String> = cells.iter().map(|text| cell(text)).collect();
    cells.join(",") + "\r\n"
}

/// A state with its name, number of runs and number of steps in one folder.
struct Found {
    name: String,
    runs: i64,
    steps: i64,
}

struct Row {
    key: String,
    formula: String,
    states: Vec<Vec<Found>>,
}

impl Row {
    fn total(&self, value: impl Fn(&Found) -> i64) -> i64 {
        self.states.iter().map(|states| states.iter().map(&value).sum::<i64>()).sum()
    }
}

/// Lines up the states of several folders by their connectivity, prints the most common and writes all as csv.
pub fn match_states(folders: &[String], labels: &[String], largest: bool, top: usize, output: &str) -> Result<(), String> {
    let key_field = if largest { "largestFragmentKey" } else { "key" };
    let formula_field = if largest { "largestFragmentFormula" } else { "formula" };
    let mut rows: Vec<Row> = Vec::new();
    let mut places: HashMap<String, usize> = HashMap::new();
    for (column, folder) in folders.iter().enumerate() {
        let summary = load_summary(folder);
        let mut keys = load_block(folder, &summary, "stateKeys");
        if keys.is_none() {
            // Results of older versions have no keys
            if let Some(names) = load_block(folder, &summary, "isomerNames") {
                let mut items = Vec::new();
                for (smiles, name) in names.items() {
                    items.push((name.as_text().unwrap_or("").to_string(), key_record(smiles)?));
                }
                keys = Some(Json::Map(items));
            }
        }
        let Some(keys) = keys else {
            return Err(format!("{folder} has no full_log.txt with statistics, run makechartsandstats first."));
        };
        let numbers = |key: &str| {
            let mut numbers: HashMap<String, i64> = HashMap::new();
            if let Some(block) = load_block(folder, &summary, key) {
                for (name, value) in block.items() {
                    numbers.insert(name.clone(), value.as_int().unwrap_or(0));
                }
            }
            numbers
        };
        let (runs, steps) = (numbers("isomerRuns"), numbers("isomerStats"));
        for (name, record) in keys.items() {
            let field = |name: &str| record.get(name).and_then(|value| value.as_text()).unwrap_or("").to_string();
            let key = field(key_field);
            let place = match places.get(&key) {
                Some(&place) => place,
                None => {
                    places.insert(key.clone(), rows.len());
                    let states = labels.iter().map(|_| Vec::new()).collect();
                    rows.push(Row { key, formula: field(formula_field), states });
                    rows.len() - 1
                }
            };
            let number = |numbers: &HashMap<String, i64>| numbers.get(name).copied().unwrap_or(0);
            rows[place].states[column].push(Found { name: name.clone(), runs: number(&runs), steps: number(&steps) });
        }
    }
    for row in rows.iter_mut() {
        for states in row.states.iter_mut() {
            states.sort_by(|a, b| b.runs.cmp(&a.runs));
        }
    }
    rows.sort_by(|a, b| {
        let runs = b.total(|s| s.runs).cmp(&a.total(|s| s.runs));
        let steps = b.total(|s| s.steps).cmp(&a.total(|s| s.steps));
        runs.then(steps).then(a.key.cmp(&b.key))
    });

    let mut header = vec!["key".to_string(), "formula".to_string()];
    for label in labels {
        for column in ["states", "runs", "steps"] {
            header.push(format!("{label} {column}"));
        }
    }
    let mut text = csv_line(&header);
    let mut shared = 0;
    for row in &rows {
        let mut cells = vec![row.key.clone(), row.formula.clone()];
        for states in &row.states {
            let names: Vec<String> = states.iter().map(|s| s.name.clone()).collect();
            cells.push(names.join(" "));
            cells.push(states.iter().map(|s| s.runs).sum::<i64>().to_string());
            cells.push(states.iter().map(|s| s.steps).sum::<i64>().to_string());
        }
        text.push_str(&csv_line(&cells));
        if row.states.iter().all(|states| !states.is_empty()) {
            shared += 1;
        }
    }
    std::fs::create_dir_all(output).map_err(|error| format!("{output}: {error}"))?;
    let path = format!("{output}/state_matches.csv");
    std::fs::write(&path, text).map_err(|error| format!("{path}: {error}"))?;

    let what = if largest { "largest fragments" } else { "states" };
    println!("{} distinct {what}, {shared} found in every folder. Most common first:", rows.len());
    let mut table = vec![vec!["key".to_string(), "formula".to_string()]];
    table[0].extend_from_slice(labels);
    for row in rows.iter().take(top) {
        let mut line = vec![row.key.clone(), row.formula.clone()];
        for states in &row.states {
            let cells: Vec<String> = states.iter().map(|s| format!("{} ({} runs)", s.name, s.runs)).collect();
            line.push(if cells.is_empty() { "-".to_string() } else { cells.join(", ") });
        }
        table.push(line);
    }
    print_table(&table);
    println!("Saved {path}.");
    Ok(())
}

/// Prints rows with aligned columns.
pub fn print_table(table: &[Vec<String>]) {
    let mut widths = vec![0; table[0].len()];
    for line in table {
        for i in 0..line.len() {
            widths[i] = widths[i].max(line[i].chars().count());
        }
    }
    for line in table {
        let mut out = String::new();
        for i in 0..line.len() {
            if i > 0 {
                out.push_str("  ");
            }
            out.push_str(&line[i]);
            for _ in line[i].chars().count()..widths[i] {
                out.push(' ');
            }
        }
        println!("{}", out.trim_end());
    }
}

/// Writes rows as csv and says so.
pub fn write_table(path: &str, table: &[Vec<String>]) -> Result<(), String> {
    let text: String = table.iter().map(|line| csv_line(line)).collect();
    std::fs::write(path, text).map_err(|error| format!("{path}: {error}"))?;
    println!("Saved {path}");
    Ok(())
}

/// Writes the energies of the .out files of a folder that have one.
pub fn energies_table(folder: &str) -> Result<(), String> {
    let keyword = "DFTB electronic energy    [Hartree] =";
    let mut found = Vec::new();
    for name in list_files(folder)? {
        if !name.ends_with(".out") {
            continue;
        }
        let path = format!("{folder}/{name}");
        let text = std::fs::read(&path).map_err(|error| format!("{path}: {error}"))?;
        for line in text.split(|&c| c == b'\n') {
            let line = String::from_utf8_lossy(line);
            if line.contains(keyword) {
                let last = line.rsplit('=').next().unwrap_or("").trim().to_string();
                let energy = last.parse::<f64>().map_err(|_| format!("{path} has an energy that can't be read: {last}"))?;
                found.push((name.clone(), energy));
                break;
            }
        }
    }
    if found.is_empty() {
        println!(
            "No \"DFTB electronic energy\" lines found in the .out files, they are only written by single point and \
             optimization runs, not MD runs."
        );
        return Ok(());
    }
    found.sort_by(|a, b| a.0.to_lowercase().cmp(&b.0.to_lowercase()));
    let mut text = csv_line(&["File".to_string(), "Energy [Hartree]".to_string()]);
    for (name, energy) in found {
        text.push_str(&csv_line(&[name, python_float(energy)]));
    }
    let path = format!("{folder}/energies_table.csv");
    std::fs::write(&path, text).map_err(|error| format!("{path}: {error}"))?;
    println!("Energy data saved to {path}");
    Ok(())
}
