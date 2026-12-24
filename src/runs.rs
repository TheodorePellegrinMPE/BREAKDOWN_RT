//! Reads run logs back, as visits: stretches of steps in one state.

use crate::json::Json;
use crate::mol::find_newline;
use std::collections::HashMap;

pub const LOG_SUFFIX: &str = "_log.txt";
pub const FULL_LOG_FILE: &str = "full_log.txt";
const STEP_PREFIX: &[u8] = b"At step";
const FINAL_PREFIX: &[u8] = b"Final molecules present: ";
const SETTINGS_PREFIX: &[u8] = b"Settings: ";

#[derive(Clone, Copy, PartialEq)]
pub enum Event {
    None,
    Isomerization,
    Fragmentation,
    Recombination,
}

/// Consecutive steps in one state. Only its first step can have an event.
pub struct Visit {
    pub first: usize,
    pub count: usize,
    pub event: Event,
    pub state: u32,
    /// The analysis line, if there is an event.
    pub analysis: u32,
}

pub struct Run {
    pub name: String,
    pub visits: Vec<Visit>,
    pub end: Option<Vec<String>>,
    pub settings: Option<Json>,
}

impl Run {
    fn new(name: &str) -> Run {
        Run { name: name.to_string(), visits: Vec::new(), end: None, settings: None }
    }

    pub fn has(&self, event: Event) -> bool {
        self.visits.iter().any(|visit| visit.event == event)
    }

    pub fn last_step(&self) -> usize {
        match self.visits.last() {
            Some(visit) => visit.first + visit.count - 1,
            None => 0,
        }
    }
}

/// Texts that occur many times, each kept once.
pub struct Texts {
    numbers: HashMap<String, u32>,
    pub list: Vec<String>,
}

impl Texts {
    pub fn new() -> Texts {
        Texts { numbers: HashMap::new(), list: Vec::new() }
    }

    pub fn number(&mut self, text: &str) -> u32 {
        if let Some(&number) = self.numbers.get(text) {
            return number;
        }
        let number = self.list.len() as u32;
        self.list.push(text.to_string());
        self.numbers.insert(text.to_string(), number);
        number
    }
}

pub struct Runs {
    pub runs: Vec<Run>,
    pub states: Texts,
    pub analyses: Texts,
}

fn lossy(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).to_string()
}

fn trimmed(line: &[u8]) -> &[u8] {
    if line.ends_with(b"\r") { &line[..line.len() - 1] } else { line }
}

fn after_colon(line: &[u8]) -> String {
    match lossy(line).split_once(": ") {
        Some((_, rest)) => rest.to_string(),
        None => String::new(),
    }
}

/// A run log is complete if it has steps and its last line, the log of an analysis that was stopped is not.
pub fn is_complete(text: &[u8]) -> bool {
    let mut steps = false;
    let mut end = false;
    // The last line is close to the end and the first step close to the start, so this hardly reads anything
    let tail = &text[text.len().saturating_sub(4096)..];
    let mut at = 0;
    while at < tail.len() {
        end = end || tail[at..].starts_with(FINAL_PREFIX);
        at += 1;
    }
    at = 0;
    while at < text.len() && !(steps && end) {
        steps = steps || text[at..].starts_with(STEP_PREFIX);
        end = end || text[at..].starts_with(FINAL_PREFIX);
        at = match find_newline(text, at) {
            Some(next) => next + 1,
            None => text.len(),
        };
    }
    steps && end
}

/// Reads the runs of one log file. `before` is the number of runs read earlier, for the names of runs without one.
pub fn parse_runs(text: &[u8], before: usize) -> Result<Runs, String> {
    let mut read = Runs { runs: Vec::new(), states: Texts::new(), analyses: Texts::new() };
    let mut at = 0;
    // The text after the number of the last step, if nothing happened at that step
    let mut same: &[u8] = b"";
    let mut last_step = 0;
    while at < text.len() {
        let line = &text[at..];
        if !same.is_empty() && line.starts_with(b"At step ") {
            let mut digits = 8;
            let mut step = 0usize;
            while digits < line.len() && line[digits].is_ascii_digit() && digits < 20 {
                step = step * 10 + (line[digits] - b'0') as usize;
                digits += 1;
            }
            let rest = &line[digits..];
            if step == last_step + 1 && rest.starts_with(same) {
                let place = read.runs.len() - 1;
                let visits = &mut read.runs[place].visits;
                let visit = visits.len() - 1;
                visits[visit].count += 1;
                last_step = step;
                at += digits + same.len();
                continue;
            }
        }
        let end = match find_newline(text, at) {
            Some(end) => end,
            None => text.len(),
        };
        let line = trimmed(&text[at..end]);
        let start = at;
        at = end + 1;
        if line.starts_with(b"In file") {
            read.runs.push(Run::new(after_colon(line).trim()));
            same = b"";
        } else if line.starts_with(STEP_PREFIX) {
            let new = match read.runs.last() {
                Some(run) => run.end.is_some(),
                None => true,
            };
            if new {
                let name = format!("run_{}", before + read.runs.len() + 1);
                read.runs.push(Run::new(&name));
            }
            let content = lossy(line);
            let parts: Vec<&str> = content.split_whitespace().collect();
            let bad = || format!("A log has a line that can't be read: {content}");
            if parts.len() < 4 {
                return Err(bad());
            }
            let step = match parts[2].trim_end_matches(':').parse::<usize>() {
                Ok(step) => step,
                Err(_) => return Err(bad()),
            };
            let event = match (parts.len(), parts[3]) {
                (5, "Isomerization") => Event::Isomerization,
                (5, "Fragmentation") => Event::Fragmentation,
                (5, "Recombination") => Event::Recombination,
                _ => Event::None,
            };
            let state = read.states.number(parts[parts.len() - 1]);
            let mut analysis = 0;
            if event != Event::None {
                let next = if at < text.len() { &text[at..] } else { b"" };
                let next_end = match find_newline(next, 0) {
                    Some(end) => end,
                    None => next.len(),
                };
                analysis = read.analyses.number(&lossy(trimmed(&next[..next_end])));
            }
            let place = read.runs.len() - 1;
            let visits = &mut read.runs[place].visits;
            let mut joined = false;
            if let Some(visit) = visits.last_mut() {
                if event == Event::None && visit.state == state && visit.first + visit.count == step {
                    visit.count += 1;
                    joined = true;
                }
            }
            if !joined {
                visits.push(Visit { first: step, count: 1, event, state, analysis });
            }
            last_step = step;
            same = b"";
            if event == Event::None && end < text.len() {
                let mut colon = start;
                while colon < end && text[colon] != b':' {
                    colon += 1;
                }
                same = &text[colon..end + 1];
            }
        } else if line.starts_with(FINAL_PREFIX) {
            same = b"";
            if let Some(run) = read.runs.last_mut() {
                run.end = Some(after_colon(line).split(", ").map(|part| part.to_string()).collect());
            }
        } else if line.starts_with(SETTINGS_PREFIX) {
            if let Some(run) = read.runs.last_mut() {
                if run.visits.is_empty() {
                    match Json::parse(&line[SETTINGS_PREFIX.len()..]) {
                        Some(settings) => run.settings = Some(settings),
                        None => return Err(format!("The settings of {} can't be read.", run.name)),
                    }
                }
            }
        }
    }
    Ok(read)
}

impl Runs {
    /// Adds the runs of the next file, whose texts have other numbers.
    pub fn append(&mut self, other: Runs) {
        let states: Vec<u32> = other.states.list.iter().map(|text| self.states.number(text)).collect();
        let analyses: Vec<u32> = other.analyses.list.iter().map(|text| self.analyses.number(text)).collect();
        for mut run in other.runs {
            for visit in run.visits.iter_mut() {
                visit.state = states[visit.state as usize];
                if visit.event != Event::None {
                    visit.analysis = analyses[visit.analysis as usize];
                }
            }
            self.runs.push(run);
        }
    }
}

/// Names of the run logs in a folder, sorted, without full_log.txt.
pub fn list_run_logs(folder: &str) -> Result<Vec<String>, String> {
    let names = list_files(folder)?;
    Ok(names.into_iter().filter(|name| name.ends_with(LOG_SUFFIX) && !name.ends_with(FULL_LOG_FILE)).collect())
}

pub fn list_files(folder: &str) -> Result<Vec<String>, String> {
    let entries = std::fs::read_dir(folder).map_err(|error| format!("{folder}: {error}"))?;
    let mut names = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|error| format!("{folder}: {error}"))?;
        if let Ok(name) = entry.file_name().into_string() {
            names.push(name);
        }
    }
    names.sort();
    Ok(names)
}

pub fn stem(name: &str) -> &str {
    match name.rfind('.') {
        Some(at) if at > 0 => &name[..at],
        _ => name,
    }
}
