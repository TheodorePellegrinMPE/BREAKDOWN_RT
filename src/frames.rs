//! Writes geometries of the trajectories as .xyz files: one of a state, or the steps around a transition.

use crate::analysis::{Options, States};
use crate::elements::ELEMENTS;
use crate::json::Json;
use crate::mol::{Sink, read_trajectory};
use crate::runs::{LOG_SUFFIX, Run, Texts, list_run_logs, parse_runs, stem};
use crate::stats::{load_block, load_summary};

pub struct FrameOptions {
    pub folder: String,
    pub state: String,
    pub from_state: Option<String>,
    pub before: usize,
    pub after: usize,
    pub max_runs: usize,
    pub largest_fragment: bool,
    pub output: String,
}

/// A stretch of steps in one state. Unlike a visit it goes on over events that lead back to the same state.
struct Stay {
    state: u32,
    first: usize,
    last: usize,
}

fn stays(run: &Run) -> Vec<Stay> {
    let mut stays: Vec<Stay> = Vec::new();
    for visit in &run.visits {
        let last = visit.first + visit.count - 1;
        match stays.last_mut() {
            Some(stay) if stay.state == visit.state => stay.last = last,
            _ => stays.push(Stay { state: visit.state, first: visit.first, last }),
        }
    }
    stays
}

/// First and last step to write, and the step of the transition, or the middle of the longest stay.
fn find_wanted(run: &Run, states: &Texts, target: &str, source: Option<&str>, options: &FrameOptions) -> Option<[usize; 3]> {
    let stays = stays(run);
    let is = |stay: &Stay, smiles: &str| states.list[stay.state as usize] == smiles;
    let Some(source) = source else {
        let mut best: Option<&Stay> = None;
        for stay in &stays {
            if is(stay, target) {
                best = match best {
                    Some(old) if old.last - old.first >= stay.last - stay.first => best,
                    _ => Some(stay),
                };
            }
        }
        let best = best?;
        return Some([best.first, best.last, (best.first + best.last) / 2]);
    };
    for i in 1..stays.len() {
        let (previous, current) = (&stays[i - 1], &stays[i]);
        if is(previous, source) && is(current, target) {
            let start = previous.first.max(current.first.saturating_sub(options.before));
            let end = current.last.min(current.first + options.after);
            return Some([start, end, current.first]);
        }
    }
    None
}

struct Kept {
    states: States,
    first: usize,
    last: usize,
    coordinates: Vec<Vec<f64>>,
    bonds: Vec<Vec<(usize, usize)>>,
}

impl Sink for Kept {
    fn frame(&mut self, atoms: &[u8], step: usize, xyz: &[f64]) {
        if step > self.last {
            return;
        }
        self.states.frame(atoms, step, xyz);
        if step >= self.first {
            self.coordinates.push(xyz.to_vec());
            self.bonds.push(self.states.last_bonds());
        }
    }
}

impl Kept {
    fn smiles(&self, step: usize) -> &str {
        let pattern = self.states.patterns[step] as usize;
        &self.states.smiles[self.states.smiles_of[pattern] as usize]
    }
}

/// Atoms of the fragment with the most heavy atoms, then the most atoms, then the lowest first atom.
fn largest_atoms(atoms: &[u8], bonds: &[(usize, usize)]) -> Vec<usize> {
    let mut piece: Vec<usize> = (0..atoms.len()).collect();
    for &(a, b) in bonds {
        let (from, to) = (piece[a].max(piece[b]), piece[a].min(piece[b]));
        for atom in 0..atoms.len() {
            if piece[atom] == from {
                piece[atom] = to;
            }
        }
    }
    let mut best = Vec::new();
    let mut best_size = (0, 0);
    for first in 0..atoms.len() {
        let members: Vec<usize> = (0..atoms.len()).filter(|&atom| piece[atom] == first).collect();
        let size = (members.iter().filter(|&&atom| atoms[atom] != 1).count(), members.len());
        if size > best_size {
            best = members;
            best_size = size;
        }
    }
    best
}

fn logged<'a>(run: &Run, states: &'a Texts, step: usize) -> &'a str {
    for visit in &run.visits {
        if step >= visit.first && step < visit.first + visit.count {
            return &states.list[visit.state as usize];
        }
    }
    ""
}

/// Writes the frames and gives the paths of the files.
pub fn extract_frames(options: &FrameOptions) -> Result<Vec<String>, String> {
    let folder = &options.folder;
    let summary = load_summary(folder);
    let Some(names) = load_block(folder, &summary, "isomerNames") else {
        return Err(format!("{folder} has no full_log.txt with statistics, run makechartsandstats first."));
    };
    let smiles_of = |name: &str| {
        for (smiles, value) in names.items() {
            if value.as_text() == Some(name) {
                return Ok(smiles.clone());
            }
        }
        Err(format!(
            "{name} is not a state name in {folder}/full_log.txt, the names are listed under \"Automatically generated \
             molecule names.\""
        ))
    };
    let target = smiles_of(&options.state)?;
    let source = match &options.from_state {
        Some(name) => Some(smiles_of(name)?),
        None => None,
    };
    let time_per_step = match &summary {
        Some(summary) => summary.get("timePerStepFs").and_then(|value| value.as_float()).unwrap_or(5.0),
        None => 5.0,
    };
    std::fs::create_dir_all(&options.output).map_err(|error| format!("{}: {error}", options.output))?;
    let sequences = load_block(folder, &summary, "runSequences");
    let mut written = Vec::new();
    let mut used = 0;
    for log in list_run_logs(folder)? {
        if used >= options.max_runs {
            break;
        }
        if let Some(sequences) = &sequences {
            if !visits_states(sequences, &log, options) {
                continue;
            }
        }
        let path = format!("{folder}/{log}");
        let text = std::fs::read(&path).map_err(|error| format!("{path}: {error}"))?;
        let read = parse_runs(&text, 0)?;
        let Some(run) = read.runs.first() else { continue };
        let Some(wanted) = find_wanted(run, &read.states, &target, source.as_deref(), options) else { continue };
        let mut paths = write_run(run, &read.states, wanted, options, &names, time_per_step)?;
        if !paths.is_empty() {
            written.append(&mut paths);
            used += 1;
        }
    }
    Ok(written)
}

fn visits_states(sequences: &Json, log: &str, options: &FrameOptions) -> bool {
    let has = |sequence: &Json, name: &str| sequence.items().iter().any(|item| item.1.as_text() == Some(name));
    for (run, sequence) in sequences.items() {
        if format!("{}{LOG_SUFFIX}", stem(run)) == log && has(sequence, &options.state) {
            let from = match &options.from_state {
                Some(name) => has(sequence, name),
                None => true,
            };
            if from {
                return true;
            }
        }
    }
    false
}

fn write_run(run: &Run, texts: &Texts, wanted: [usize; 3], options: &FrameOptions, names: &Json, time_per_step: f64) -> Result<Vec<String>, String> {
    let [first, last, event] = wanted;
    let mol = format!("{}/{}", options.folder, run.name);
    if std::fs::metadata(&mol).is_err() {
        eprintln!("Warning: {mol} is missing, the frames of {} are not written.", run.name);
        return Ok(Vec::new());
    }
    let mut analysis = Options::new();
    if let Some(settings) = &run.settings {
        let distance = |name: &str| settings.get(name).and_then(|value| value.as_float());
        analysis.formation = distance("formation_distance").unwrap_or(analysis.formation);
        analysis.breaking = distance("break_distance").unwrap_or(analysis.breaking);
    }
    let mut kept = Kept { states: States::new(&analysis), first, last, coordinates: Vec::new(), bonds: Vec::new() };
    let atoms = read_trajectory(&mol, None, &mut kept)?;
    if kept.coordinates.len() != last - first + 1 {
        return Err(format!("{mol} has fewer steps than the log of {}.", run.name));
    }
    let select = |steps: &[usize]| {
        let mut chosen = vec![!options.largest_fragment; atoms.len()];
        if options.largest_fragment {
            for &step in steps {
                for atom in largest_atoms(&atoms, &kept.bonds[step - first]) {
                    chosen[atom] = true;
                }
            }
        }
        (0..atoms.len()).filter(|&atom| chosen[atom]).collect::<Vec<usize>>()
    };
    let write = |path: String, steps: std::ops::Range<usize>, chosen: &[usize]| {
        let mut text = String::new();
        for step in steps {
            let smiles = logged(run, texts, step);
            let state = names.get(smiles).and_then(|name| name.as_text()).unwrap_or("?");
            let time = step as f64 * time_per_step / 1000.0;
            text.push_str(&format!("{}\n{} step {step} t={time:.3} ps state {state}\n", chosen.len(), run.name));
            let xyz = &kept.coordinates[step - first];
            for &atom in chosen {
                let symbol = ELEMENTS[atoms[atom] as usize].symbol;
                let (x, y, z) = (xyz[3 * atom], xyz[3 * atom + 1], xyz[3 * atom + 2]);
                text.push_str(&format!("{symbol:2} {x:14.6} {y:14.6} {z:14.6}\n"));
            }
        }
        std::fs::write(&path, text).map_err(|error| format!("{path}: {error}"))?;
        Ok::<String, String>(path)
    };
    let stem = stem(&run.name);
    let output = &options.output;
    let Some(source) = &options.from_state else {
        // The middle of the longest stay, or the closest step to it whose bonds give the logged state
        let mut frame = None;
        for distance in 0..=last - first {
            for step in [event.wrapping_sub(distance), event + distance] {
                if frame.is_none() && step >= first && step <= last && kept.smiles(step) == logged(run, texts, step) {
                    frame = Some(step);
                }
            }
        }
        if frame.is_none() {
            eprintln!(
                "Warning: No frame of {} in {} has the bonds of the logged state, check that the run was analysed with \
                 the settings in its log. Writing the middle frame.",
                options.state, run.name
            );
        }
        let frame = frame.unwrap_or(event);
        let path = format!("{output}/{}__{stem}_step{frame}.xyz", options.state);
        return Ok(vec![write(path, frame..frame + 1, &select(&[frame]))?]);
    };
    for step in [first, last] {
        if kept.smiles(step) != logged(run, texts, step) {
            eprintln!(
                "Warning: The bonds at step {step} of {} do not give the logged state, check that the run was analysed \
                 with the settings in its log.",
                run.name
            );
        }
    }
    let chosen = select(&[first, last]);
    let name = format!("{output}/{source}_to_{}__{stem}_step{event}", options.state);
    Ok(vec![
        write(format!("{name}.xyz"), first..last + 1, &chosen)?,
        write(format!("{name}_reactant.xyz"), first..first + 1, &chosen)?,
        write(format!("{name}_product.xyz"), last..last + 1, &chosen)?,
    ])
}
