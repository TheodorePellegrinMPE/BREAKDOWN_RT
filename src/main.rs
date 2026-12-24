//! BREAKDOWN in Rattle: from deMon .mol trajectories to logs and statistics. Run it without arguments for its commands.

mod analysis;
mod bonds;
mod canon;
mod elements;
mod energies;
mod formula;
mod frames;
mod graph;
mod groups;
mod json;
mod mol;
mod runs;
mod sensitivity;
mod sha1;
mod stats;
mod tables;

use analysis::Options;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

const USAGE: &str = "\
BREAKDOWN in Rattle. Commands, with the options of the Python program:

analysedemon FOLDER FILE         one .mol trajectory to a _log.txt file
analysedemonfolder FOLDER        every .mol file of a folder, several at once
    -j, --jobs N                 files at the same time (default: one per processor)
    -p, --pattern TEXT           which files (default: *.mol)
    --skip_existing              skip files that have a log
  Both also take:
    -s, --molecule_size N        atoms per step (default: read from the file)
    -e, --elements E             repeated, elements for the formulas (default: read from the file)
    -fd, --formation_distance X  a bond forms at this distance in angstrom (1.63)
    -bd, --break_distance X      a bond breaks at this distance in angstrom (2.5)
    -ml, --min_lifetime N        steps a state must last to be reported (1)

makechartsandstats FOLDER CHART_NAME MOLECULE_NAME
                                 full_log.txt and run_summary.json from the logs of a folder
    -s, --num_carbons N          -e, --elements C,H,O      -f, --func_group NAME
    -lc, --legend_carbons 6,5    -t, --time_per_step_fs X  -j, --jobs N
    --chart_data                 also write chart_data.json, from which the Python scripts make the plots

extractframes FOLDER STATE       geometries of a state as .xyz
    -f, --from_state NAME        the steps around the transition from this state instead
    -b, --before N  -a, --after N  -n, --max_runs N  --largest_fragment  -o, --output_dir DIR

matchstates -d DIR -f 'A; B'     states that are the same in several folders
    -n, --names 'a; b'  --largest_fragment  -t, --top N  -o, --output_dir NAME

makeenergiestable FOLDER         energies of the .out files as csv

bondsensitivity FOLDER           repeats the analysis with several bond distances and shows which results change
    --break_distances 2,2.5,3    break distances to compare (default: 2,2.25,2.5,2.75,3)
    --formation_distances X,Y    formation distances to compare, with each of the break distances
    -fd X  -bd X                 the reference (1.63 and 2.5), always one of the settings
    -s, -ml, -j, -p              as for analysedemonfolder
    -o, --output_dir DIR         where to write (default: FOLDER/bond_sensitivity)

fragmentenergies FOLDER          energy, charge and vibrational temperature of the pieces when a molecule breaks
    --separation X               the pieces are measured when they are this far apart, in angstrom (5)
    --window N                   and for so many steps, or until they change (100)
    -t, --time_per_step_fs X     default: read from the files
    -s, -fd, -bd, -j, -p         as for analysedemonfolder
    -o, --output_dir DIR         where to write (default: FOLDER/fragment_energies)
";

/// Runs `work` for 0 to `count` on several threads, and gives the results in order.
pub fn parallel<T: Send>(count: usize, jobs: usize, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let results = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..jobs.max(1).min(count) {
            scope.spawn(|| {
                loop {
                    let index = next.fetch_add(1, Ordering::Relaxed);
                    if index >= count {
                        return;
                    }
                    let result = work(index);
                    results.lock().unwrap().push((index, result));
                }
            });
        }
    });
    let mut results = results.into_inner().unwrap();
    results.sort_by(|a, b| a.0.cmp(&b.0));
    results.into_iter().map(|item| item.1).collect()
}

struct Arguments {
    plain: Vec<String>,
    named: Vec<(String, String)>,
}

/// Options that have no value.
const FLAGS: [&str; 11] = [
    "skip_existing", "no-skip_existing", "chart_data", "largest_fragment", "whole_state", "draw", "no-draw",
    "coordinates", "no-coordinates", "help", "version",
];

impl Arguments {
    /// `short` has the short options of the command with the names they stand for.
    fn read(given: &[String], short: &[(&str, &str)], long: &[&str]) -> Result<Arguments, String> {
        let mut read = Arguments { plain: Vec::new(), named: Vec::new() };
        let mut at = 0;
        while at < given.len() {
            let text = &given[at];
            at += 1;
            let mut value = None;
            let name;
            if let Some(rest) = text.strip_prefix("--") {
                match rest.split_once('=') {
                    Some((before, after)) => {
                        name = before.to_string();
                        value = Some(after.to_string());
                    }
                    None => name = rest.to_string(),
                }
            } else if text.starts_with('-') && text.len() > 1 {
                match short.iter().find(|item| item.0 == text.as_str()) {
                    Some(item) => name = item.1.to_string(),
                    None => return Err(format!("No such option: {text}")),
                }
            } else {
                read.plain.push(text.clone());
                continue;
            }
            if !long.contains(&name.as_str()) && !short.iter().any(|item| item.1 == name) {
                return Err(format!("No such option: --{name}"));
            }
            if FLAGS.contains(&name.as_str()) {
                read.named.push((name, String::new()));
                continue;
            }
            if value.is_none() && at < given.len() {
                value = Some(given[at].clone());
                at += 1;
            }
            match value {
                Some(value) => read.named.push((name, value)),
                None => return Err(format!("Option --{name} needs a value.")),
            }
        }
        Ok(read)
    }

    fn get(&self, name: &str) -> Option<&str> {
        for item in self.named.iter().rev() {
            if item.0 == name {
                return Some(item.1.as_str());
            }
        }
        None
    }

    fn has(&self, name: &str) -> bool {
        self.get(name).is_some()
    }

    fn number<T: std::str::FromStr>(&self, name: &str, default: T) -> Result<T, String> {
        match self.get(name) {
            None => Ok(default),
            Some(text) => match text.trim().parse::<T>() {
                Ok(value) => Ok(value),
                Err(_) => Err(format!("Invalid value for --{name}: {text}")),
            },
        }
    }

    fn distance(&self, name: &str, default: f64) -> Result<f64, String> {
        let value = self.number(name, default)?;
        if value > 0.0 && value < 1000.0 { Ok(value) } else { Err(format!("--{name} must be a positive distance.")) }
    }

    fn plain(&self, names: &[&str]) -> Result<(), String> {
        if self.plain.len() < names.len() {
            return Err(format!("Missing argument {}.", names[self.plain.len()]));
        }
        if self.plain.len() > names.len() {
            return Err(format!("Unexpected argument {}.", self.plain[names.len()]));
        }
        Ok(())
    }
}

fn processors() -> usize {
    match std::thread::available_parallelism() {
        Ok(count) => count.get(),
        Err(_) => 1,
    }
}

/// Whether a name fits a pattern with `*`, `?` and `[abc]`.
fn fits(name: &[u8], pattern: &[u8]) -> bool {
    if pattern.is_empty() {
        return name.is_empty();
    }
    if pattern[0] == b'*' {
        return (0..=name.len()).any(|skip| fits(&name[skip..], &pattern[1..]));
    }
    if name.is_empty() {
        return false;
    }
    if pattern[0] == b'[' {
        let first = if pattern.len() > 1 && pattern[1] == b'!' { 2 } else { 1 };
        let mut end = first + 1;
        while end < pattern.len() && pattern[end] != b']' {
            end += 1;
        }
        if end < pattern.len() {
            let mut inside = false;
            let mut at = first;
            while at < end {
                if at + 2 < end && pattern[at + 1] == b'-' {
                    inside = inside || (pattern[at] <= name[0] && name[0] <= pattern[at + 2]);
                    at += 3;
                } else {
                    inside = inside || pattern[at] == name[0];
                    at += 1;
                }
            }
            return inside == (first == 1) && fits(&name[1..], &pattern[end + 1..]);
        }
    }
    (pattern[0] == b'?' || pattern[0] == name[0]) && fits(&name[1..], &pattern[1..])
}

const ANALYSIS_SHORT: [(&str, &str); 7] = [
    ("-s", "molecule_size"),
    ("-e", "elements"),
    ("-fd", "formation_distance"),
    ("-bd", "break_distance"),
    ("-ml", "min_lifetime"),
    ("-j", "jobs"),
    ("-p", "pattern"),
];

fn analysis_options(arguments: &Arguments) -> Result<Options, String> {
    let mut options = Options::new();
    if arguments.has("molecule_size") {
        options.molecule_size = Some(arguments.number("molecule_size", 0)?);
    }
    for (name, value) in &arguments.named {
        if name == "elements" {
            options.elements.push(value.clone());
        }
    }
    options.formation = arguments.distance("formation_distance", options.formation)?;
    options.breaking = arguments.distance("break_distance", options.breaking)?;
    options.min_lifetime = arguments.number("min_lifetime", options.min_lifetime)?;
    Ok(options)
}

fn analyse_file(folder: &str, name: &str, options: &Options) -> Result<(), String> {
    let log = analysis::run_log(&format!("{folder}/{name}"), name, options)?;
    let path = log_path(folder, name);
    std::fs::write(&path, log).map_err(|error| format!("{path}: {error}"))
}

fn log_path(folder: &str, name: &str) -> String {
    format!("{folder}/{}{}", runs::stem(name), runs::LOG_SUFFIX)
}

fn exists(path: &str) -> bool {
    std::fs::metadata(path).is_ok()
}

fn analyse_one(given: &[String]) -> Result<(), String> {
    let arguments = Arguments::read(given, &ANALYSIS_SHORT, &[])?;
    arguments.plain(&["FOLDER", "FILE_NAME"])?;
    let (folder, name) = (&arguments.plain[0], &arguments.plain[1]);
    let path = format!("{folder}/{name}");
    if !exists(&path) || !name.ends_with(".mol") || name.contains("keep") {
        println!("invalid file: {path} (expected an existing .mol file)");
        return Ok(());
    }
    analyse_file(folder, name, &analysis_options(&arguments)?)
}

fn trajectories(folder: &str, pattern: &str) -> Result<Vec<String>, String> {
    let names = runs::list_files(folder)?;
    Ok(names
        .into_iter()
        .filter(|name| fits(name.as_bytes(), pattern.as_bytes()) && !name.contains("keep"))
        .collect())
}

fn analyse_folder(given: &[String]) -> Result<(), String> {
    let arguments = Arguments::read(given, &ANALYSIS_SHORT, &["skip_existing", "no-skip_existing"])?;
    arguments.plain(&["FOLDER"])?;
    let folder = &arguments.plain[0];
    let pattern = arguments.get("pattern").unwrap_or("*.mol");
    let options = analysis_options(&arguments)?;
    let jobs = arguments.number("jobs", processors())?;
    let mut names = trajectories(folder, pattern)?;
    if arguments.has("skip_existing") {
        names.retain(|name| !exists(&log_path(folder, name)));
    }
    if names.is_empty() {
        println!("No files matching {pattern} to analyse in {folder}.");
        return Ok(());
    }
    let done = AtomicUsize::new(0);
    let results = parallel(names.len(), jobs, |i| {
        let result = if names[i].ends_with(".mol") {
            analyse_file(folder, &names[i], &options)
        } else {
            Err("not a .mol file".to_string())
        };
        let number = done.fetch_add(1, Ordering::Relaxed) + 1;
        match &result {
            Ok(()) => println!("[{number}/{}] {}", names.len(), names[i]),
            Err(error) => println!("[{number}/{}] {} FAILED: {error}", names.len(), names[i]),
        }
        result.is_ok()
    });
    let mut failed = Vec::new();
    for i in 0..names.len() {
        if !results[i] {
            failed.push(names[i].clone());
        }
    }
    if failed.is_empty() { Ok(()) } else { Err(format!("{} files failed: {}", failed.len(), failed.join(", "))) }
}

fn statistics(given: &[String]) -> Result<(), String> {
    let short = [
        ("-s", "num_carbons"),
        ("-e", "elements"),
        ("-f", "func_group"),
        ("-lc", "legend_carbons"),
        ("-t", "time_per_step_fs"),
        ("-j", "jobs"),
    ];
    let long = ["draw", "no-draw", "coordinates", "no-coordinates", "chart_data"];
    let arguments = Arguments::read(given, &short, &long)?;
    arguments.plain(&["FOLDER", "CHART_NAME", "MOLECULE_NAME"])?;
    let mut legend = None;
    if let Some(text) = arguments.get("legend_carbons") {
        let mut carbons = Vec::new();
        for part in text.split(',') {
            match part.trim().parse::<i64>() {
                Ok(count) => carbons.push(count),
                Err(_) => return Err("--legend_carbons must be a comma-separated list of integers.".to_string()),
            }
        }
        legend = Some(carbons);
    }
    let num_carbons = if arguments.has("num_carbons") { Some(arguments.number("num_carbons", 0)?) } else { None };
    stats::make_statistics(&stats::StatsOptions {
        folder: arguments.plain[0].clone(),
        chart_name: arguments.plain[1].clone(),
        molecule_name: arguments.plain[2].clone(),
        num_carbons,
        elements: arguments.get("elements").map(|text| text.split(',').map(|e| e.to_string()).collect()),
        group: arguments.get("func_group").map(|text| text.to_string()),
        legend_carbons: legend,
        time_per_step_fs: arguments.number("time_per_step_fs", 5.0)?,
        draw: arguments.has("draw"),
        coordinates: arguments.has("coordinates"),
        jobs: arguments.number("jobs", processors())?,
        chart_data: arguments.has("chart_data"),
    })
}

fn extract(given: &[String]) -> Result<(), String> {
    let short =
        [("-f", "from_state"), ("-b", "before"), ("-a", "after"), ("-n", "max_runs"), ("-o", "output_dir")];
    let arguments = Arguments::read(given, &short, &["largest_fragment"])?;
    arguments.plain(&["FOLDER", "STATE"])?;
    let folder = &arguments.plain[0];
    let state = &arguments.plain[1];
    let from_state = arguments.get("from_state").map(|text| text.to_string());
    let paths = frames::extract_frames(&frames::FrameOptions {
        folder: folder.clone(),
        state: state.clone(),
        from_state: from_state.clone(),
        before: arguments.number("before", 20)?,
        after: arguments.number("after", 20)?,
        max_runs: arguments.number("max_runs", 5)?,
        largest_fragment: arguments.has("largest_fragment"),
        output: arguments.get("output_dir").map_or_else(|| format!("{folder}/frames"), |text| text.to_string()),
    })?;
    if paths.is_empty() {
        let what = match from_state {
            Some(from) => format!("a {from} -> {state} transition"),
            None => state.clone(),
        };
        return Err(format!("No run with {what} and its .mol file found in {folder}."));
    }
    for path in paths {
        println!("Wrote {path}");
    }
    Ok(())
}

fn match_states(given: &[String]) -> Result<(), String> {
    let short = [("-d", "directory"), ("-f", "folders"), ("-n", "names"), ("-t", "top"), ("-o", "output_dir")];
    let arguments = Arguments::read(given, &short, &["largest_fragment", "whole_state"])?;
    arguments.plain(&[])?;
    let Some(directory) = arguments.get("directory") else {
        return Err("Missing option --directory.".to_string());
    };
    let Some(folders) = arguments.get("folders") else {
        return Err("Missing option --folders.".to_string());
    };
    let split = |text: &str| text.split(';').map(|part| part.trim().to_string()).collect::<Vec<String>>();
    let folders = split(folders);
    let labels = match arguments.get("names") {
        Some(names) => split(names),
        None => folders.clone(),
    };
    if labels.len() != folders.len() {
        return Err(format!("{} folders but {} names.", folders.len(), labels.len()));
    }
    let paths: Vec<String> = folders.iter().map(|folder| format!("{directory}/{folder}")).collect();
    let output = format!("{directory}/{}", arguments.get("output_dir").unwrap_or("comparisons"));
    tables::match_states(&paths, &labels, arguments.has("largest_fragment"), arguments.number("top", 30)?, &output)
}

/// The files of a command that reads all trajectories of a folder.
fn wanted_trajectories(arguments: &Arguments) -> Result<Vec<String>, String> {
    arguments.plain(&["FOLDER"])?;
    let folder = &arguments.plain[0];
    let pattern = arguments.get("pattern").unwrap_or("*.mol");
    let names = trajectories(folder, pattern)?;
    if names.is_empty() { Err(format!("No files matching {pattern} in {folder}.")) } else { Ok(names) }
}

fn distances(arguments: &Arguments, name: &str) -> Result<Option<Vec<f64>>, String> {
    let Some(text) = arguments.get(name) else { return Ok(None) };
    let mut values = Vec::new();
    for part in text.split(',') {
        match part.trim().parse::<f64>() {
            Ok(value) if value > 0.0 && value < 1000.0 => values.push(value),
            _ => return Err(format!("--{name} must be a comma-separated list of positive distances.")),
        }
    }
    Ok(Some(values))
}

fn bond_sensitivity(given: &[String]) -> Result<(), String> {
    let short = [
        ("-s", "molecule_size"),
        ("-fd", "formation_distance"),
        ("-bd", "break_distance"),
        ("-ml", "min_lifetime"),
        ("-j", "jobs"),
        ("-p", "pattern"),
        ("-o", "output_dir"),
    ];
    let arguments = Arguments::read(given, &short, &["break_distances", "formation_distances"])?;
    let names = wanted_trajectories(&arguments)?;
    let folder = &arguments.plain[0];
    let standard = vec![2.0, 2.25, 2.5, 2.75, 3.0];
    sensitivity::bond_sensitivity(&sensitivity::SensitivityOptions {
        folder: folder.clone(),
        names,
        reference: analysis_options(&arguments)?,
        formations: distances(&arguments, "formation_distances")?.unwrap_or_default(),
        breakings: distances(&arguments, "break_distances")?.unwrap_or(standard),
        jobs: arguments.number("jobs", processors())?,
        output: arguments.get("output_dir").map_or_else(|| format!("{folder}/bond_sensitivity"), |text| text.to_string()),
    })
}

fn fragment_energies(given: &[String]) -> Result<(), String> {
    let short = [
        ("-s", "molecule_size"),
        ("-fd", "formation_distance"),
        ("-bd", "break_distance"),
        ("-j", "jobs"),
        ("-p", "pattern"),
        ("-t", "time_per_step_fs"),
        ("-o", "output_dir"),
    ];
    let arguments = Arguments::read(given, &short, &["separation", "window"])?;
    let names = wanted_trajectories(&arguments)?;
    let folder = &arguments.plain[0];
    let analysis = analysis_options(&arguments)?;
    let separation = arguments.distance("separation", 5.0)?;
    if separation <= analysis.breaking || separation <= analysis.formation {
        return Err("--separation must be larger than the distances at which bonds form and break.".to_string());
    }
    let window = arguments.number("window", 100)?;
    if window == 0 {
        return Err("--window must be at least 1.".to_string());
    }
    let time_per_step_fs =
        if arguments.has("time_per_step_fs") { Some(arguments.distance("time_per_step_fs", 5.0)?) } else { None };
    energies::fragment_energies(&energies::EnergyOptions {
        folder: folder.clone(),
        names,
        analysis,
        separation,
        window,
        time_per_step_fs,
        jobs: arguments.number("jobs", processors())?,
        output: arguments.get("output_dir").map_or_else(|| format!("{folder}/fragment_energies"), |text| text.to_string()),
    })
}

fn main() {
    let given: Vec<String> = std::env::args().skip(1).collect();
    let command = if given.is_empty() { "help" } else { given[0].as_str() };
    let rest = if given.is_empty() { &given[..] } else { &given[1..] };
    let result = match command {
        "analysedemon" => analyse_one(rest),
        "analysedemonfolder" => analyse_folder(rest),
        "makechartsandstats" => statistics(rest),
        "extractframes" => extract(rest),
        "bondsensitivity" => bond_sensitivity(rest),
        "fragmentenergies" => fragment_energies(rest),
        "matchstates" => match_states(rest),
        "makeenergiestable" => match rest.len() {
            1 => tables::energies_table(&rest[0]),
            _ => Err("makeenergiestable needs one FOLDER.".to_string()),
        },
        "version" | "--version" => {
            println!("breakdown {}", analysis::VERSION);
            Ok(())
        }
        "help" | "--help" | "-h" => {
            print!("{USAGE}");
            Ok(())
        }
        _ => Err(format!("No such command: {command}. Run it without arguments for the commands.")),
    };
    if let Err(error) = result {
        eprintln!("Error: {error}");
        std::process::exit(1);
    }
}
