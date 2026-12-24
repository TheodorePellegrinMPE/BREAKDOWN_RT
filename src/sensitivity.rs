//! How much the results depend on the distances at which bonds form and break.

use crate::analysis::{Options, States, event_between, final_molecules};
use crate::mol::{Sink, read_trajectory};
use crate::tables::{print_table, write_table};
use std::collections::HashMap;

pub struct SensitivityOptions {
    pub folder: String,
    /// Names of the .mol files.
    pub names: Vec<String>,
    /// The options that the others are compared with.
    pub reference: Options,
    pub formations: Vec<f64>,
    pub breakings: Vec<f64>,
    pub jobs: usize,
    pub output: String,
}

/// Hands every step to the bond finders of all settings, so the file is read once.
struct Several {
    states: Vec<States>,
}

impl Sink for Several {
    fn frame(&mut self, atoms: &[u8], step: usize, xyz: &[f64]) {
        for states in self.states.iter_mut() {
            states.frame(atoms, step, xyz);
        }
    }
}

/// One run with one setting.
struct Outcome {
    isomerizations: usize,
    fragmentations: usize,
    recombinations: usize,
    first_isomerization: Option<usize>,
    first_fragmentation: Option<usize>,
    /// SMILES strings of the states that were seen, and the one at the end.
    states: Vec<String>,
    end: String,
    /// Formulas at the end, sorted.
    molecules: Vec<String>,
    /// Part of the steps with the same state as in the reference.
    same: f64,
}

fn outcome(steps: &[u32], smiles: &[String]) -> Result<Outcome, String> {
    let pieces: Vec<usize> = smiles.iter().map(|text| text.split('.').count()).collect();
    let mut seen = vec![false; smiles.len()];
    let end = smiles[steps[steps.len() - 1] as usize].clone();
    let mut molecules = final_molecules(&end, None)?;
    molecules.sort();
    let mut found = Outcome {
        isomerizations: 0,
        fragmentations: 0,
        recombinations: 0,
        first_isomerization: None,
        first_fragmentation: None,
        states: Vec::new(),
        end,
        molecules,
        same: 1.0,
    };
    for step in 0..steps.len() {
        let state = steps[step] as usize;
        if !seen[state] {
            seen[state] = true;
            found.states.push(smiles[state].clone());
        }
        if step == 0 || steps[step] == steps[step - 1] {
            continue;
        }
        match event_between(pieces[steps[step - 1] as usize], pieces[state]) {
            "Isomerization" => {
                found.isomerizations += 1;
                found.first_isomerization = found.first_isomerization.or(Some(step));
            }
            "Fragmentation" => {
                found.fragmentations += 1;
                found.first_fragmentation = found.first_fragmentation.or(Some(step));
            }
            _ => found.recombinations += 1,
        }
    }
    Ok(found)
}

/// Part of the steps in which two analyses of a run have the same state. One can stop earlier than the other.
fn agreement(a: (&[u32], &[String]), b: (&[u32], &[String])) -> f64 {
    let places: HashMap<&str, usize> = b.1.iter().enumerate().map(|(i, text)| (text.as_str(), i)).collect();
    let partner: Vec<usize> =
        a.1.iter().map(|text| places.get(text.as_str()).copied().unwrap_or(usize::MAX)).collect();
    let mut same = 0;
    for step in 0..a.0.len().min(b.0.len()) {
        if partner[a.0[step] as usize] == b.0[step] as usize {
            same += 1;
        }
    }
    same as f64 / a.0.len().max(b.0.len()) as f64
}

fn analyse(path: &str, settings: &[Options], reference: usize) -> Result<Vec<Outcome>, String> {
    let mut several = Several { states: settings.iter().map(States::new).collect() };
    read_trajectory(path, settings[0].molecule_size, &mut several)?;
    let steps: Vec<Vec<u32>> = several.states.iter_mut().map(|states| states.take_steps()).collect();
    let mut outcomes = Vec::new();
    for i in 0..settings.len() {
        let smiles = &several.states[i].smiles;
        let mut found = outcome(&steps[i], smiles)?;
        found.same = agreement((&steps[i], smiles), (&steps[reference], &several.states[reference].smiles));
        outcomes.push(found);
    }
    Ok(outcomes)
}

fn percent(part: f64) -> String {
    format!("{:.2}", 100.0 * part)
}

fn step_text(step: Option<usize>) -> String {
    step.map_or_else(String::new, |step| step.to_string())
}

fn yes_or_no(value: bool) -> String {
    (if value { "yes" } else { "no" }).to_string()
}

fn row(cells: &[&str]) -> Vec<String> {
    cells.iter().map(|text| text.to_string()).collect()
}

/// Analyses every run with every setting, prints what changes and writes three csv tables. The logs of the folder stay
/// as they are.
pub fn bond_sensitivity(options: &SensitivityOptions) -> Result<(), String> {
    let mut formations = options.formations.clone();
    let mut breakings = options.breakings.clone();
    formations.push(options.reference.formation);
    breakings.push(options.reference.breaking);
    for list in [&mut formations, &mut breakings] {
        list.sort_by(|a, b| a.total_cmp(b));
        list.dedup();
    }
    let mut settings = Vec::new();
    let mut reference = 0;
    for &formation in &formations {
        for &breaking in &breakings {
            if formation == options.reference.formation && breaking == options.reference.breaking {
                reference = settings.len();
            }
            let mut setting = options.reference.clone();
            setting.formation = formation;
            setting.breaking = breaking;
            settings.push(setting);
        }
    }
    let labels: Vec<String> = settings
        .iter()
        .map(|s| if formations.len() > 1 { format!("{}/{}", s.formation, s.breaking) } else { s.breaking.to_string() })
        .collect();

    let results = crate::parallel(options.names.len(), options.jobs, |i| {
        analyse(&format!("{}/{}", options.folder, options.names[i]), &settings, reference)
    });
    let mut names = Vec::new();
    let mut runs = Vec::new();
    let mut failed = Vec::new();
    for (name, result) in options.names.iter().zip(results) {
        match result {
            Ok(outcomes) => {
                names.push(name.clone());
                runs.push(outcomes);
            }
            Err(error) => {
                eprintln!("{name} FAILED: {error}");
                failed.push(name.clone());
            }
        }
    }
    if runs.is_empty() {
        return Err("No file could be analysed.".to_string());
    }

    let mut summary = vec![row(&[
        "formation_distance", "break_distance", "reference", "runs", "runs_with_isomerization",
        "runs_with_fragmentation", "runs_ending_fragmented", "isomerizations", "fragmentations", "recombinations",
        "distinct_states", "steps_as_reference_percent", "runs_with_other_final_molecules",
        "runs_with_other_final_structure",
    ])];
    let mut printed = vec![row(&[
        if formations.len() > 1 { "form/break" } else { "break" }, "runs iso.", "runs frag.", "end frag.",
        "events", "states", "same steps", "other end",
    ])];
    let mut details = vec![row(&[
        "run", "formation_distance", "break_distance", "isomerizations", "fragmentations", "recombinations",
        "first_isomerization_step", "first_fragmentation_step", "distinct_states", "steps_as_reference_percent",
        "final_molecules", "final_molecules_as_reference", "final_structure_as_reference", "final_smiles",
    ])];
    for i in 0..settings.len() {
        let count = |test: &dyn Fn(&Outcome) -> bool| runs.iter().filter(|run| test(&run[i])).count();
        let sum = |value: &dyn Fn(&Outcome) -> usize| runs.iter().map(|run| value(&run[i])).sum::<usize>();
        let mut states: Vec<&String> = runs.iter().flat_map(|run| run[i].states.iter()).collect();
        states.sort();
        states.dedup();
        let isomerized = count(&|o| o.isomerizations > 0);
        let fragmented = count(&|o| o.fragmentations > 0);
        let ending = count(&|o| o.molecules.len() > 1);
        let (iso, frag, rec) =
            (sum(&|o| o.isomerizations), sum(&|o| o.fragmentations), sum(&|o| o.recombinations));
        let same = percent(runs.iter().map(|run| run[i].same).sum::<f64>() / runs.len() as f64);
        let other_end = runs.iter().filter(|run| run[i].molecules != run[reference].molecules).count();
        let other_structure = runs.iter().filter(|run| run[i].end != run[reference].end).count();
        summary.push(vec![
            settings[i].formation.to_string(),
            settings[i].breaking.to_string(),
            yes_or_no(i == reference),
            runs.len().to_string(),
            isomerized.to_string(),
            fragmented.to_string(),
            ending.to_string(),
            iso.to_string(),
            frag.to_string(),
            rec.to_string(),
            states.len().to_string(),
            same.clone(),
            other_end.to_string(),
            other_structure.to_string(),
        ]);
        printed.push(vec![
            format!("{}{}", labels[i], if i == reference { " *" } else { "" }),
            isomerized.to_string(),
            fragmented.to_string(),
            ending.to_string(),
            (iso + frag + rec).to_string(),
            states.len().to_string(),
            format!("{same}%"),
            other_end.to_string(),
        ]);
    }
    for (name, run) in names.iter().zip(&runs) {
        for i in 0..settings.len() {
            let found = &run[i];
            details.push(vec![
                name.clone(),
                settings[i].formation.to_string(),
                settings[i].breaking.to_string(),
                found.isomerizations.to_string(),
                found.fragmentations.to_string(),
                found.recombinations.to_string(),
                step_text(found.first_isomerization),
                step_text(found.first_fragmentation),
                found.states.len().to_string(),
                percent(found.same),
                found.molecules.join(" + "),
                yes_or_no(found.molecules == run[reference].molecules),
                yes_or_no(found.end == run[reference].end),
                found.end.clone(),
            ]);
        }
    }

    // In how many runs each final molecule is there, a run with two of them counts once
    let mut formulas: Vec<(String, Vec<usize>)> = Vec::new();
    for run in &runs {
        for i in 0..settings.len() {
            let mut own = run[i].molecules.clone();
            own.dedup();
            for formula in own {
                let place = match formulas.iter().position(|item| item.0 == formula) {
                    Some(place) => place,
                    None => {
                        formulas.push((formula, vec![0; settings.len()]));
                        formulas.len() - 1
                    }
                };
                formulas[place].1[i] += 1;
            }
        }
    }
    formulas.sort_by(|a, b| b.1[reference].cmp(&a.1[reference]).then(a.0.cmp(&b.0)));
    let mut fragments = vec![row(&["final_molecule"])];
    fragments[0].extend(labels.iter().cloned());
    for (formula, counts) in &formulas {
        let mut line = vec![formula.clone()];
        line.extend(counts.iter().map(|count| count.to_string()));
        fragments.push(line);
    }

    println!("{} runs, {} settings. * is the reference, distances are in angstrom.\n", runs.len(), settings.len());
    print_table(&printed);
    println!(
        "\nruns iso., runs frag.: runs with an isomerization, with a fragmentation. end frag.: runs that end in more \
         than one piece.\nevents, states: events and distinct structures in all runs. same steps: steps with the same \
         structure as in the reference.\nother end: runs with other final molecules than in the reference.\n"
    );
    let changing: Vec<Vec<String>> = formulas
        .iter()
        .zip(&fragments[1..])
        .filter(|(item, _)| item.1.iter().any(|count| *count != item.1[0]))
        .map(|(_, line)| line.clone())
        .collect();
    if changing.is_empty() {
        println!("Every final molecule is found in the same number of runs with all settings.\n");
    } else {
        println!("Final molecules whose number of runs depends on the setting:\n");
        let mut table = vec![fragments[0].clone()];
        table.extend(changing);
        print_table(&table);
        println!();
    }
    let unsure: Vec<String> = names
        .iter()
        .zip(&runs)
        .filter(|(_, run)| run.iter().any(|found| found.molecules != run[reference].molecules))
        .map(|(name, _)| name.clone())
        .collect();
    println!("{} of {} runs end with the same molecules with all settings.", runs.len() - unsure.len(), runs.len());
    if !unsure.is_empty() {
        println!("The others are: {}", unsure.join(", "));
    }

    let output = &options.output;
    std::fs::create_dir_all(output).map_err(|error| format!("{output}: {error}"))?;
    write_table(&format!("{output}/summary.csv"), &summary)?;
    write_table(&format!("{output}/final_molecules.csv"), &fragments)?;
    write_table(&format!("{output}/runs.csv"), &details)?;
    if failed.is_empty() { Ok(()) } else { Err(format!("{} files failed: {}", failed.len(), failed.join(", "))) }
}
