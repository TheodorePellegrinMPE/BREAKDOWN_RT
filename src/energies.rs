//! Where the kinetic energy goes when a molecule breaks: into the fragments flying apart, rotating and vibrating.
//!
//! Atoms closer than the separation distance are in contact, and atoms joined by contacts are a group. A dissociation is
//! a group that comes apart and whose pieces never touch again. Its energies are measured from that step on, since right
//! after a bond breaks the pieces still pull at each other.

use crate::analysis::Options;
use crate::bonds::BondFinder;
use crate::canon::canonical_smiles;
use crate::elements::ELEMENTS;
use crate::formula::fragments;
use crate::graph::Graph;
use crate::mol::{Motion, Sink, read_trajectory};
use crate::tables::{print_table, write_table};

/// One u (A/fs)^2 in eV, one hartree in eV, and the Boltzmann constant in eV/K.
const MASS_VELOCITY_EV: f64 = 103.642697;
const HARTREE_EV: f64 = 27.211386;
const BOLTZMANN_EV: f64 = 8.617333e-5;
/// Largest relative difference between the kinetic energy of the velocities and the one that deMon wrote.
const KINETIC_TOLERANCE: f64 = 0.01;

pub struct EnergyOptions {
    pub folder: String,
    /// Names of the .mol files.
    pub names: Vec<String>,
    pub analysis: Options,
    pub separation: f64,
    /// Number of steps to average over.
    pub window: usize,
    /// Read from the files if not given.
    pub time_per_step_fs: Option<f64>,
    pub jobs: usize,
    pub output: String,
}

#[derive(Clone, Copy, PartialEq, Debug)]
struct Energies {
    charge: f64,
    translation: f64,
    rotation: f64,
    vibration: f64,
}

struct Piece {
    atoms: Vec<usize>,
    smiles: String,
    name: String,
    weight: f64,
    /// Sums over the steps, and averages at the end.
    energies: Energies,
}

struct Dissociation {
    parent: Vec<usize>,
    pieces: Vec<Piece>,
    /// First step without a bond between the pieces, if they ever had one.
    broken: Option<usize>,
    separated: usize,
    steps: usize,
    open: bool,
    returned: bool,
}

struct Tracker {
    options: Options,
    contact_square: f64,
    window: usize,
    finder: Option<BondFinder>,
    bonds: Vec<u32>,
    /// For every pair of atoms the number of steps up to the last one with a bond, 0 without.
    bonded_until: Vec<usize>,
    /// Group of each atom at the last step, as the lowest atom in it.
    groups: Vec<usize>,
    charges: Vec<f64>,
    velocities: Vec<[f64; 3]>,
    found: Vec<Dissociation>,
    header_kinetic: Option<f64>,
    times: [Option<f64>; 2],
    steps: usize,
    error: Option<String>,
}

fn weight(atom: u8) -> f64 {
    ELEMENTS[atom as usize].weight
}

fn root(parent: &[usize], atom: usize) -> usize {
    let mut at = atom;
    while parent[at] != at {
        at = parent[at];
    }
    at
}

fn join(parent: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(parent, a), root(parent, b));
    if a < b {
        parent[b] = a;
    } else {
        parent[a] = b;
    }
}

/// The group of each atom, as the lowest atom in it.
fn contact_groups(xyz: &[f64], limit_square: f64) -> Vec<usize> {
    let count = xyz.len() / 3;
    let mut parent: Vec<usize> = (0..count).collect();
    for a in 0..count {
        for b in a + 1..count {
            let (dx, dy, dz) =
                (xyz[3 * a] - xyz[3 * b], xyz[3 * a + 1] - xyz[3 * b + 1], xyz[3 * a + 2] - xyz[3 * b + 2]);
            if dx * dx + dy * dy + dz * dz < limit_square {
                join(&mut parent, a, b);
            }
        }
    }
    (0..count).map(|atom| root(&parent, atom)).collect()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Eigenvalues of a symmetric matrix and their directions, with Jacobi's rotations.
fn principal_axes(mut m: [[f64; 3]; 3]) -> [(f64, [f64; 3]); 3] {
    let mut axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..30 {
        let off = m[0][1] * m[0][1] + m[0][2] * m[0][2] + m[1][2] * m[1][2];
        let size = m[0][0] + m[1][1] + m[2][2];
        if off <= 1e-30 * size * size {
            break;
        }
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            if m[p][q] == 0.0 {
                continue;
            }
            let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
            let size = if theta < 0.0 { -theta } else { theta };
            let t = (if theta < 0.0 { -1.0 } else { 1.0 }) / (size + (theta * theta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for k in 0..3 {
                let (a, b) = (m[k][p], m[k][q]);
                m[k][p] = c * a - s * b;
                m[k][q] = s * a + c * b;
            }
            for k in 0..3 {
                let (a, b) = (m[p][k], m[q][k]);
                m[p][k] = c * a - s * b;
                m[q][k] = s * a + c * b;
            }
            for k in 0..3 {
                let (a, b) = (axes[k][p], axes[k][q]);
                axes[k][p] = c * a - s * b;
                axes[k][q] = s * a + c * b;
            }
        }
    }
    let axis = |i: usize| (m[i][i], [axes[0][i], axes[1][i], axes[2][i]]);
    [axis(0), axis(1), axis(2)]
}

impl Tracker {
    fn new(options: &EnergyOptions) -> Tracker {
        Tracker {
            options: options.analysis.clone(),
            contact_square: options.separation * options.separation,
            window: options.window,
            finder: None,
            bonds: Vec::new(),
            bonded_until: Vec::new(),
            groups: Vec::new(),
            charges: Vec::new(),
            velocities: Vec::new(),
            found: Vec::new(),
            header_kinetic: None,
            times: [None, None],
            steps: 0,
            error: None,
        }
    }

    fn check_kinetic_energy(&mut self, atoms: &[u8], step: usize) {
        let Some(written) = self.header_kinetic else { return };
        let mut kinetic = 0.0;
        for atom in 0..atoms.len() {
            kinetic += 0.5 * weight(atoms[atom]) * dot(self.velocities[atom], self.velocities[atom]);
        }
        kinetic *= MASS_VELOCITY_EV;
        let written = written * HARTREE_EV;
        // Rounding of the file matters if there is hardly any energy
        let allowed = KINETIC_TOLERANCE * written + 0.001;
        let fits = kinetic - written <= allowed && written - kinetic <= allowed;
        if !fits && self.error.is_none() {
            self.error = Some(format!(
                "the velocities at step {step} give a kinetic energy of {kinetic:.4} eV, but the file says {written:.4} \
                 eV. They must be in angstrom per fs."
            ));
        }
    }

    fn bonded_pairs(&self) -> Vec<(usize, usize)> {
        let mut pairs = Vec::new();
        if let Some(finder) = &self.finder {
            for &bond in &self.bonds {
                let pair = &finder.pairs[bond as usize];
                pairs.push((pair.first, pair.second));
            }
        }
        pairs
    }

    fn piece(&self, atoms: &[u8], members: Vec<usize>, pairs: &[(usize, usize)]) -> Result<Piece, String> {
        let elements: Vec<u8> = members.iter().map(|&atom| atoms[atom]).collect();
        let place = |atom: usize| members.iter().position(|&member| member == atom);
        let mut bonds = Vec::new();
        for &(a, b) in pairs {
            if let (Some(a), Some(b)) = (place(a), place(b)) {
                bonds.push((a, b));
            }
        }
        let smiles = String::from_utf8_lossy(&canonical_smiles(&Graph::from_bonds(&elements, &bonds))).to_string();
        let mut parts = fragments(&smiles)?;
        parts.sort_by(|a, b| b.nominal_mass().cmp(&a.nominal_mass()));
        let names: Vec<String> = parts.iter().map(|part| part.formula(None)).collect();
        Ok(Piece {
            weight: elements.iter().map(|&atom| weight(atom)).sum(),
            name: names.join("."),
            smiles,
            atoms: members,
            energies: Energies { charge: 0.0, translation: 0.0, rotation: 0.0, vibration: 0.0 },
        })
    }

    /// Finds the groups that came apart since the last step.
    fn find_splits(&mut self, atoms: &[u8], step: usize, groups: &[usize]) -> Result<(), String> {
        let count = atoms.len();
        for old in 0..count {
            let parent: Vec<usize> = (0..count).filter(|&atom| self.groups[atom] == old).collect();
            let mut labels: Vec<usize> = parent.iter().map(|&atom| groups[atom]).collect();
            labels.sort();
            labels.dedup();
            if labels.len() < 2 {
                continue;
            }
            let mut broken = 0;
            if let Some(finder) = &self.finder {
                for (index, pair) in finder.pairs.iter().enumerate() {
                    let inside = self.groups[pair.first] == old && self.groups[pair.second] == old;
                    if inside && groups[pair.first] != groups[pair.second] {
                        broken = broken.max(self.bonded_until[index]);
                    }
                }
            }
            let pairs = self.bonded_pairs();
            let mut pieces = Vec::new();
            for label in labels {
                let members = parent.iter().copied().filter(|&atom| groups[atom] == label).collect();
                pieces.push(self.piece(atoms, members, &pairs)?);
            }
            pieces.sort_by(|a, b| b.weight.total_cmp(&a.weight).then(a.smiles.cmp(&b.smiles)));
            self.found.push(Dissociation {
                parent,
                pieces,
                broken: if broken > 0 { Some(broken) } else { None },
                separated: step,
                steps: 0,
                open: true,
                returned: false,
            });
        }
        Ok(())
    }

    fn velocity(&self, atoms: &[u8], members: &[usize]) -> [f64; 3] {
        let mut sum = [0.0; 3];
        let mut total = 0.0;
        for &atom in members {
            let mass = weight(atoms[atom]);
            total += mass;
            for k in 0..3 {
                sum[k] += mass * self.velocities[atom][k];
            }
        }
        [sum[0] / total, sum[1] / total, sum[2] / total]
    }

    /// The energies of a piece at one step. `parent` is the velocity of the group that it came from.
    fn measure(&self, atoms: &[u8], xyz: &[f64], piece: &Piece, parent: [f64; 3]) -> Energies {
        let own = self.velocity(atoms, &piece.atoms);
        let mut centre = [0.0; 3];
        for &atom in &piece.atoms {
            for k in 0..3 {
                centre[k] += weight(atoms[atom]) * xyz[3 * atom + k] / piece.weight;
            }
        }
        let mut charge = 0.0;
        let mut inside = 0.0;
        let mut momentum = [0.0; 3];
        let mut inertia = [[0.0; 3]; 3];
        for &atom in &piece.atoms {
            let mass = weight(atoms[atom]);
            let (mut r, mut v) = ([0.0; 3], [0.0; 3]);
            for k in 0..3 {
                r[k] = xyz[3 * atom + k] - centre[k];
                v[k] = self.velocities[atom][k] - own[k];
            }
            charge += self.charges[atom];
            inside += 0.5 * mass * dot(v, v);
            let turn = cross(r, v);
            let square = dot(r, r);
            for i in 0..3 {
                momentum[i] += mass * turn[i];
                inertia[i][i] += mass * square;
                for j in 0..3 {
                    inertia[i][j] -= mass * r[i] * r[j];
                }
            }
        }
        let mut rotation = 0.0;
        if piece.atoms.len() > 1 {
            let axes = principal_axes(inertia);
            let total = axes[0].0 + axes[1].0 + axes[2].0;
            for (moment, axis) in axes {
                // A linear molecule does not rotate around its own axis
                if moment > 1e-9 * total {
                    let along = dot(momentum, axis);
                    rotation += 0.5 * along * along / moment;
                }
            }
        }
        let relative = [own[0] - parent[0], own[1] - parent[1], own[2] - parent[2]];
        // The rest is not negative, apart from rounding
        let rest = if inside > rotation { inside - rotation } else { 0.0 };
        Energies {
            charge,
            translation: 0.5 * piece.weight * dot(relative, relative) * MASS_VELOCITY_EV,
            rotation: rotation * MASS_VELOCITY_EV,
            vibration: rest * MASS_VELOCITY_EV,
        }
    }

    fn update(&mut self, atoms: &[u8], xyz: &[f64], groups: &[usize], changed: bool) {
        let mut found = std::mem::take(&mut self.found);
        for event in found.iter_mut() {
            if changed && !event.returned {
                let mut labels = Vec::new();
                for piece in &event.pieces {
                    let mut own: Vec<usize> = piece.atoms.iter().map(|&atom| groups[atom]).collect();
                    own.sort();
                    own.dedup();
                    // A piece that broke or met another one is no longer what is measured
                    let first = own[0];
                    let size = groups.iter().filter(|&&group| group == first).count();
                    event.open = event.open && own.len() == 1 && size == piece.atoms.len();
                    labels.append(&mut own);
                }
                let count = labels.len();
                labels.sort();
                labels.dedup();
                event.returned = labels.len() < count;
            }
            if !event.open || event.returned {
                continue;
            }
            let parent = self.velocity(atoms, &event.parent);
            for i in 0..event.pieces.len() {
                let now = self.measure(atoms, xyz, &event.pieces[i], parent);
                let sum = &mut event.pieces[i].energies;
                sum.charge += now.charge;
                sum.translation += now.translation;
                sum.rotation += now.rotation;
                sum.vibration += now.vibration;
            }
            event.steps += 1;
            event.open = event.steps < self.window;
        }
        self.found = found;
    }
}

impl Sink for Tracker {
    fn wants_motion(&self) -> bool {
        true
    }

    fn motion(&mut self, motion: &Motion) {
        self.charges.clear();
        self.velocities.clear();
        for atom in &motion.atoms {
            self.charges.push(atom[0]);
            self.velocities.push([atom[1], atom[2], atom[3]]);
        }
        self.header_kinetic = motion.header.get(1).copied();
        if self.steps < 2 {
            self.times[self.steps] = motion.header.get(3).copied();
        }
    }

    fn frame(&mut self, atoms: &[u8], step: usize, xyz: &[f64]) {
        self.steps = step + 1;
        self.check_kinetic_energy(atoms, step);
        if self.error.is_some() {
            return;
        }
        let options = &self.options;
        let finder =
            self.finder.get_or_insert_with(|| BondFinder::new(atoms, options.formation, options.breaking));
        finder.step(xyz, &mut self.bonds);
        if step == 0 {
            self.bonded_until = vec![0; finder.pairs.len()];
        }
        for &bond in &self.bonds {
            self.bonded_until[bond as usize] = step + 1;
        }
        let groups = contact_groups(xyz, self.contact_square);
        let changed = step > 0 && groups != self.groups;
        if changed {
            if let Err(error) = self.find_splits(atoms, step, &groups) {
                self.error = Some(error);
                return;
            }
        }
        self.update(atoms, xyz, &groups, changed);
        self.groups = groups;
    }
}

struct RunResult {
    parents: Vec<String>,
    events: Vec<Dissociation>,
    returned: usize,
    /// Whether at the end molecules without a bond between them are still in contact.
    unfinished: bool,
    time_per_step_fs: f64,
}

fn analyse(name: &str, options: &EnergyOptions) -> Result<RunResult, String> {
    let mut tracker = Tracker::new(options);
    let path = format!("{}/{name}", options.folder);
    let atoms = read_trajectory(&path, options.analysis.molecule_size, &mut tracker)?;
    if let Some(error) = tracker.error {
        return Err(error);
    }
    let mut bonded: Vec<usize> = (0..atoms.len()).collect();
    for (a, b) in tracker.bonded_pairs() {
        join(&mut bonded, a, b);
    }
    let distinct = |parent: &[usize]| (0..atoms.len()).filter(|&atom| root(parent, atom) == atom).count();
    let unfinished = distinct(&bonded) > distinct(&tracker.groups);
    let from_file = match tracker.times {
        [Some(first), Some(second)] if second > first => Some(second - first),
        _ => None,
    };
    let mut result = RunResult {
        parents: Vec::new(),
        events: Vec::new(),
        returned: 0,
        unfinished,
        time_per_step_fs: options.time_per_step_fs.or(from_file).unwrap_or(5.0),
    };
    for mut event in tracker.found {
        if event.returned {
            result.returned += 1;
            continue;
        }
        for piece in event.pieces.iter_mut() {
            let steps = event.steps as f64;
            piece.energies.charge /= steps;
            piece.energies.translation /= steps;
            piece.energies.rotation /= steps;
            piece.energies.vibration /= steps;
        }
        let mut counts: Vec<(u8, usize)> = Vec::new();
        for &atom in &event.parent {
            match counts.iter_mut().find(|item| item.0 == atoms[atom]) {
                Some(item) => item.1 += 1,
                None => counts.push((atoms[atom], 1)),
            }
        }
        result.parents.push(crate::formula::Fragment { counts }.formula(None));
        result.events.push(event);
    }
    Ok(result)
}

/// The temperature at which the vibrations have this much kinetic energy, half of kT each. None for a single atom, and
/// for a piece of several molecules, which also move against each other.
fn vibration_temperature(piece: &Piece) -> Option<f64> {
    let atoms = piece.atoms.len();
    if atoms < 2 || piece.smiles.contains('.') {
        return None;
    }
    let vibrations = if atoms == 2 { 1 } else { 3 * atoms - 6 };
    Some(2.0 * piece.energies.vibration / (vibrations as f64 * BOLTZMANN_EV))
}

/// A number for the tables, without a minus sign if it is zero.
fn fixed(value: f64, decimals: usize) -> String {
    let text = format!("{value:.decimals$}");
    match text.strip_prefix('-') {
        Some(rest) if rest.bytes().all(|c| c == b'0' || c == b'.') => rest.to_string(),
        _ => text,
    }
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

/// Sample standard deviation, nothing for a single value.
fn deviation(values: &[f64], decimals: usize) -> String {
    if values.len() < 2 {
        return String::new();
    }
    let middle = mean(values);
    let sum: f64 = values.iter().map(|value| (value - middle) * (value - middle)).sum();
    fixed((sum / (values.len() - 1) as f64).sqrt(), decimals)
}

fn row(cells: &[&str]) -> Vec<String> {
    cells.iter().map(|text| text.to_string()).collect()
}

struct PieceValues {
    name: String,
    charge: Vec<f64>,
    translation: Vec<f64>,
    rotation: Vec<f64>,
    vibration: Vec<f64>,
    temperature: Vec<f64>,
}

struct Channel {
    name: String,
    runs: Vec<usize>,
    release: Vec<f64>,
    pieces: Vec<PieceValues>,
}

/// Measures the dissociations of all runs, prints the averages of each channel and writes csv tables.
pub fn fragment_energies(options: &EnergyOptions) -> Result<(), String> {
    let results =
        crate::parallel(options.names.len(), options.jobs, |i| analyse(&options.names[i], options));
    let mut events = vec![row(&[
        "run", "event", "channel", "bond_broken_step", "separated_step", "separated_ps", "steps_averaged",
        "energy_release_eV",
    ])];
    let mut pieces = vec![row(&[
        "run", "event", "channel", "piece", "smiles", "mass_u", "charge", "translation_eV", "rotation_eV",
        "vibration_kinetic_eV", "vibration_K",
    ])];
    let mut channels: Vec<Channel> = Vec::new();
    let mut failed = Vec::new();
    let (mut returned, mut unfinished, mut read) = (0, 0, 0);
    for (run, result) in results.into_iter().enumerate() {
        let name = &options.names[run];
        let result = match result {
            Ok(result) => result,
            Err(error) => {
                eprintln!("{name} FAILED: {error}");
                failed.push(name.clone());
                continue;
            }
        };
        read += 1;
        returned += result.returned;
        unfinished += result.unfinished as usize;
        for (number, event) in result.events.iter().enumerate() {
            let names: Vec<&str> = event.pieces.iter().map(|piece| piece.name.as_str()).collect();
            let channel = format!("{} -> {}", result.parents[number], names.join(" + "));
            let release: f64 = event.pieces.iter().map(|piece| piece.energies.translation).sum();
            events.push(vec![
                name.clone(),
                (number + 1).to_string(),
                channel.clone(),
                event.broken.map_or_else(String::new, |step| step.to_string()),
                event.separated.to_string(),
                fixed(event.separated as f64 * result.time_per_step_fs / 1000.0, 3),
                event.steps.to_string(),
                fixed(release, 4),
            ]);
            let place = match channels.iter().position(|item| item.name == channel) {
                Some(place) => place,
                None => {
                    let name = channel.clone();
                    channels.push(Channel { name, runs: Vec::new(), release: Vec::new(), pieces: Vec::new() });
                    channels.len() - 1
                }
            };
            let total = &mut channels[place];
            total.release.push(release);
            if !total.runs.contains(&run) {
                total.runs.push(run);
            }
            for piece in &event.pieces {
                let energies = piece.energies;
                let temperature = vibration_temperature(piece);
                pieces.push(vec![
                    name.clone(),
                    (number + 1).to_string(),
                    channel.clone(),
                    piece.name.clone(),
                    piece.smiles.clone(),
                    fixed(piece.weight, 3),
                    fixed(energies.charge, 3),
                    fixed(energies.translation, 4),
                    fixed(energies.rotation, 4),
                    fixed(energies.vibration, 4),
                    temperature.map_or_else(String::new, |value| fixed(value, 0)),
                ]);
                let place = match total.pieces.iter().position(|item| item.name == piece.name) {
                    Some(place) => place,
                    None => {
                        total.pieces.push(PieceValues {
                            name: piece.name.clone(),
                            charge: Vec::new(),
                            translation: Vec::new(),
                            rotation: Vec::new(),
                            vibration: Vec::new(),
                            temperature: Vec::new(),
                        });
                        total.pieces.len() - 1
                    }
                };
                let values = &mut total.pieces[place];
                values.charge.push(energies.charge);
                values.translation.push(energies.translation);
                values.rotation.push(energies.rotation);
                values.vibration.push(energies.vibration);
                if let Some(temperature) = temperature {
                    values.temperature.push(temperature);
                }
            }
        }
    }
    if read == 0 {
        return Err("No file could be analysed.".to_string());
    }
    channels.sort_by(|a, b| b.release.len().cmp(&a.release.len()).then(a.name.cmp(&b.name)));

    let mut averages = vec![row(&[
        "channel", "events", "runs", "mean_release_eV", "sd_release_eV", "min_release_eV", "median_release_eV",
        "max_release_eV",
    ])];
    let mut piece_averages = vec![row(&[
        "channel", "piece", "count", "mean_charge", "mean_translation_eV", "mean_rotation_eV",
        "mean_vibration_kinetic_eV", "mean_vibration_K", "sd_vibration_K",
    ])];
    for channel in channels.iter_mut() {
        channel.release.sort_by(|a, b| a.total_cmp(b));
        let values = &channel.release;
        let count = values.len();
        averages.push(vec![
            channel.name.clone(),
            count.to_string(),
            channel.runs.len().to_string(),
            fixed(mean(values), 4),
            deviation(values, 4),
            fixed(values[0], 4),
            fixed(0.5 * (values[(count - 1) / 2] + values[count / 2]), 4),
            fixed(values[count - 1], 4),
        ]);
        for piece in &channel.pieces {
            let known = !piece.temperature.is_empty();
            piece_averages.push(vec![
                channel.name.clone(),
                piece.name.clone(),
                piece.charge.len().to_string(),
                fixed(mean(&piece.charge), 3),
                fixed(mean(&piece.translation), 4),
                fixed(mean(&piece.rotation), 4),
                fixed(mean(&piece.vibration), 4),
                if known { fixed(mean(&piece.temperature), 0) } else { String::new() },
                deviation(&piece.temperature, 0),
            ]);
        }
    }

    let total: usize = channels.iter().map(|channel| channel.release.len()).sum();
    println!("{read} runs, {total} dissociations.");
    if total > 0 {
        println!("\nEnergy released into the motion of the pieces away from each other:\n");
        print_table(&averages);
        println!("\nAverages of the pieces:\n");
        print_table(&piece_averages);
        println!();
    }
    if returned > 0 {
        println!("Left out: {returned} times pieces came apart and met again.");
    }
    if unfinished > 0 {
        println!(
            "In {unfinished} runs, molecules without a bond between them were still within {} angstrom at the end, \
             these are not measured.",
            options.separation
        );
    }
    let output = &options.output;
    std::fs::create_dir_all(output).map_err(|error| format!("{output}: {error}"))?;
    write_table(&format!("{output}/events.csv"), &events)?;
    write_table(&format!("{output}/pieces.csv"), &pieces)?;
    write_table(&format!("{output}/channels.csv"), &averages)?;
    write_table(&format!("{output}/channel_pieces.csv"), &piece_averages)?;
    if failed.is_empty() { Ok(()) } else { Err(format!("{} files failed: {}", failed.len(), failed.join(", "))) }
}
