//! Which atoms are bonded at every step: formation/break hysteresis, and at most one bond per hydrogen.

use crate::elements::ELEMENTS;

const CARBON_SULFUR_FORMATION_DISTANCE: f64 = 1.9;
const COVALENT_RADIUS_FACTOR: f64 = 1.1;

pub struct Pair {
    pub first: usize,
    pub second: usize,
    /// Largest squared distance at which the pair forms a bond, and at which a bonded pair stays bonded.
    form: f64,
    stay: f64,
}

/// The largest double whose square root is at most `limit`. The square root is monotonic, so comparing a squared
/// distance with this gives exactly what comparing the distance with `limit` gives, without the square root.
fn square_limit(limit: f64) -> f64 {
    let mut square = limit * limit;
    while square.sqrt() <= limit {
        square = f64::from_bits(square.to_bits() + 1);
    }
    while square.sqrt() > limit {
        square = f64::from_bits(square.to_bits() - 1);
    }
    square
}

fn is_standard(atom: u8) -> bool {
    atom == 1 || atom == 6 || atom == 7 || atom == 8
}

fn larger(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

pub struct BondFinder {
    pub atoms: Vec<u8>,
    pub pairs: Vec<Pair>,
    /// Pairs within reach at the last step, before hydrogens were limited to one bond.
    bound: Vec<bool>,
    near: Vec<u32>,
    /// For every hydrogen its partner so far and the squared distance to it.
    partner: Vec<usize>,
    partner_square: Vec<f64>,
}

fn distance_square(xyz: &[f64], a: usize, b: usize) -> f64 {
    let dx = xyz[3 * a] - xyz[3 * b];
    let dy = xyz[3 * a + 1] - xyz[3 * b + 1];
    let dz = xyz[3 * a + 2] - xyz[3 * b + 2];
    dx * dx + dy * dy + dz * dz
}

const NONE: usize = usize::MAX;

impl BondFinder {
    pub fn new(atoms: &[u8], formation: f64, breaking: f64) -> BondFinder {
        let mut pairs = Vec::new();
        for first in 0..atoms.len() {
            for second in first + 1..atoms.len() {
                let (a, b) = (atoms[first], atoms[second]);
                let mut form = formation;
                if !(is_standard(a) && is_standard(b)) {
                    let radii = ELEMENTS[a as usize].radius + ELEMENTS[b as usize].radius;
                    form = larger(form, COVALENT_RADIUS_FACTOR * radii);
                }
                if (a == 6 && b == 16) || (a == 16 && b == 6) {
                    form = larger(form, CARBON_SULFUR_FORMATION_DISTANCE);
                }
                let stay = larger(breaking, form);
                pairs.push(Pair { first, second, form: square_limit(form), stay: square_limit(stay) });
            }
        }
        let count = pairs.len();
        BondFinder {
            atoms: atoms.to_vec(),
            pairs,
            bound: vec![false; count],
            near: Vec::new(),
            partner: vec![NONE; atoms.len()],
            partner_square: vec![0.0; atoms.len()],
        }
    }

    /// Takes the next step's coordinates (x, y, z of each atom in turn) and writes its bonds into `bonds`, as
    /// increasing indices into `pairs`.
    pub fn step(&mut self, xyz: &[f64], bonds: &mut Vec<u32>) {
        bonds.clear();
        self.near.clear();
        let atoms = self.atoms.len();
        let mut index = 0;
        for first in 0..atoms {
            let (x, y, z) = (xyz[3 * first], xyz[3 * first + 1], xyz[3 * first + 2]);
            for second in first + 1..atoms {
                let dx = x - xyz[3 * second];
                let dy = y - xyz[3 * second + 1];
                let dz = z - xyz[3 * second + 2];
                let square = dx * dx + dy * dy + dz * dz;
                let pair = &self.pairs[index];
                // Without branches, since many pairs are near a limit and the processor would guess wrong
                let close = (square <= pair.form) | self.bound[index];
                let bound = close & (square <= pair.stay) & (square > 0.0);
                self.bound[index] = bound;
                if bound {
                    self.near.push(index as u32);
                }
                index += 1;
            }
        }
        self.choose_heavy_partners(xyz);
        self.pair_free_hydrogens(xyz);
        for position in 0..self.near.len() {
            let index = self.near[position];
            let Pair { first, second, .. } = self.pairs[index as usize];
            let first_is_h = self.atoms[first] == 1;
            let second_is_h = self.atoms[second] == 1;
            let keep = if first_is_h && second_is_h {
                self.partner[second] == first
            } else if first_is_h {
                self.partner[first] == second
            } else if second_is_h {
                self.partner[second] == first
            } else {
                true
            };
            if keep {
                bonds.push(index);
            }
        }
    }

    /// Every hydrogen takes its closest heavy atom, the one with the lowest index if two distances are equal.
    fn choose_heavy_partners(&mut self, xyz: &[f64]) {
        for atom in 0..self.atoms.len() {
            self.partner[atom] = NONE;
        }
        for position in 0..self.near.len() {
            let Pair { first, second, .. } = self.pairs[self.near[position] as usize];
            let first_is_h = self.atoms[first] == 1;
            let second_is_h = self.atoms[second] == 1;
            if first_is_h == second_is_h {
                continue;
            }
            let (hydrogen, heavy) = if first_is_h { (first, second) } else { (second, first) };
            let square = distance_square(xyz, first, second);
            let old = self.partner[hydrogen];
            // The heavy atoms of one hydrogen come in increasing order, so a tie keeps the lower one
            if old == NONE || square.sqrt() < self.partner_square[hydrogen].sqrt() {
                self.partner[hydrogen] = heavy;
                self.partner_square[hydrogen] = square;
            }
        }
    }

    /// Hydrogens without a heavy partner pair up closest first, so none has two bonds in any atom order.
    fn pair_free_hydrogens(&mut self, xyz: &[f64]) {
        loop {
            let mut best = NONE;
            let mut best_square = 0.0;
            for position in 0..self.near.len() {
                let index = self.near[position] as usize;
                let Pair { first, second, .. } = self.pairs[index];
                if self.atoms[first] != 1 || self.atoms[second] != 1 {
                    continue;
                }
                if self.partner[first] != NONE || self.partner[second] != NONE {
                    continue;
                }
                let square = distance_square(xyz, first, second);
                if best == NONE || square < best_square {
                    best = index;
                    best_square = square;
                }
            }
            if best == NONE {
                return;
            }
            let Pair { first, second, .. } = self.pairs[best];
            self.partner[first] = second;
            self.partner[second] = first;
        }
    }
}
