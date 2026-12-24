//! Counts rings and functional groups of a state, for the line that follows every event in a log.

use crate::graph::Graph;

const H: u8 = 1;
const C: u8 = 6;
const O: u8 = 8;
const S: u8 = 16;

impl Graph {
    fn neighbours(&self, atom: usize, element: u8) -> Vec<usize> {
        let mut found = Vec::new();
        for &(other, _) in &self.links[atom] {
            if self.atoms[other] == element {
                found.push(other);
            }
        }
        found
    }

    fn bonded(&self, a: usize, b: usize) -> bool {
        self.links[a].iter().any(|&(other, _)| other == b)
    }

    fn count(&self, element: u8, matches: impl Fn(usize) -> usize) -> usize {
        let mut count = 0;
        for atom in 0..self.atoms.len() {
            if self.atoms[atom] == element {
                count += matches(atom);
            }
        }
        count
    }

    /// Hydroxyl or thiol: one H and one C, unless the carbon also has a terminal atom of the element.
    fn hydroxyl_groups(&self, element: u8) -> usize {
        self.count(element, |atom| {
            let carbons = self.neighbours(atom, C);
            if self.degree(atom) != 2 || carbons.len() != 1 || self.neighbours(atom, H).len() != 1 {
                return 0;
            }
            let acid = self.neighbours(carbons[0], element).iter().any(|&o| o != atom && self.degree(o) == 1);
            !acid as usize
        })
    }

    fn methylene_groups(&self) -> usize {
        self.count(C, |atom| (self.neighbours(atom, H).len() == 2) as usize)
    }

    fn tertiary_carbons(&self) -> usize {
        self.count(C, |atom| (self.neighbours(atom, C).len() >= 3 && !self.neighbours(atom, H).is_empty()) as usize)
    }

    /// Whether a carbon has exactly one neighbour of the element, and that one has no other bond.
    fn has_terminal(&self, carbon: usize, element: u8) -> bool {
        let found = self.neighbours(carbon, element);
        found.len() == 1 && self.degree(found[0]) == 1
    }

    fn ketones(&self, element: u8) -> usize {
        self.count(C, |atom| (self.neighbours(atom, C).len() == 2 && self.has_terminal(atom, element)) as usize)
    }

    fn aldehydes(&self, element: u8) -> usize {
        self.count(C, |atom| {
            let one_each = self.neighbours(atom, C).len() == 1 && self.neighbours(atom, H).len() == 1;
            (one_each && self.has_terminal(atom, element)) as usize
        })
    }

    /// Every C=C=O with a terminal oxygen. Bond orders are unknown, so the first carbon may have at most 3
    /// neighbours: with 4 it can't have a double bond, and the group is an acyl radical.
    fn ketenes(&self) -> usize {
        self.count(C, |atom| {
            let carbons = self.neighbours(atom, C);
            let middle = self.degree(atom) == 2 && carbons.len() == 1 && self.has_terminal(atom, O);
            (middle && self.degree(carbons[0]) <= 3) as usize
        })
    }

    /// Ethers, or with `ring` epoxides, whose two carbons are bonded.
    fn ethers(&self, element: u8, ring: bool) -> usize {
        self.count(element, |atom| {
            let carbons = self.neighbours(atom, C);
            let two = carbons.len() == 2 && self.degree(atom) == 2;
            (two && self.bonded(carbons[0], carbons[1]) == ring) as usize
        })
    }

    fn carboxyls(&self) -> usize {
        self.count(C, |atom| {
            let oxygens = self.neighbours(atom, O);
            if self.neighbours(atom, C).len() != 1 || oxygens.len() != 2 {
                return 0;
            }
            let terminal = oxygens.iter().any(|&o| self.degree(o) == 1);
            let acidic = oxygens.iter().any(|&o| !self.neighbours(o, H).is_empty());
            (terminal && acidic) as usize
        })
    }

    fn disulfides(&self) -> usize {
        self.bonds.iter().filter(|bond| self.atoms[bond.a] == S && self.atoms[bond.b] == S).count()
    }
}

/// The analysis line of a state, without a line break.
pub fn analyse_isomer(graph: &Graph) -> String {
    let mut text = String::new();
    for (length, count) in graph.ring_sizes() {
        text.push_str(&format!("Number of {length}-carbon rings: {count}. "));
    }
    let groups = [
        ("Hydroxyl group", graph.hydroxyl_groups(O)),
        ("Methylene group", graph.methylene_groups()),
        ("Tertiary carbon", graph.tertiary_carbons()),
        ("Ketone", graph.ketones(O)),
        ("Ketene", graph.ketenes()),
        ("Ether", graph.ethers(O, false)),
        ("Aldehyde", graph.aldehydes(O)),
        ("Carboxyl", graph.carboxyls()),
        ("Epoxide", graph.ethers(O, true)),
        ("Thiol group", graph.hydroxyl_groups(S)),
        ("Thioketone", graph.ketones(S)),
        ("Thioaldehyde", graph.aldehydes(S)),
        ("Thioether", graph.ethers(S, false)),
        ("Thiirane", graph.ethers(S, true)),
        ("Disulfide", graph.disulfides()),
    ];
    for (label, count) in groups {
        if count > 0 {
            text.push_str(&format!("{label} count: {count}. "));
        }
    }
    text
}
