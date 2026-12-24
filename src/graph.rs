//! Molecules as graphs: reading the SMILES strings of the logs, connected fragments and rings.

use crate::elements::{ELEMENTS, atomic_number};

#[derive(Clone, Copy)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    pub order: u8,
}

pub struct Graph {
    pub atoms: Vec<u8>,
    /// Whether RDKit may fill up the atom's valence with hydrogens that are not in the simulation.
    pub implicit: Vec<bool>,
    pub bonds: Vec<Bond>,
    /// (neighbour, bond) of every atom, in the order in which the bonds were added.
    pub links: Vec<Vec<(usize, usize)>>,
}

impl Graph {
    pub fn new() -> Graph {
        Graph { atoms: Vec::new(), implicit: Vec::new(), bonds: Vec::new(), links: Vec::new() }
    }

    pub fn add_atom(&mut self, atom: u8, implicit: bool) -> usize {
        self.atoms.push(atom);
        self.implicit.push(implicit);
        self.links.push(Vec::new());
        self.atoms.len() - 1
    }

    pub fn add_bond(&mut self, a: usize, b: usize, order: u8) {
        let index = self.bonds.len();
        self.bonds.push(Bond { a, b, order });
        self.links[a].push((b, index));
        self.links[b].push((a, index));
    }

    pub fn degree(&self, atom: usize) -> usize {
        self.links[atom].len()
    }

    /// The graph that the Python code gives RDKit for one bond pattern. Only a terminal O or S is drawn with a
    /// double bond, since the simulation says nothing about bond orders.
    pub fn from_bonds(atoms: &[u8], bonds: &[(usize, usize)]) -> Graph {
        let mut graph = Graph::new();
        let mut degrees = vec![0; atoms.len()];
        for &(a, b) in bonds {
            degrees[a] += 1;
            degrees[b] += 1;
        }
        for &atom in atoms {
            graph.add_atom(atom, atom != 1);
        }
        for &(a, b) in bonds {
            let (x, y) = (atoms[a], atoms[b]);
            let terminal = |atom: u8, degree: i32| (atom == 8 || atom == 16) && degree == 1;
            let double = x != 1 && y != 1 && (terminal(x, degrees[a]) || terminal(y, degrees[b]));
            graph.add_bond(a, b, if double { 2 } else { 1 });
        }
        graph
    }

    /// The bond graph alone, as `canonicalConnectivity` makes it: single bonds and no added hydrogens.
    pub fn connectivity(&self) -> Graph {
        let mut graph = Graph::new();
        for &atom in &self.atoms {
            graph.add_atom(atom, false);
        }
        for bond in &self.bonds {
            graph.add_bond(bond.a, bond.b, 1);
        }
        graph
    }

    /// The connected fragments, each with its atoms in their old order.
    pub fn fragments(&self) -> Vec<Graph> {
        let count = self.atoms.len();
        let mut fragment_of = vec![usize::MAX; count];
        let mut place = vec![0; count];
        let mut fragments: Vec<Graph> = Vec::new();
        let mut waiting = Vec::new();
        for start in 0..count {
            if fragment_of[start] == usize::MAX {
                let number = fragments.len();
                fragments.push(Graph::new());
                fragment_of[start] = number;
                waiting.push(start);
                while let Some(atom) = waiting.pop() {
                    for &(other, _) in &self.links[atom] {
                        if fragment_of[other] == usize::MAX {
                            fragment_of[other] = number;
                            waiting.push(other);
                        }
                    }
                }
            }
            let fragment = &mut fragments[fragment_of[start]];
            place[start] = fragment.add_atom(self.atoms[start], self.implicit[start]);
        }
        for bond in &self.bonds {
            fragments[fragment_of[bond.a]].add_bond(place[bond.a], place[bond.b], bond.order);
        }
        fragments
    }

    /// Reads a SMILES string of the logs: elements, brackets, branches, ring closures, bond orders and dots. The H
    /// count inside a bracket is skipped, since it is RDKit's and not an atom of the simulation.
    pub fn from_smiles(smiles: &[u8]) -> Option<Graph> {
        let mut graph = Graph::new();
        let mut previous: Option<usize> = None;
        let mut order = 1;
        let mut branches = Vec::new();
        let mut open: Vec<(u32, usize, u8)> = Vec::new();
        // RDKit adds the bonds that close rings after all others
        let mut closures: Vec<(usize, usize, u8)> = Vec::new();
        let mut at = 0;
        while at < smiles.len() {
            let c = smiles[at];
            at += 1;
            let mut found = 0;
            if c == b'[' {
                while at < smiles.len() && smiles[at].is_ascii_digit() {
                    at += 1;
                }
                let start = at;
                at += 1;
                while at < smiles.len() && smiles[at].is_ascii_lowercase() {
                    at += 1;
                }
                if at > smiles.len() {
                    return None;
                }
                found = atomic_number(&smiles[start..at])?;
                while at < smiles.len() && smiles[at] != b']' {
                    at += 1;
                }
                if at >= smiles.len() {
                    return None;
                }
                at += 1;
            } else if c.is_ascii_uppercase() {
                let two = at < smiles.len() && ((c == b'C' && smiles[at] == b'l') || (c == b'B' && smiles[at] == b'r'));
                if two {
                    at += 1;
                }
                found = atomic_number(if two { &smiles[at - 2..at] } else { &smiles[at - 1..at] })?;
            } else if c == b'(' {
                branches.push(previous);
            } else if c == b')' {
                previous = branches.pop()?;
            } else if c == b'.' {
                previous = None;
            } else if c == b'-' {
                order = 1;
            } else if c == b'=' {
                order = 2;
            } else if c == b'#' {
                order = 3;
            } else if c.is_ascii_digit() || c == b'%' {
                let mut number = (c.wrapping_sub(b'0')) as u32;
                if c == b'%' {
                    if at + 1 >= smiles.len() || !smiles[at].is_ascii_digit() || !smiles[at + 1].is_ascii_digit() {
                        return None;
                    }
                    number = (smiles[at] - b'0') as u32 * 10 + (smiles[at + 1] - b'0') as u32;
                    at += 2;
                }
                let atom = previous?;
                let mut which = open.len();
                for i in 0..open.len() {
                    if open[i].0 == number {
                        which = i;
                    }
                }
                if which < open.len() {
                    let (_, other, first_order) = open.remove(which);
                    closures.push((other, atom, if order > first_order { order } else { first_order }));
                } else {
                    open.push((number, atom, order));
                }
                order = 1;
            } else {
                return None;
            }
            if found > 0 {
                let atom = graph.add_atom(found, true);
                if let Some(before) = previous {
                    graph.add_bond(before, atom, order);
                }
                previous = Some(atom);
                order = 1;
            }
        }
        if !open.is_empty() || !branches.is_empty() {
            return None;
        }
        for &(a, b, order) in &closures {
            graph.add_bond(a, b, order);
        }
        Some(graph)
    }

    /// Hydrogens that RDKit would add to an atom to reach its next allowed valence.
    pub fn implicit_hydrogens(&self, atom: usize) -> i32 {
        if !self.implicit[atom] {
            return 0;
        }
        let used = self.bond_order_sum(atom);
        for &valence in ELEMENTS[self.atoms[atom] as usize].valences {
            if valence < 0 {
                return 0;
            }
            if used <= valence {
                return valence - used;
            }
        }
        0
    }

    pub fn bond_order_sum(&self, atom: usize) -> i32 {
        let mut sum = 0;
        for &(_, bond) in &self.links[atom] {
            sum += self.bonds[bond].order as i32;
        }
        sum
    }

    /// For every atom the number of rings through it in a depth-first tree, as RDKit's `fastFindRings` counts
    /// them, and for every bond whether it is in a ring.
    pub fn fast_rings(&self) -> (Vec<u32>, Vec<bool>) {
        let mut search = RingSearch {
            graph: self,
            colors: vec![0; self.atoms.len()],
            path: Vec::new(),
            atom_rings: vec![0; self.atoms.len()],
            ring_bonds: vec![false; self.bonds.len()],
        };
        for atom in 0..self.atoms.len() {
            if search.colors[atom] == 0 {
                if self.degree(atom) < 2 {
                    search.colors[atom] = 2;
                } else {
                    search.visit(atom, usize::MAX);
                }
            }
        }
        (search.atom_rings, search.ring_bonds)
    }

    /// The number of relevant cycles of each length: the cycles that are not a sum of shorter ones. This is what
    /// RDKit's symmetrized SSSR holds, found with Vismara's algorithm.
    pub fn ring_sizes(&self) -> Vec<(usize, u64)> {
        let count = self.atoms.len();
        let words = self.bonds.len() / 64 + 1;
        let mut families: Vec<(usize, u64, Vec<u64>)> = Vec::new();
        for root in 0..count {
            if self.degree(root) > 1 {
                self.cycle_families(root, words, &mut families);
            }
        }
        families.sort_by(|a, b| a.0.cmp(&b.0));
        let mut sizes: Vec<(usize, u64)> = Vec::new();
        // Gaussian elimination over the cycles that are strictly shorter
        let mut basis: Vec<Vec<u64>> = Vec::new();
        let mut start = 0;
        while start < families.len() {
            let length = families[start].0;
            let mut end = start;
            let mut independent = Vec::new();
            while end < families.len() && families[end].0 == length {
                let rest = reduce(&basis, &families[end].2);
                if !is_zero(&rest) {
                    let last = sizes.len();
                    if last > 0 && sizes[last - 1].0 == length {
                        sizes[last - 1].1 += families[end].1;
                    } else {
                        sizes.push((length, families[end].1));
                    }
                    independent.push(rest);
                }
                end += 1;
            }
            for cycle in &independent {
                let rest = reduce(&basis, cycle);
                if !is_zero(&rest) {
                    basis.push(rest);
                }
            }
            start = end;
        }
        sizes
    }

    /// The families of candidate cycles whose highest atom is `root`, as (length, number of cycles, one of them).
    fn cycle_families(&self, root: usize, words: usize, families: &mut Vec<(usize, u64, Vec<u64>)>) {
        let count = self.atoms.len();
        let far = usize::MAX;
        let mut distance = vec![far; count];
        let mut order = vec![root];
        distance[root] = 0;
        let mut head = 0;
        while head < order.len() {
            let atom = order[head];
            head += 1;
            for &(other, _) in &self.links[atom] {
                if distance[other] == far {
                    distance[other] = distance[atom] + 1;
                    order.push(other);
                }
            }
        }
        // Shortest paths from the root through lower atoms: how many there are, and the last bond of one
        let mut paths = vec![0u64; count];
        let mut from = vec![(far, far); count];
        paths[root] = 1;
        for &atom in &order[1..] {
            if atom > root {
                continue;
            }
            for &(other, bond) in &self.links[atom] {
                if distance[other] + 1 == distance[atom] && paths[other] > 0 {
                    paths[atom] = paths[atom].wrapping_add(paths[other]);
                    from[atom] = (other, bond);
                }
            }
        }
        for &atom in &order[1..] {
            if atom > root || paths[atom] == 0 {
                continue;
            }
            let links = &self.links[atom];
            for i in 0..links.len() {
                let (p, p_bond) = links[i];
                if paths[p] == 0 {
                    continue;
                }
                if distance[p] == distance[atom] && p < atom {
                    if let Some(mut cycle) = join_paths(&from, root, p, atom, words) {
                        cycle[p_bond / 64] ^= 1 << (p_bond % 64);
                        families.push((2 * distance[atom] + 1, paths[p].wrapping_mul(paths[atom]), cycle));
                    }
                }
                if distance[p] + 1 != distance[atom] {
                    continue;
                }
                for j in i + 1..links.len() {
                    let (q, q_bond) = links[j];
                    if paths[q] == 0 || distance[q] + 1 != distance[atom] {
                        continue;
                    }
                    if let Some(mut cycle) = join_paths(&from, root, p, q, words) {
                        cycle[p_bond / 64] ^= 1 << (p_bond % 64);
                        cycle[q_bond / 64] ^= 1 << (q_bond % 64);
                        families.push((2 * distance[atom], paths[p].wrapping_mul(paths[q]), cycle));
                    }
                }
            }
        }
    }
}

/// The bonds of the paths from the root to `p` and to `q`, if they meet only in the root.
fn join_paths(from: &[(usize, usize)], root: usize, p: usize, q: usize, words: usize) -> Option<Vec<u64>> {
    let mut bonds = vec![0u64; words];
    let mut on_first = Vec::new();
    let mut atom = p;
    while atom != root {
        on_first.push(atom);
        let (before, bond) = from[atom];
        bonds[bond / 64] ^= 1 << (bond % 64);
        atom = before;
    }
    atom = q;
    while atom != root {
        if on_first.contains(&atom) {
            return None;
        }
        let (before, bond) = from[atom];
        bonds[bond / 64] ^= 1 << (bond % 64);
        atom = before;
    }
    Some(bonds)
}

fn is_zero(bits: &[u64]) -> bool {
    for &word in bits {
        if word != 0 {
            return false;
        }
    }
    true
}

fn lowest(bits: &[u64]) -> (usize, u64) {
    for i in 0..bits.len() {
        if bits[i] != 0 {
            return (i, bits[i] & bits[i].wrapping_neg());
        }
    }
    (0, 0)
}

/// What is left of a cycle after adding basis cycles that share its lowest bonds.
fn reduce(basis: &[Vec<u64>], cycle: &[u64]) -> Vec<u64> {
    let mut rest = cycle.to_vec();
    for vector in basis {
        let (word, bit) = lowest(vector);
        if rest[word] & bit != 0 {
            for i in 0..rest.len() {
                rest[i] ^= vector[i];
            }
        }
    }
    rest
}

struct RingSearch<'a> {
    graph: &'a Graph,
    colors: Vec<u8>,
    path: Vec<(usize, usize)>,
    atom_rings: Vec<u32>,
    ring_bonds: Vec<bool>,
}

impl<'a> RingSearch<'a> {
    fn visit(&mut self, atom: usize, in_bond: usize) {
        self.colors[atom] = 1;
        self.path.push((atom, in_bond));
        let graph = self.graph;
        for &(other, bond) in &graph.links[atom] {
            if self.colors[other] == 0 {
                if graph.degree(other) < 2 {
                    self.colors[other] = 2;
                } else {
                    self.visit(other, bond);
                }
            } else if self.colors[other] == 1 && bond != in_bond {
                self.ring_bonds[bond] = true;
                let mut i = self.path.len();
                while i > 0 {
                    i -= 1;
                    let (on_path, before) = self.path[i];
                    self.atom_rings[on_path] += 1;
                    if on_path == other {
                        break;
                    }
                    self.ring_bonds[before] = true;
                }
            }
        }
        self.colors[atom] = 2;
        self.path.pop();
    }
}
