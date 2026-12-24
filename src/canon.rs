//! Canonical SMILES, the same strings as RDKit 2026.09 writes for the graphs of this program.
//!
//! This follows RDKit's `new_canon` (partition refinement with tie breaking, Roger Sayle's and Greg Landrum's
//! algorithm), `Canon.cpp` (depth-first traversal) and `SmilesWrite.cpp`. RDKit is under the BSD 3-Clause license,
//! Copyright (C) 2014-2026 Greg Landrum and other RDKit contributors, see NOTICE. What needs chirality, isotopes,
//! charges, aromaticity, atom maps or stereo bonds is left out, since no graph here has any.

use crate::elements::ELEMENTS;
use crate::graph::Graph;
use std::cmp::Ordering;

#[derive(Clone, Copy)]
struct Holder {
    order: u8,
    class: usize,
    other: usize,
}

fn compare_holders(a: &Holder, b: &Holder) -> Ordering {
    match a.order.cmp(&b.order) {
        Ordering::Equal => a.class.cmp(&b.class),
        unequal => unequal,
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    /// Atom properties, then neighbours.
    Atoms,
    /// Neighbours only. RDKit runs this for chirality, which here adds nothing to the neighbours.
    Neighbours,
    /// The shape of the ring system around the atom, then neighbours.
    Symmetry,
}

const END: usize = usize::MAX;
const IDLE: usize = usize::MAX - 1;

struct Ranking<'a> {
    graph: &'a Graph,
    hydrogens: Vec<i32>,
    /// Current class of each atom: the position in `order` where its partition starts.
    index: Vec<usize>,
    holders: Vec<Vec<Holder>>,
    order: Vec<usize>,
    /// Size of a partition, at its first atom, and 0 at the others.
    count: Vec<usize>,
    next: Vec<usize>,
    changed: Vec<bool>,
    touched: Vec<bool>,
    active: usize,
    level_sizes: Vec<Vec<i32>>,
    level_links: Vec<Vec<i32>>,
    scratch: Vec<usize>,
}

impl<'a> Ranking<'a> {
    fn new(graph: &'a Graph) -> Ranking<'a> {
        let atoms = graph.atoms.len();
        let mut hydrogens = Vec::with_capacity(atoms);
        let mut holders = Vec::with_capacity(atoms);
        let mut order = Vec::with_capacity(atoms);
        for atom in 0..atoms {
            hydrogens.push(graph.implicit_hydrogens(atom));
            let mut list = Vec::with_capacity(graph.degree(atom));
            for &(other, bond) in &graph.links[atom] {
                list.push(Holder { order: graph.bonds[bond].order, class: 0, other });
            }
            holders.push(list);
            order.push(atom);
        }
        let mut count = vec![0; atoms];
        count[0] = atoms;
        Ranking {
            graph,
            hydrogens,
            index: vec![0; atoms],
            holders,
            order,
            count,
            next: vec![IDLE; atoms],
            changed: vec![true; atoms],
            touched: vec![false; atoms],
            active: END,
            level_sizes: Vec::new(),
            level_links: Vec::new(),
            scratch: Vec::with_capacity(atoms),
        }
    }

    /// Brings the classes of an atom's neighbours up to date, and sorts them from the highest down.
    fn update_neighbours(&mut self, atom: usize) {
        let list = &mut self.holders[atom];
        for i in 0..list.len() {
            list[i].class = self.index[list[i].other];
        }
        for i in 1..list.len() {
            let value = list[i];
            let mut j = i;
            while j > 0 && compare_holders(&value, &list[j - 1]) == Ordering::Greater {
                list[j] = list[j - 1];
                j -= 1;
            }
            list[j] = value;
        }
    }

    fn compare(&mut self, mode: Mode, a: usize, b: usize) -> Ordering {
        if mode == Mode::Atoms {
            let mut result = self.index[a].cmp(&self.index[b]);
            if result == Ordering::Equal {
                result = self.graph.degree(a).cmp(&self.graph.degree(b));
            }
            if result == Ordering::Equal {
                result = self.graph.atoms[a].cmp(&self.graph.atoms[b]);
            }
            if result == Ordering::Equal {
                result = self.hydrogens[a].cmp(&self.hydrogens[b]);
            }
            if result != Ordering::Equal {
                return result;
            }
        }
        if mode == Mode::Symmetry {
            let mut result = compare_lists(&self.level_sizes[a], &self.level_sizes[b]);
            if result == Ordering::Equal {
                result = compare_lists(&self.level_links[a], &self.level_links[b]);
            }
            if result != Ordering::Equal {
                return result;
            }
        }
        self.update_neighbours(a);
        self.update_neighbours(b);
        let (first, second) = (&self.holders[a], &self.holders[b]);
        let mut i = 0;
        while i < first.len() && i < second.len() {
            let result = compare_holders(&first[i], &second[i]);
            if result != Ordering::Equal {
                return result;
            }
            i += 1;
        }
        if mode == Mode::Neighbours { Ordering::Equal } else { first.len().cmp(&second.len()) }
    }

    fn activate_all(&mut self) {
        let atoms = self.order.len();
        self.active = END;
        for atom in 0..atoms {
            self.next[atom] = IDLE;
            self.changed[atom] = true;
        }
        let mut i = 0;
        while i < atoms {
            let first = self.order[i];
            if self.count[first] > 1 {
                self.next[first] = self.active;
                self.active = first;
                i += self.count[first];
            } else {
                i += 1;
            }
        }
    }

    /// Merge sort of `order[start..start + length]` that joins equal atoms into one partition. RDKit's version
    /// swaps two buffers, and has the same result: equal blocks join with the left one first.
    fn sort(&mut self, mode: Mode, start: usize, length: usize) {
        if length == 1 {
            let atom = self.order[start];
            self.count[atom] = 1;
            return;
        }
        let half = length / 2;
        self.sort(mode, start, half);
        self.sort(mode, start + half, length - half);
        let (mut left, left_end) = (start, start + half);
        let (mut right, right_end) = (start + half, start + length);
        self.scratch.clear();
        while left < left_end && right < right_end {
            let (a, b) = (self.order[left], self.order[right]);
            let result = if self.changed[a] || self.changed[b] { self.compare(mode, a, b) } else { Ordering::Equal };
            let (a_size, b_size) = (self.count[a], self.count[b]);
            if result != Ordering::Greater {
                for i in left..left + a_size {
                    self.scratch.push(self.order[i]);
                }
                left += a_size;
            }
            if result != Ordering::Less {
                for i in right..right + b_size {
                    self.scratch.push(self.order[i]);
                }
                right += b_size;
            }
            if result == Ordering::Equal {
                self.count[a] = a_size + b_size;
                self.count[b] = 0;
            }
        }
        for i in left..left_end {
            self.scratch.push(self.order[i]);
        }
        // Whatever is left on the right is already in its place
        for i in 0..self.scratch.len() {
            self.order[start + i] = self.scratch[i];
        }
    }

    fn activate_touched(&mut self) {
        for i in 0..self.order.len() {
            if self.touched[i] {
                let first = self.order[i];
                if self.count[first] > 1 && self.next[first] == IDLE {
                    self.next[first] = self.active;
                    self.active = first;
                }
                self.touched[i] = false;
            }
        }
    }

    fn refine(&mut self, mode: Mode) {
        let graph = self.graph;
        while self.active != END {
            let partition = self.active;
            self.active = self.next[partition];
            self.next[partition] = IDLE;
            let length = self.count[partition];
            let start = self.index[partition];
            self.sort(mode, start, length);
            for i in start..start + length {
                self.changed[self.order[i]] = false;
            }
            let kept = self.count[self.order[start]];
            let mut class = 0;
            for i in kept..length {
                let atom = self.order[start + i];
                if self.count[atom] > 0 {
                    class = start + i;
                }
                self.index[atom] = class;
                for &(other, _) in &graph.links[atom] {
                    self.changed[other] = true;
                }
            }
            for i in kept..length {
                let atom = self.order[start + i];
                for &(other, _) in &graph.links[atom] {
                    self.touched[self.index[other]] = true;
                }
            }
            self.activate_touched();
        }
    }

    fn break_ties(&mut self) {
        let graph = self.graph;
        let mut i = 0;
        while i < self.order.len() {
            let partition = self.order[i];
            let old = self.index[partition];
            while self.count[partition] > 1 {
                let length = self.count[partition];
                let last = self.index[partition] + length - 1;
                let atom = self.order[last];
                self.index[atom] = last;
                self.count[partition] = length - 1;
                self.count[atom] = 1;
                if graph.degree(atom) == 0 {
                    continue;
                }
                for &(other, _) in &graph.links[atom] {
                    self.touched[self.index[other]] = true;
                    self.changed[other] = true;
                }
                self.activate_touched();
                self.refine(Mode::Atoms);
            }
            if self.index[partition] == old {
                i += 1;
            }
        }
    }

    fn has_ties(&self) -> bool {
        self.count.contains(&0)
    }

    fn run(&mut self, atom_rings: &[u32]) {
        self.activate_all();
        self.refine(Mode::Atoms);
        if self.has_ties() {
            self.activate_all();
            self.refine(Mode::Neighbours);
        }
        let mut in_symmetric = 0u32;
        let mut in_rings = 0u32;
        let mut branching = false;
        for atom in 0..self.order.len() {
            if atom_rings[atom] > 0 {
                let size = self.count[self.order[self.index[atom]]];
                in_rings += 1;
                if size > 2 {
                    in_symmetric += 1;
                }
                if atom_rings[atom] > 1 && size > 1 {
                    branching = true;
                }
            }
        }
        if self.has_ties() && in_rings > 0 && 2 * in_symmetric > in_rings && branching {
            self.describe_ring_systems(atom_rings);
            self.activate_all();
            self.refine(Mode::Symmetry);
        }
        self.break_ties();
    }

    /// For every ring atom, how many atoms are at each distance from it, and how these are linked.
    fn describe_ring_systems(&mut self, atom_rings: &[u32]) {
        let atoms = self.order.len();
        let graph = self.graph;
        for start in 0..atoms {
            let mut sizes = Vec::new();
            let mut links = Vec::new();
            if atom_rings[start] > 0 {
                let mut visited = vec![false; atoms];
                let mut level = vec![start];
                while !level.is_empty() {
                    let mut near = vec![false; atoms];
                    let mut following = Vec::new();
                    for &atom in &level {
                        if atom_rings[atom] == 0 {
                            continue;
                        }
                        near[atom] = true;
                        visited[atom] = true;
                        for &(other, _) in &graph.links[atom] {
                            if !visited[other] {
                                visited[other] = true;
                                following.push(other);
                            }
                        }
                    }
                    for &atom in &following {
                        near[atom] = true;
                    }
                    let mut times = vec![0; atoms];
                    for &atom in &following {
                        for &(other, _) in &graph.links[atom] {
                            if near[other] {
                                times[other] += 1;
                            }
                        }
                    }
                    let mut seen: Vec<i32> = Vec::new();
                    for &time in &times {
                        if time > 0 {
                            seen.push(time);
                        }
                    }
                    seen.sort();
                    links.append(&mut seen);
                    links.push(-1);
                    sizes.push(following.len() as i32);
                    sizes.push(-1);
                    level = following;
                }
            }
            self.level_sizes.push(sizes);
            self.level_links.push(links);
        }
    }
}

fn compare_lists(a: &[i32], b: &[i32]) -> Ordering {
    let mut i = 0;
    while i < a.len() && i < b.len() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
        i += 1;
    }
    a.len().cmp(&b.len())
}

const MAX_ATOMS: i64 = 5000;
const MAX_BOND_TYPE: i64 = 32;

struct Writer<'a> {
    graph: &'a Graph,
    ranks: Vec<usize>,
    ring_bonds: Vec<bool>,
    colors: Vec<u8>,
    closures: Vec<Vec<usize>>,
    /// The ring number of each bond that closes a ring, once its first atom is written.
    ring_of_bond: Vec<usize>,
    free_rings: Vec<bool>,
    /// The digits in use, as (ring number, digit), and the ones to free at the next atom.
    digits: Vec<(usize, usize)>,
    finished: Vec<usize>,
    text: Vec<u8>,
}

impl<'a> Writer<'a> {
    /// Neighbours to visit from an atom: atoms outside rings first, then ring atoms, each by rank.
    fn destinations(&self, atom: usize, in_bond: usize, finding: bool) -> Vec<(i64, usize, usize)> {
        let mut found = Vec::with_capacity(self.graph.degree(atom));
        for &(other, bond) in &self.graph.links[atom] {
            if bond == in_bond || (!finding && self.colors[other] != 0) {
                continue;
            }
            let mut rank = self.ranks[other] as i64;
            let order = self.graph.bonds[bond].order as i64;
            if self.colors[other] == 1 {
                rank -= (MAX_BOND_TYPE + 1) * MAX_ATOMS * MAX_ATOMS;
                rank += (MAX_BOND_TYPE - order) * MAX_ATOMS;
            } else if self.ring_bonds[bond] {
                rank += (MAX_BOND_TYPE - order) * MAX_ATOMS * MAX_ATOMS;
            }
            let mut place = found.len();
            found.push((rank, other, bond));
            while place > 0 && found[place - 1].0 > rank {
                found[place] = found[place - 1];
                place -= 1;
            }
            found[place] = (rank, other, bond);
        }
        found
    }

    fn find_cycles(&mut self, atom: usize, in_bond: usize) {
        self.colors[atom] = 1;
        for &(_, other, bond) in &self.destinations(atom, in_bond, true) {
            if self.colors[other] == 0 {
                self.find_cycles(other, bond);
            } else if self.colors[other] == 1 {
                self.closures[other].push(bond);
                self.closures[atom].push(bond);
            }
        }
        self.colors[atom] = 2;
    }

    fn write(&mut self, atom: usize, in_bond: usize) {
        self.colors[atom] = 1;
        while let Some(ring) = self.finished.pop() {
            let mut kept = Vec::new();
            for &(number, digit) in &self.digits {
                if number != ring {
                    kept.push((number, digit));
                }
            }
            self.digits = kept;
        }
        self.write_atom(atom);
        let mut closed = Vec::new();
        for i in 0..self.closures[atom].len() {
            let bond = self.closures[atom][i];
            let ring = self.ring_of_bond[bond];
            if ring != usize::MAX {
                self.write_bond(bond);
                self.write_ring(ring);
                closed.push(ring);
            } else {
                let mut lowest = 0;
                while lowest < self.free_rings.len() && !self.free_rings[lowest] {
                    lowest += 1;
                }
                if lowest == self.free_rings.len() {
                    self.free_rings.push(true);
                }
                self.free_rings[lowest] = false;
                self.ring_of_bond[bond] = lowest;
                self.write_ring(lowest);
            }
        }
        for &ring in &closed {
            self.free_rings[ring] = true;
        }
        let mut possible = Vec::new();
        for &(rank, other, bond) in &self.destinations(atom, in_bond, false) {
            if !self.closures[atom].contains(&bond) {
                possible.push((rank, other, bond));
            }
        }
        // An atom that the ones before it reached is skipped, but still counts for the brackets
        for i in 0..possible.len() {
            let (_, other, bond) = possible[i];
            if self.colors[other] != 0 {
                continue;
            }
            let branch = i + 1 < possible.len();
            if branch {
                self.text.push(b'(');
            }
            self.write_bond(bond);
            self.write(other, bond);
            if branch {
                self.text.push(b')');
            }
        }
        self.colors[atom] = 2;
    }

    fn write_atom(&mut self, atom: usize) {
        let number = self.graph.atoms[atom];
        let element = &ELEMENTS[number as usize];
        let hydrogens = self.graph.implicit_hydrogens(atom);
        let valence = self.graph.bond_order_sum(atom) + hydrogens;
        let mut bracket = !in_organic_subset(number) || (valence != element.valences[0] && hydrogens > 0);
        for &(other, _) in &self.graph.links[atom] {
            if is_metal(self.graph.atoms[other]) {
                bracket = true;
            }
        }
        if bracket {
            self.text.push(b'[');
        }
        self.text.extend_from_slice(element.symbol.as_bytes());
        if bracket {
            if hydrogens > 0 {
                self.text.push(b'H');
                if hydrogens > 1 {
                    self.text.extend_from_slice(hydrogens.to_string().as_bytes());
                }
            }
            self.text.push(b']');
        }
    }

    fn write_bond(&mut self, bond: usize) {
        let order = self.graph.bonds[bond].order;
        if order == 2 {
            self.text.push(b'=');
        } else if order == 3 {
            self.text.push(b'#');
        }
    }

    fn write_ring(&mut self, ring: usize) {
        let mut digit = 0;
        for &(number, used) in &self.digits {
            if number == ring {
                digit = used;
            }
        }
        if digit > 0 {
            self.finished.push(ring);
        } else {
            digit = 1;
            let mut i = 0;
            while i < self.digits.len() {
                if self.digits[i].1 == digit {
                    digit += 1;
                    i = 0;
                } else {
                    i += 1;
                }
            }
            self.digits.push((ring, digit));
        }
        if digit < 10 {
            self.text.push(b'0' + digit as u8);
        } else if digit < 100 {
            self.text.push(b'%');
            self.text.extend_from_slice(digit.to_string().as_bytes());
        } else {
            self.text.extend_from_slice(b"%(");
            self.text.extend_from_slice(digit.to_string().as_bytes());
            self.text.push(b')');
        }
    }
}

fn in_organic_subset(atom: u8) -> bool {
    matches!(atom, 0 | 5 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 35 | 53)
}

fn is_metal(atom: u8) -> bool {
    !matches!(atom, 0 | 1 | 2 | 5..=10 | 14..=18 | 33..=36 | 52..=54 | 85 | 86)
}

fn fragment_smiles(graph: &Graph) -> Vec<u8> {
    let atoms = graph.atoms.len();
    let (atom_rings, ring_bonds) = graph.fast_rings();
    let mut ranking = Ranking::new(graph);
    ranking.run(&atom_rings);
    let ranks = ranking.index;
    let mut start = 0;
    for atom in 0..atoms {
        if ranks[atom] < ranks[start] {
            start = atom;
        }
    }
    let mut writer = Writer {
        graph,
        ranks,
        ring_bonds,
        colors: vec![0; atoms],
        closures: vec![Vec::new(); atoms],
        ring_of_bond: vec![usize::MAX; graph.bonds.len()],
        free_rings: Vec::new(),
        digits: Vec::new(),
        finished: Vec::new(),
        text: Vec::new(),
    };
    writer.find_cycles(start, usize::MAX);
    writer.colors = vec![0; atoms];
    writer.write(start, usize::MAX);
    writer.text
}

pub fn canonical_smiles(graph: &Graph) -> Vec<u8> {
    let mut parts = Vec::new();
    for fragment in &graph.fragments() {
        parts.push(fragment_smiles(fragment));
    }
    parts.sort();
    let mut text = Vec::new();
    for i in 0..parts.len() {
        if i > 0 {
            text.push(b'.');
        }
        text.extend_from_slice(&parts[i]);
    }
    text
}
