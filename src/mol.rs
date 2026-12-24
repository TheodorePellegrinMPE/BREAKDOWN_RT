//! Reads deMon .mol trajectories, one step at a time, without holding the file in memory.

use crate::elements::{ELEMENTS, atomic_number};
use std::fs::File;
use std::io::Read;

const BUFFER: usize = 1 << 18;
const HEADER: &[u8] = b" BOMD INFORMATION";

/// What is done with every step: called with the atoms (atomic numbers), the step and its coordinates.
pub trait Sink {
    fn frame(&mut self, atoms: &[u8], step: usize, xyz: &[f64]);

    /// Whether `motion` has to be called, which takes more time to read.
    fn wants_motion(&self) -> bool {
        false
    }

    /// Called before `frame` with the rest of the step.
    fn motion(&mut self, _motion: &Motion) {}
}

/// What a step has besides its coordinates.
pub struct Motion {
    /// The numbers after `BOMD INFORMATION`: potential, kinetic and total energy in hartree, the time in fs, and others.
    pub header: Vec<f64>,
    /// Of each atom the charge, and the velocity in angstrom per fs.
    pub atoms: Vec<[f64; 4]>,
}

struct Parser<'a, S: Sink> {
    path: &'a str,
    sink: &'a mut S,
    first_line: bool,
    /// Atoms per step, from the options or from the first line of the file.
    size: Option<usize>,
    atoms: Vec<u8>,
    xyz: Vec<f64>,
    /// Atoms read of the current step.
    filled: usize,
    steps: usize,
    order_changed: bool,
    /// Atom lines read while the number of atoms is unknown.
    loose: usize,
    wants_motion: bool,
    motion: Motion,
}

const POWERS: [f64; 16] =
    [1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15];

fn is_space(c: u8) -> bool {
    c == b' ' || (c >= 9 && c <= 13)
}

/// A plain decimal number and the position after it. A number of up to 15 digits is an exact integer divided by an
/// exact power of ten, so one division rounds it correctly. Anything else gives `None`.
fn plain_number(data: &[u8], from: usize) -> Option<(f64, usize)> {
    let mut at = from;
    while at < data.len() && data[at] == b' ' {
        at += 1;
    }
    let negative = at < data.len() && data[at] == b'-';
    if negative {
        at += 1;
    }
    let start = at;
    let mut value: u64 = 0;
    while at < data.len() {
        let digit = data[at].wrapping_sub(b'0');
        if digit > 9 {
            break;
        }
        value = value.wrapping_mul(10).wrapping_add(digit as u64);
        at += 1;
    }
    let whole = at - start;
    if whole == 0 || at >= data.len() || data[at] != b'.' {
        return None;
    }
    at += 1;
    let point = at;
    while at < data.len() {
        let digit = data[at].wrapping_sub(b'0');
        if digit > 9 {
            break;
        }
        value = value.wrapping_mul(10).wrapping_add(digit as u64);
        at += 1;
    }
    let decimals = at - point;
    if decimals == 0 || whole + decimals > 15 || at >= data.len() || !is_space(data[at]) {
        return None;
    }
    let number = value as f64 / POWERS[decimals];
    Some((if negative { -number } else { number }, at))
}

/// Bytes up to the end of the z column in the usual layout: two spaces, the symbol, and columns of 12 characters.
const USUAL_WIDTH: usize = 41;

/// The coordinates of an atom line in the usual layout, like `  C     -3.268457    1.948211    0.000030 ..`.
fn usual_line(data: &[u8], at: usize) -> Option<[f64; 3]> {
    if at + USUAL_WIDTH >= data.len() {
        return None;
    }
    let line = &data[at..at + USUAL_WIDTH + 1];
    let symbol = line[3] == b' ' || line[3].is_ascii_lowercase();
    if !symbol || line[4] != b' ' || !is_space(line[USUAL_WIDTH]) {
        return None;
    }
    Some([column(line, 10)?, column(line, 22)?, column(line, 34)?])
}

/// The number whose decimal point is at `point`, with 5 characters before it and 6 digits after it.
fn column(line: &[u8], point: usize) -> Option<f64> {
    if line[point] != b'.' {
        return None;
    }
    let decimals = six_digits(word_at(line, point + 1 - 2))?;
    // The 5 characters are the last bytes of the word, the 3 before them belong to the last column
    let text = (word_at(line, point - 8) & 0xffffffffff000000) | 0x202020;
    let digits = text ^ 0x3030303030303030;
    let others = (((digits & 0x7f7f7f7f7f7f7f7f) + 0x7676767676767676) | digits) & 0x8080808080808080;
    let count = others.leading_zeros() / 8;
    // At least one digit and one space
    if count == 0 || count > 4 || (text >> 24) as u8 != b' ' {
        return None;
    }
    let before = u64::MAX >> (8 * count);
    let sign = (text ^ 0x2020202020202020) & before;
    let minus = ((b'-' ^ b' ') as u64) << (8 * (7 - count));
    if sign != 0 && sign != minus {
        return None;
    }
    let whole = eight_digits((text & !before) | (0x3030303030303030 & before));
    let size = (whole * 1_000_000 + decimals) as f64 / 1e6;
    Some(f64::from_bits(size.to_bits() | (((sign != 0) as u64) << 63)))
}

/// The number written by the last 6 bytes of a word, if these are digits.
fn six_digits(word: u64) -> Option<u64> {
    let text = (word & 0xffffffffffff0000) | 0x3030;
    let high = text & 0xf0f0f0f0f0f0f0f0;
    let carried = (text.wrapping_add(0x0606060606060606) & 0xf0f0f0f0f0f0f0f0) >> 4;
    if high | carried != 0x3333333333333333 {
        return None;
    }
    Some(eight_digits(text))
}

/// The number written by 8 digits. Joins neighbours to pairs, then to fours, then to all eight.
fn eight_digits(text: u64) -> u64 {
    let pairs = (text & 0x0f0f0f0f0f0f0f0f).wrapping_mul(2561) >> 8;
    let fours = (pairs & 0x00ff00ff00ff00ff).wrapping_mul(6553601) >> 16;
    (fours & 0x0000ffff0000ffff).wrapping_mul(42949672960001) >> 32
}

/// The position of the next line break, looking at 8 bytes at a time.
pub fn find_newline(data: &[u8], from: usize) -> Option<usize> {
    let mut at = from;
    while at + 8 <= data.len() {
        let word = word_at(data, at) ^ 0x0a0a0a0a0a0a0a0a;
        let found = word.wrapping_sub(0x0101010101010101) & !word & 0x8080808080808080;
        if found != 0 {
            return Some(at + (found.trailing_zeros() / 8) as usize);
        }
        at += 8;
    }
    while at < data.len() {
        if data[at] == b'\n' {
            return Some(at);
        }
        at += 1;
    }
    None
}

fn word_at(data: &[u8], at: usize) -> u64 {
    let b = &data[at..at + 8];
    u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

fn words(line: &[u8]) -> Vec<&[u8]> {
    let mut words = Vec::new();
    let mut at = 0;
    while at < line.len() {
        if is_space(line[at]) {
            at += 1;
            continue;
        }
        let start = at;
        while at < line.len() && !is_space(line[at]) {
            at += 1;
        }
        words.push(&line[start..at]);
    }
    words
}

/// Splits a line into numbers and words, for columns that are not separated by a space because a coordinate is
/// large and negative.
fn numbers_and_words(line: &[u8]) -> Vec<&[u8]> {
    let digits = |from: usize| {
        let mut at = from;
        while at < line.len() && line[at].is_ascii_digit() {
            at += 1;
        }
        at
    };
    let mut found = Vec::new();
    let mut at = 0;
    while at < line.len() {
        let start = at;
        if line[at].is_ascii_alphabetic() {
            while at < line.len() && line[at].is_ascii_alphabetic() {
                at += 1;
            }
            found.push(&line[start..at]);
            continue;
        }
        let whole = if line[at] == b'-' { at + 1 } else { at };
        let mut end = digits(whole);
        if end == whole {
            at += 1;
            continue;
        }
        if end < line.len() && line[end] == b'.' && digits(end + 1) > end + 1 {
            end = digits(end + 1);
        }
        if end < line.len() && (line[end] == b'e' || line[end] == b'E') {
            let sign = end + 1 < line.len() && (line[end + 1] == b'+' || line[end + 1] == b'-');
            let exponent = if sign { end + 2 } else { end + 1 };
            if digits(exponent) > exponent {
                end = digits(exponent);
            }
        }
        found.push(&line[start..end]);
        at = end;
    }
    found
}

fn number(word: &[u8]) -> Option<f64> {
    let text = std::str::from_utf8(word).ok()?;
    text.parse::<f64>().ok()
}

fn columns<'a>(parts: &[&'a [u8]]) -> Option<(&'a [u8], [f64; 3])> {
    if parts.len() < 4 {
        return None;
    }
    Some((parts[0], [number(parts[1])?, number(parts[2])?, number(parts[3])?]))
}

impl<'a, S: Sink> Parser<'a, S> {
    /// Reads the complete lines of `data`, and gives the position after the last one.
    fn lines(&mut self, data: &[u8]) -> Result<usize, String> {
        let mut at = 0;
        if self.first_line {
            let Some(end) = find_newline(data, 0) else { return Ok(0) };
            self.first_line = false;
            if self.header(&data[..end])? {
                at = end + 1;
            }
        }
        while at < data.len() {
            let atom = at + 5 < data.len()
                && data[at] == b' '
                && data[at + 1] == b' '
                && data[at + 2].is_ascii_uppercase();
            if atom {
                if let Some(xyz) = usual_line(data, at) {
                    let Some(end) = find_newline(data, at + USUAL_WIDTH) else { return Ok(at) };
                    let symbol = if data[at + 3] == b' ' { &data[at + 2..at + 3] } else { &data[at + 2..at + 4] };
                    self.atom_motion(&data[at..end])?;
                    self.atom(symbol, xyz)?;
                    at = end + 1;
                    continue;
                }
                if let Some((symbol_end, xyz, after)) = self.simple_line(data, at) {
                    let Some(end) = find_newline(data, after) else { return Ok(at) };
                    self.atom_motion(&data[at..end])?;
                    self.atom(&data[at + 2..symbol_end], xyz)?;
                    at = end + 1;
                    continue;
                }
            }
            let Some(end) = find_newline(data, at) else { return Ok(at) };
            self.line(&data[at..end])?;
            at = end + 1;
        }
        Ok(at)
    }

    fn simple_line(&self, data: &[u8], at: usize) -> Option<(usize, [f64; 3], usize)> {
        let mut end = at + 3;
        if data[end].is_ascii_lowercase() {
            end += 1;
        }
        if data[end] != b' ' {
            return None;
        }
        let (x, after) = plain_number(data, end)?;
        let (y, after) = plain_number(data, after)?;
        let (z, after) = plain_number(data, after)?;
        Some((end, [x, y, z], after))
    }

    /// The first line has the number of atoms.
    fn header(&mut self, line: &[u8]) -> Result<bool, String> {
        let parts = words(line);
        if parts.len() != 1 || !parts[0].iter().all(|c| c.is_ascii_digit()) {
            return Ok(false);
        }
        let count = match std::str::from_utf8(parts[0]) {
            Ok(text) => text.parse::<usize>().unwrap_or(0),
            Err(_) => 0,
        };
        match self.size {
            Some(size) if size != count => Err(format!(
                "{} has {count} atoms per step, but the molecule size is {size}.",
                self.path
            )),
            _ => {
                self.size = Some(count);
                Ok(true)
            }
        }
    }

    /// Any line, split at spaces, or into numbers and words if that fails.
    fn line(&mut self, line: &[u8]) -> Result<(), String> {
        if line.len() < 3 || line[0] != b' ' || line[1] != b' ' || !line[2].is_ascii_uppercase() {
            if self.wants_motion && line.starts_with(HEADER) {
                self.motion.header = words(&line[HEADER.len()..]).into_iter().map_while(number).collect();
            }
            return Ok(());
        }
        let mut parts = words(line);
        // A symbol glued to its coordinate, as in Cl-1234.567890, must not shift the columns
        let glued = !parts.is_empty() && !parts[0].iter().all(|c| c.is_ascii_alphabetic());
        let mut read = if glued { None } else { columns(&parts) };
        if read.is_none() {
            parts = numbers_and_words(line);
            read = columns(&parts);
        }
        match read {
            Some((symbol, xyz)) => {
                self.atom_motion(line)?;
                self.atom(symbol, xyz)
            }
            None => Err(format!("{} has a line that can't be read: {}", self.path, String::from_utf8_lossy(line))),
        }
    }

    /// Reads the columns after the coordinates: the charge and the velocity.
    fn atom_motion(&mut self, line: &[u8]) -> Result<(), String> {
        if !self.wants_motion || self.size.is_none() {
            return Ok(());
        }
        let read = |parts: &[&[u8]]| {
            if parts.len() != 8 || !parts[0].iter().all(|c| c.is_ascii_alphabetic()) {
                return None;
            }
            Some([number(parts[4])?, number(parts[5])?, number(parts[6])?, number(parts[7])?])
        };
        match read(&words(line)).or_else(|| read(&numbers_and_words(line))) {
            Some(columns) => {
                self.motion.atoms.push(columns);
                Ok(())
            }
            None => Err(format!(
                "{} has an atom without a charge and a velocity: {}",
                self.path,
                String::from_utf8_lossy(line)
            )),
        }
    }

    fn atom(&mut self, symbol: &[u8], xyz: [f64; 3]) -> Result<(), String> {
        let Some(size) = self.size else {
            self.loose += 1;
            return Ok(());
        };
        if size == 0 {
            return Ok(());
        }
        if self.steps == 0 {
            match atomic_number(symbol) {
                Some(atom) => self.atoms.push(atom),
                None => {
                    return Err(format!(
                        "Element {} in {} is unknown.",
                        String::from_utf8_lossy(symbol),
                        self.path
                    ));
                }
            }
            self.xyz.extend_from_slice(&xyz);
        } else {
            let place = self.filled;
            if ELEMENTS[self.atoms[place] as usize].symbol.as_bytes() != symbol {
                self.order_changed = true;
            }
            self.xyz[3 * place] = xyz[0];
            self.xyz[3 * place + 1] = xyz[1];
            self.xyz[3 * place + 2] = xyz[2];
        }
        self.filled += 1;
        if self.filled == size {
            if self.wants_motion {
                self.sink.motion(&self.motion);
                self.motion.atoms.clear();
                self.motion.header.clear();
            }
            self.sink.frame(&self.atoms, self.steps, &self.xyz);
            self.steps += 1;
            self.filled = 0;
        }
        Ok(())
    }
}

/// Reads a trajectory, hands every complete step to `sink` and gives the atoms. Without `size`, the first line of the file must
/// have the number of atoms. A last line without a line break is dropped, since a simulation that was
/// killed can leave a number there that lacks its last digits.
pub fn read_trajectory<S: Sink>(path: &str, size: Option<usize>, sink: &mut S) -> Result<Vec<u8>, String> {
    let failed = |error: std::io::Error| format!("{path}: {error}");
    let mut file = File::open(path).map_err(failed)?;
    let wants_motion = sink.wants_motion();
    let mut parser = Parser {
        path,
        sink,
        first_line: true,
        size,
        atoms: Vec::new(),
        xyz: Vec::new(),
        filled: 0,
        steps: 0,
        order_changed: false,
        loose: 0,
        wants_motion,
        motion: Motion { header: Vec::new(), atoms: Vec::new() },
    };
    let mut buffer = vec![0u8; BUFFER];
    let mut held = 0;
    loop {
        if held == buffer.len() {
            buffer.resize(2 * held, 0);
        }
        let count = file.read(&mut buffer[held..]).map_err(failed)?;
        if count == 0 {
            break;
        }
        held += count;
        let used = parser.lines(&buffer[..held])?;
        buffer.copy_within(used..held, 0);
        held -= used;
    }
    if held > 0 {
        // The file ends without a line break
        let mut last = buffer[..held].to_vec();
        let mut cut = false;
        if held > 1 && last[0] == b' ' && last[1] == b' ' {
            cut = true;
        } else {
            last.push(b'\n');
            if let Err(error) = parser.lines(&last) {
                // An atom line that stops before its third coordinate belongs to a step that is incomplete anyway
                if error.starts_with(path) && error.contains("a line that can't be read") {
                    cut = true;
                } else {
                    return Err(error);
                }
            }
        }
        if cut {
            eprintln!("Warning: the last line of {path} is cut off, it is ignored.");
        }
    }
    let Some(size) = parser.size else {
        return Err(format!("No complete step of None atoms found in {path}."));
    };
    if parser.steps == 0 {
        return Err(format!("No complete step of {size} atoms found in {path}."));
    }
    if parser.filled > 0 {
        eprintln!("Warning: {path} ends with an incomplete step of {} atoms, it is ignored.", parser.filled);
    }
    if parser.order_changed {
        return Err(format!(
            "The order of the atoms changes between steps in {path}, check that the molecule size is correct."
        ));
    }
    Ok(parser.atoms)
}
