"""Writes src/elements.rs from RDKit's periodic table: python tools/make_elements.py > src/elements.rs"""
from rdkit import Chem, rdBase

NOMINAL_MASSES = {'H': 1, 'C': 12, 'N': 14, 'O': 16, 'S': 32}

HEADER = f"""//! Element data, generated from RDKit {rdBase.rdkitVersion} so that the port and the Python code agree.
//! Regenerate with tools/make_elements.py.

pub struct Element {{
    pub symbol: &'static str,
    /// Covalent radius in angstrom, for the bond formation distance of unusual pairs.
    pub radius: f64,
    /// Allowed valences, ending at the first -1 (anything goes).
    pub valences: &'static [i32],
    /// Whole number mass of the most common isotope.
    pub mass: u32,
    /// Average mass in the isotopes found on earth, which deMon uses.
    pub weight: f64,
}}

pub const ELEMENTS: [Element; 95] = [
    Element {{ symbol: "*", radius: 0.0, valences: &[-1], mass: 0, weight: 0.0 }},"""

FOOTER = """];

pub fn atomic_number(symbol: &[u8]) -> Option<u8> {
    let mut z = 1;
    while z < ELEMENTS.len() {
        if ELEMENTS[z].symbol.as_bytes() == symbol {
            return Some(z as u8);
        }
        z += 1;
    }
    None
}"""

table = Chem.GetPeriodicTable()
print(HEADER)
for number in range(1, 95):
    symbol = table.GetElementSymbol(number)
    mass = NOMINAL_MASSES.get(symbol, round(table.GetMostCommonIsotopeMass(number)))
    print(f'    Element {{ symbol: "{symbol}", radius: {float(table.GetRcovalent(number))!r}, '
          f'valences: &{list(table.GetValenceList(number))}, mass: {mass}, '
          f'weight: {float(table.GetAtomicWeight(number))!r} }},')
print(FOOTER)
