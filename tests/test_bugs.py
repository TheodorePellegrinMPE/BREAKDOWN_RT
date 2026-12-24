"""Bugs that the first Python version had.

    BREAKDOWN=build/breakdown python -m pytest tests/test_bugs.py
"""
import json
import os
import subprocess

import pytest

BINARY = os.path.abspath(os.environ.get('BREAKDOWN', 'build/breakdown'))
WATER = [('O', 0, 0, 0), ('H', 0.96, 0, 0), ('H', -0.24, 0.93, 0)]


def molText(frames):
    text = ''
    for number, atoms in enumerate(frames):
        text += f'{len(atoms)}\n BOMD INFORMATION {number}\n'
        for symbol, x, y, z in atoms:
            text += f'  {symbol:<2} {x:12.6f}{y:12.6f}{z:12.6f}{0:12.6f}\n'
    return text


def run(*arguments):
    result = subprocess.run([BINARY, *map(str, arguments)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result


def analyse(folder, text, *options):
    (folder / 'a.mol').write_text(text)
    run('analysedemon', folder, 'a.mol', *options)
    lines = (folder / 'a_log.txt').read_text().splitlines()
    return [line.split()[-1] for line in lines if line.startswith('At step')], lines


def moved(atoms, dx):
    return [(s, x + dx, y, z) for s, x, y, z in atoms]


def testHydrogenHasOneBond(tmp_path):
    frames = [[('H', 0, 0, 0), ('H', 0.9, 0, 0), ('H', 1.8, 0, 0)]]
    assert analyse(tmp_path, molText(frames))[0] == ['[H].[H][H]']


def testClosestHydrogensPair(tmp_path):
    frames = [[('H', 0, 0, 0), ('H', 1.0, 0, 0), ('H', 1.75, 0, 0), ('H', 2.7, 0, 0)]]
    assert analyse(tmp_path, molText(frames))[0] == ['[H].[H].[H][H]']


def testChlorineIsNotCarbon(tmp_path):
    frames = [[('Cl', 9 * i, 0, 0) for i in range(4)]] * 40
    assert len(analyse(tmp_path, molText(frames))[0]) == 40


def testFourCarbonFragmentsStillStop(tmp_path):
    frames = [[('C', 9 * i, 0, 0) for i in range(4)]] * 40
    assert len(analyse(tmp_path, molText(frames))[0]) == 21


@pytest.mark.parametrize('cut', [0, 1, 8, 20, 30, 42, 50])
def testKilledRunDoesNotCrash(tmp_path, cut):
    text = molText([WATER] * 5)
    states = analyse(tmp_path, text[:len(text) - cut])[0]
    assert len(states) == (5 if cut == 0 else 4) and len(set(states)) == 1


def testCutNumberIsNotRead(tmp_path):
    # The last coordinate loses its digits: 12.500000 becomes 1
    far = [('C', 0, 0, 10.9), ('H', 0, 0, 12.0)]
    lines = molText([far] * 3).splitlines()
    text = '\n'.join(lines[:-1]) + '\n' + lines[-1][:33]
    assert len(set(analyse(tmp_path, text)[0])) == 1


def testMinLifetimeCountsMolecules(tmp_path):
    # C-H with another H far away. The H atoms trade places every 2 steps, after the C-H was formed at step 10
    apart = [('C', 0, 0, 0), ('H', 9, 0, 0), ('H', 18, 0, 0)]
    one = [('C', 0, 0, 0), ('H', 1, 0, 0), ('H', 18, 0, 0)]
    other = [('C', 0, 0, 0), ('H', 18, 0, 0), ('H', 1, 0, 0)]
    frames = [apart] * 10 + ([one] * 2 + [other] * 2) * 5
    assert analyse(tmp_path, molText(frames), '-ml', 3)[0].count('[H].[H]C') == 20


def testGluedSymbol(tmp_path):
    text = '2\n x\n  C  -1234.567890    1.000000    2.000000    0.500000\n  Cl-1234.567890    2.700000    2.000000    0.500000\n'
    assert analyse(tmp_path, text)[0] == ['CCl']


def testCountedHydroxylGroups(tmp_path):
    # Glycol-like C2 with two OH, one extra H on carbon leaves
    atoms = [('C', 0, 0, 0), ('C', 1.5, 0, 0), ('O', -0.6, 1.2, 0), ('H', -1.5, 1.0, 0), ('O', 2.1, 1.2, 0),
             ('H', 3.0, 1.0, 0), ('H', 0, -1.1, 0)]
    left = atoms[:-1] + [('H', 0, -9, 0)]
    analyse(tmp_path, molText([atoms] * 3 + [left] * 3))
    run('makechartsandstats', tmp_path, 'x', 'M', '-f', 'hydroxyl_2')
    sections = json.loads((tmp_path / 'run_summary.json').read_text())['sections']
    assert list(sections['Runs containing original functional group hydroxyl_2 at step.'].values()) == [1] * 6


def testRulesAreRecorded(tmp_path):
    assert '"rules": 2' in analyse(tmp_path, molText([WATER]))[1][1]


def testNoHydrogenHasTwoBonds(tmp_path):
    """Clouds of atoms, mostly hydrogen, at every step of which no H may have two neighbours."""
    import random
    from rdkit import Chem
    random.seed(4)
    for elements in (['H'], ['H', 'H', 'C'], ['H', 'H', 'O', 'S']):
        symbols = [random.choice(elements) for _ in range(12)]
        frames = [[(s, *(random.uniform(0, 3.2) for _ in range(3))) for s in symbols] for _ in range(300)]
        for smiles in set(analyse(tmp_path, molText(frames))[0]):
            mol = Chem.MolFromSmiles(smiles, sanitize=False)
            assert all(a.GetDegree() <= 1 for a in mol.GetAtoms() if a.GetSymbol() == 'H'), smiles


@pytest.mark.parametrize('distance, bonded', [(1.89, True), (1.95, True), (1.99, True), (2.0, False)])
def testStretchedCarbonSulfurBond(tmp_path, distance, bonded):
    frames = [[('C', 0, 0, 0), ('S', distance, 0, 0)]]
    assert ('.' not in analyse(tmp_path, molText(frames))[0][0]) == bonded


CO = [('C', 0, 0, 0), ('O', 1.2, 0, 0)]
METHYLENE = [('C', -1.35, 0, 0), ('H', -1.9, 0.95, 0), ('H', -1.9, -0.95, 0)]


@pytest.mark.parametrize('atoms, count', [
    (CO + METHYLENE, 1),
    # An acyl radical, CH3-C=O, has no C=C
    (CO + METHYLENE + [('H', -1.6, 0, 1.05)], 0),
    # Dimethylketene without its H atoms
    (CO + [('C', -1.35, 0, 0), ('C', -2.1, 1.3, 0), ('C', -2.1, -1.3, 0)], 1),
])
def testKetenes(tmp_path, atoms, count):
    near = atoms + [('H', 0, 9, 0)]
    # The analysis line is only written after an event, so a distant H2 comes together at step 1
    first = [near + [('H', 0, 20, 0)]]
    second = [near + [('H', 0, 9.8, 0)]]
    analysis = analyse(tmp_path, molText(first + second))[1][4]
    assert ('Ketene count: 1. ' in analysis) == bool(count), analysis


@pytest.mark.parametrize('second', ['H', 'C'])
def testRunWithTwoOfAFragmentCountsOnce(tmp_path, second):
    # One run ends as C + H + H and the other as C + C + H, or both as the first
    for name, last in [('a', 'H'), ('b', second)]:
        (tmp_path / f'{name}.mol').write_text(molText([[('C', 0, 0, 0), ('H', 9, 0, 0), (last, 18, 0, 0)]]))
    run('analysedemonfolder', tmp_path)
    run('makechartsandstats', tmp_path, 'x', 'M', '-s', 2, '-e', 'C,H')
    sections = json.loads((tmp_path / 'run_summary.json').read_text())['sections']
    counts = sections['Number of runs at which each chemical fragment was present at the end.']
    assert counts == {'C': 2, 'H': 2}
