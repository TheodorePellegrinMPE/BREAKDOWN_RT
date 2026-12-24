"""The commands bondsensitivity and fragmentenergies.

    BREAKDOWN=build/breakdown python -m pytest tests/test_sensitivity_energies.py
"""
import csv
import os
import random
import subprocess

import pytest

BINARY = os.path.abspath(os.environ.get('BREAKDOWN', 'build/breakdown'))
WEIGHTS = {'H': 1.008, 'C': 12.011, 'O': 15.999}
EV = 1.66053906660e-27 * 1e10 / 1.602176634e-19
HARTREE = 27.211386
BOLTZMANN = 8.617333e-5


def run(*arguments, fails=False):
    result = subprocess.run([BINARY, *map(str, arguments)], capture_output=True, text=True)
    assert (result.returncode != 0) == fails, result.stderr + result.stdout
    return result


def table(path):
    with open(path, newline='') as file:
        return list(csv.DictReader(file))


def flight(atoms, steps, dt=5.0):
    """Atoms that keep their velocity: (symbol, position, velocity in A/fs, charge)."""
    return [[(s, [x + v * dt * step for x, v in zip(xyz, velocity)], velocity, charge)
             for s, xyz, velocity, charge in atoms] for step in range(steps)]


def molText(frames, dt=5.0, scale=1.0):
    text = ''
    for step, atoms in enumerate(frames):
        kinetic = sum(0.5 * WEIGHTS[s] * sum(v * v for v in velocity) for s, _, velocity, _ in atoms) * EV / HARTREE
        numbers = [-10.0, kinetic * scale, kinetic - 10, step * dt]
        text += f'{len(atoms)}\n BOMD INFORMATION' + ''.join(f'{x:16.8f}' for x in numbers) + '\n'
        for symbol, xyz, velocity, charge in atoms:
            text += (f'  {symbol:<2}' + ''.join(f'{x:12.6f}' for x in xyz) + f'{charge:14.6f}'
                     + ''.join(f'{v:17.8E}' for v in velocity) + '\n')
    return text


def energies(folder, text, *options, fails=False):
    (folder / 'a.mol').write_text(text)
    result = run('fragmentenergies', folder, *options, fails=fails)
    output = folder / 'fragment_energies'
    return result if fails else (table(output / 'events.csv'), table(output / 'pieces.csv'), result.stdout)


def testBreakDistanceDecides(tmp_path):
    # A C-C bond that stretches to 2.2 A for good, so it only breaks with a break distance below that
    frames = [[('C', [0, 0, 0], [0, 0, 0], 0), ('C', [1.5 if i < 5 else 2.2, 0, 0], [0, 0, 0], 0)] for i in range(10)]
    (tmp_path / 'a.mol').write_text(molText(frames))
    text = run('bondsensitivity', tmp_path, '--break_distances', '2,3').stdout
    rows = table(tmp_path / 'bond_sensitivity' / 'summary.csv')
    assert [row['break_distance'] for row in rows] == ['2', '2.5', '3']
    assert [row['reference'] for row in rows] == ['no', 'yes', 'no']
    assert [row['fragmentations'] for row in rows] == ['1', '0', '0']
    assert [row['steps_as_reference_percent'] for row in rows] == ['50.00', '100.00', '100.00']
    assert [row['runs_with_other_final_molecules'] for row in rows] == ['1', '0', '0']
    assert '0 of 1 runs end with the same molecules' in text
    assert not (tmp_path / 'a_log.txt').exists()


@pytest.mark.parametrize('lifetime', [1, 4])
def testSensitivityIsWhatTheLogsSay(tmp_path, lifetime):
    chance = random.Random(3)
    for number in range(3):
        symbols = [chance.choice('CCHHO') for _ in range(12)]
        xyz = [[chance.uniform(0, 4) for _ in range(3)] for _ in symbols]
        frames = []
        for _ in range(150):
            xyz = [[x + chance.gauss(0, 0.06) for x in atom] for atom in xyz]
            frames.append([(s, atom, [0, 0, 0], 0) for s, atom in zip(symbols, xyz)])
        (tmp_path / f'{number}.mol').write_text(molText(frames))
    run('bondsensitivity', tmp_path, '--break_distances', '1.8,2.2', '--formation_distances', '1.4', '-ml', lifetime)
    rows = table(tmp_path / 'bond_sensitivity' / 'runs.csv')
    assert len(rows) == 3 * 2 * 3
    for row in rows:
        run('analysedemon', tmp_path, row['run'], '-fd', row['formation_distance'], '-bd', row['break_distance'],
            '-ml', lifetime)
        lines = (tmp_path / row['run'].replace('.mol', '_log.txt')).read_text().splitlines()
        steps = [line.split() for line in lines if line.startswith('At step')]
        for event in ['Isomerization', 'Fragmentation', 'Recombination']:
            assert int(row[event.lower() + 's']) == sum(event in step for step in steps)
        assert int(row['distinct_states']) == len({step[-1] for step in steps})
        assert row['final_smiles'] == steps[-1][-1]
        assert row['final_molecules'].split(' + ') == sorted(lines[-1].split(': ')[1].split(', '))


# C and O fly apart along x with an H2 that rotates and vibrates on the O side
def testEnergiesOfKnownMotion(tmp_path):
    # Without forces the atoms of a molecule would not stay together, so only the first step is measured
    atoms = [('C', [0, 0, 0], [-0.01, 0, 0], 0.75),
             ('H', [6.0, 0.35, 0], [0.05 + 0.02, 0.03, 0], 0.15), ('H', [6.0, -0.35, 0], [0.05 - 0.02, -0.03, 0], 0.1)]
    near = [('C', [4.9, 0, 0], *atoms[0][2:]), *atoms[1:]]
    events, pieces, _ = energies(tmp_path, molText([near, atoms]), '--window', 1)
    assert len(events) == 1 and events[0]['channel'] == 'CH2 -> C + H2'
    assert (events[0]['bond_broken_step'], events[0]['separated_step'], events[0]['steps_averaged']) == ('1', '1', '1')
    reduced = 12.011 * 2.016 / (12.011 + 2.016)
    assert float(events[0]['energy_release_eV']) == pytest.approx(0.5 * reduced * 0.06 ** 2 * EV, abs=1e-4)
    carbon, hydrogen = pieces
    assert [float(carbon[key]) for key in ('charge', 'rotation_eV', 'vibration_kinetic_eV')] == [0.75, 0, 0]
    assert carbon['vibration_K'] == ''
    assert float(hydrogen['charge']) == 0.25
    # Velocities across the bond rotate the molecule, those along it stretch it
    assert float(hydrogen['rotation_eV']) == pytest.approx(1.008 * 0.02 ** 2 * EV, abs=1e-4)
    stretch = 1.008 * 0.03 ** 2 * EV
    assert float(hydrogen['vibration_kinetic_eV']) == pytest.approx(stretch, abs=1e-4)
    assert float(hydrogen['vibration_K']) == pytest.approx(2 * stretch / BOLTZMANN, rel=1e-3)


def testBrokenAndSeparatedSteps(tmp_path):
    # C-O from 1.2 A at 0.5 A per step: 2.2 A at step 2, 2.7 A at step 3 and 5.2 A at step 8
    atoms = [('C', [0, 0, 0], [0, 0, 0], 1), ('O', [1.2, 0, 0], [0.05, 0, 0], 0)]
    events, _, text = energies(tmp_path, molText(flight(atoms, 30, 10.0), 10.0), '--window', 5)
    event = events[0]
    assert (event['bond_broken_step'], event['separated_step'], event['steps_averaged']) == ('3', '8', '5')
    assert event['separated_ps'] == '0.080'
    assert '1 runs, 1 dissociations.' in text
    events, _, _ = energies(tmp_path, molText(flight(atoms, 30, 10.0), 10.0), '-t', 2, '--separation', 3)
    assert (events[0]['separated_step'], events[0]['separated_ps'], events[0]['steps_averaged']) == ('4', '0.008', '26')


def testPiecesThatMeetAgainAreLeftOut(tmp_path):
    places = [1.2, 4, 7, 4, 1.2, 4, 7, 8]
    frames = [[('C', [0, 0, 0], [0, 0, 0], 0), ('O', [x, 0, 0], [0, 0, 0], 0)] for x in places]
    events, _, text = energies(tmp_path, molText(frames))
    assert [event['separated_step'] for event in events] == ['6']
    assert 'Left out: 1 times' in text


def testUnfinishedRun(tmp_path):
    frames = [[('C', [0, 0, 0], [0, 0, 0], 0), ('O', [x, 0, 0], [0, 0, 0], 0)] for x in [1.2, 2, 4]]
    events, _, text = energies(tmp_path, molText(frames))
    assert events == [] and 'In 1 runs' in text


def testWrongVelocitiesAreRefused(tmp_path):
    atoms = [('C', [0, 0, 0], [0, 0, 0], 1), ('O', [1.2, 0, 0], [0.05, 0, 0], 0)]
    result = energies(tmp_path, molText(flight(atoms, 5), scale=1.05), fails=True)
    assert 'must be in angstrom per fs' in result.stderr
    result = energies(tmp_path, '1\n x\n  C      0.000000    0.000000    0.000000    0.5\n', fails=True)
    assert 'without a charge and a velocity' in result.stderr


def testGluedColumns(tmp_path):
    # Far away the coordinates fill their columns, and no space is left between them
    atoms = [('C', [-1000.0, -2000.0, -3000.0], [0, 0, 0], 1), ('O', [-998.8, -2000.0, -3000.0], [0.1, 0, 0], 0)]
    text = molText(flight(atoms, 20))
    assert '-1000.000000-2000.000000' in text
    events, pieces, _ = energies(tmp_path, text)
    assert events[0]['channel'] == 'CO -> O + C' and pieces[1]['charge'] == '1.000'


@pytest.mark.parametrize('options, message', [
    (['--separation', 2], 'must be larger'), (['--window', 0], 'at least 1'), (['-p', '*.xyz'], 'No files')])
def testWrongOptions(tmp_path, options, message):
    (tmp_path / 'a.mol').write_text('')
    assert message in run('fragmentenergies', tmp_path, *options, fails=True).stderr
