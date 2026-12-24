"""Runs the Python program and this port on the same random folders and compares every file they write.

    python tests/compare_with_python.py BINARY PYTHON_SRC [FOLDERS] [SEED]

BINARY is the port, PYTHON_SRC the src folder of the original program. Only the version and the time that the files
record are allowed to differ. The python that runs this needs the packages of the original (RDKit 2026.09.3, since
other versions write some SMILES strings differently).
"""
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ELEMENT_SETS = [('C', 'H'), ('C', 'H', 'O'), ('C', 'H', 'S'), ('C', 'H', 'O', 'N'), ('C', 'H', 'Cl'), ('H',),
                ('C', 'O', 'S', 'H', 'Br'), ('C', 'H', 'Si', 'P', 'F'), ('C',)]
GROUPS = ['hydroxyl', 'ketone', 'ketone_2', 'hydroxyl_2', 'thiol', 'ether', 'Aldehyde', 'epoxide']


def makeTrajectory(rng, atoms, steps, shape):
    """Atoms in a harmonic cage that jitter and wander, so that bonds form and break all the time."""
    n = len(atoms)
    home = rng.normal(size=(n, 3)) * (0.55 * n ** (1 / 3)) * shape['spread']
    xyz = home.copy()
    frames = []
    for step in range(steps):
        if step % shape['slow'] == 0:
            xyz = xyz + rng.normal(size=(n, 3)) * shape['jump'] - 0.02 * (xyz - home)
            if step > steps / 2:
                xyz = xyz * shape['growth']
        frames.append(xyz + rng.normal(size=(n, 3)) * shape['noise'])
    return frames


def writeMol(path, atoms, frames, rng, style):
    with open(path, 'w', newline='') as file:
        end = '\r\n' if style == 'crlf' else '\n'
        for number, xyz in enumerate(frames):
            file.write(f'{len(atoms)}{end} BOMD INFORMATION {number}{end}')
            for atom, (x, y, z) in zip(atoms, xyz):
                if style == 'wide':
                    file.write(f'  {atom:<2}{x:13.5E}{y:13.5E}{z:13.5E}{end}')
                elif style == 'glued':
                    file.write(f'  {atom:<2} {x - 5000:11.6f}{y - 5000:11.5f}{z - 5000:11.5f}{end}')
                else:
                    file.write(f'  {atom:<2} {x:12.6f}{y:12.6f}{z:12.6f}{0.1:12.6f}{-0.2:12.6f}{0.3:12.6f}{1.5:12.6f}{end}')
        if style == 'incomplete':
            file.write(f'{len(atoms)}{end} BOMD INFORMATION{end}  {atoms[0]:<2}     0.100000    0.200000    0.300000{end}')


def normalise(path):
    with open(path, 'rb') as file:
        text = file.read().decode()
    text = re.sub(r'"breakdown": (null|"[^"]*")', '"breakdown": 0', text)
    if path.endswith('run_summary.json'):
        # Compared as text, so the order of the keys and the way numbers are written count too
        text = re.sub(r'"git": [^}]*?"python": (null|"[^"]*")', '"git": 0', text)
    else:
        text = re.sub(r'"git": [^}]*?"python": (null|"[^"]*")', '"git": 0', text, flags=re.S)
    return re.sub(r'"created": "[^"]*"', '"created": 0', text)


def listFiles(folder):
    found = []
    for base, _, names in os.walk(folder):
        for name in names:
            path = os.path.relpath(os.path.join(base, name), folder)
            if not path.endswith('.mol') and 'plots' not in path:
                found.append(path)
    return sorted(found)


def main():
    binary, source = os.path.abspath(sys.argv[1]), sys.argv[2]
    folders = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    sys.path.insert(0, source)
    import warnings
    import matplotlib
    matplotlib.use('Agg')
    warnings.simplefilter('ignore')
    from click.testing import CliRunner
    from breakdown.generate_charts_stats import GenerateChartsStats
    from breakdown.main import main_group
    GenerateChartsStats.createCharts = lambda self: None
    random.seed(seed)
    rng = np.random.default_rng(seed)
    base = tempfile.mkdtemp(prefix='breakdown_compare_')
    compared = {}
    lines = events = 0

    def both(mine, theirs, command, options):
        port = subprocess.run([binary, command, mine] + options, capture_output=True, text=True)
        python = CliRunner().invoke(main_group, [command, theirs] + options)
        if (port.returncode == 0) != (python.exit_code == 0):
            sys.exit(f'DIFFERENT EXIT {command} {options} {mine}\nport: {port.returncode} {port.stderr}{port.stdout}\n'
                     f'python: {python.exit_code} {python.output} {python.exception!r}')
        return port.returncode == 0

    def compare(mine, theirs):
        if listFiles(mine) != listFiles(theirs):
            sys.exit(f'DIFFERENT FILES {mine} {theirs}\n{set(listFiles(mine)) ^ set(listFiles(theirs))}')
        for path in listFiles(mine):
            a, b = normalise(os.path.join(mine, path)), normalise(os.path.join(theirs, path))
            if a != b:
                place = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                sys.exit(f'DIFFERENT {mine}/{path} {theirs}/{path} at {place}\nport:   {a[place - 150:place + 150]!r}\n'
                         f'python: {b[place - 150:place + 150]!r}')
            kind = 'log' if path.endswith('_log.txt') and 'full' not in path else os.path.splitext(path)[1] if \
                path.endswith('.xyz') else os.path.basename(path)
            compared[kind] = compared.get(kind, 0) + 1

    previous = None
    for index in range(folders):
        elements = random.choice(ELEMENT_SETS)
        atoms = [random.choice(elements) for _ in range(random.randint(2, 24))]
        mine, theirs = os.path.join(base, f'{index}_port'), os.path.join(base, f'{index}_python')
        os.mkdir(mine)
        for run in range(random.randint(1, 6)):
            shape = {'spread': random.choice([0.8, 1, 1.5]), 'slow': random.choice([1, 5, 20]),
                     'jump': random.choice([0.01, 0.05, 0.2]), 'noise': random.choice([0.0, 0.02, 0.1]),
                     'growth': random.choice([1, 1, 1.02])}
            frames = makeTrajectory(rng, atoms, random.randint(1, 260), shape)
            style = random.choice(['normal', 'normal', 'wide', 'glued', 'crlf', 'incomplete'])
            writeMol(f'{mine}/run é{run}.mol' if index % 7 == 0 else f'{mine}/run{run}.mol', atoms, frames, rng, style)
        shutil.copytree(mine, theirs)
        options = []
        if random.random() < .4:
            options += ['-ml', str(random.randint(2, 12))]
        if random.random() < .3:
            options += ['-bd', str(random.choice([1.7, 2, 3.1])), '-fd', str(random.choice([1.2, 1.5, 1.8]))]
        if random.random() < .2:
            options += ['-e', 'C', '-e', 'H']
        both(mine, theirs, 'analysedemonfolder', options + ['-j', '1'])
        compare(mine, theirs)
        for name in listFiles(mine):
            with open(os.path.join(mine, name)) as file:
                text = file.read()
            lines += text.count('At step')
            events += len(re.findall('(Isomer|Fragment|Recomb)[a-z]+ [^c]', text))
        options = ['test', 'MOL']
        if random.random() < .6:
            options += ['-f', random.choice(GROUPS)]
        if random.random() < .3:
            options += ['-t', random.choice(['5', '0.00001', '2.5', '1e17']), '-lc', '3,2']
        if not both(mine, theirs, 'makechartsandstats', options):
            continue
        compare(mine, theirs)
        with open(f'{mine}/run_summary.json') as file:
            sections = json.load(file)['sections']
        states = list(sections['Automatically generated molecule names.'].values())
        largest = random.choice([[], ['--largest_fragment']])
        both(mine, theirs, 'extractframes', [random.choice(states[:4])] + largest)
        transitions = sections['Total number of transitions to an isomer from an isomer.']
        if transitions:
            state = random.choice(list(transitions))
            both(mine, theirs, 'extractframes', [state, '-f', random.choice(list(transitions[state])), '-b',
                                                 str(random.randint(0, 9)), '-a', str(random.randint(0, 30))] + largest)
        compare(mine, theirs)
        if previous:
            tables = []
            for own, other in ((mine, previous[0]), (theirs, previous[1])):
                arguments = ['matchstates', '-d', base, '-f', f'{os.path.basename(own)};{os.path.basename(other)}',
                             '-n', 'a, b;c', '-o', f'table_{len(tables)}'] + largest
                if own == mine:
                    output = subprocess.run([binary] + arguments, capture_output=True, text=True)
                    text = output.stdout + output.stderr
                else:
                    text = CliRunner().invoke(main_group, arguments).output
                with open(f'{base}/table_{len(tables)}/state_matches.csv', newline='') as file:
                    tables.append((text.replace('table_1', 'table_0'), file.read()))
            if tables[0] != tables[1]:
                sys.exit(f'DIFFERENT TABLES {mine}\n{tables[0][0][:1500]}\n{tables[1][0][:1500]}')
            compared['state_matches.csv'] = compared.get('state_matches.csv', 0) + 1
        previous = (mine, theirs)
    shutil.rmtree(base)
    print(f'{folders} folders are the same: {compared}, {lines} steps with {events} events')


if __name__ == '__main__':
    main()
