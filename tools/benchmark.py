"""Times programs that analyse trajectories: python tools/benchmark.py SETUP.json RESULT.json

SETUP.json has:
  programs   name to the command before the arguments, such as ["build/breakdown"]
  files      folder with .mol files
  logs       folder with the run logs of many runs
  repeats    how often each measurement is done, the fastest counts
"""
import json
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import time


def measure(command, repeats):
    """Wall time and processor time in seconds of the fastest of several runs."""
    best = None
    for _ in range(repeats):
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        start = time.perf_counter()
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        wall = time.perf_counter() - start
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
        if best is None or wall < best[0]:
            best = (wall, cpu)
    return {'wall': best[0], 'cpu': best[1]}


def main():
    with open(sys.argv[1]) as file:
        setup = json.load(file)
    names = sorted(name for name in os.listdir(setup['files']) if name.endswith('.mol'))
    result = {'sizes': {name: os.path.getsize(os.path.join(setup['files'], name)) for name in names}, 'programs': {}}
    with tempfile.TemporaryDirectory() as folder:
        for name in names:
            os.symlink(os.path.realpath(os.path.join(setup['files'], name)), os.path.join(folder, name))
        logs = os.path.join(folder, 'logs')
        shutil.copytree(setup['logs'], logs)
        for program, command in setup['programs'].items():
            times = {'files': {}}
            for name in names:
                times['files'][name] = measure(command + ['analysedemon', folder, name], setup['repeats'])
            for jobs in setup['jobs']:
                times[f'folder_j{jobs}'] = measure(command + ['analysedemonfolder', folder, '-j', str(jobs)],
                                                   setup['repeats'])
            times['statistics'] = measure(command + ['makechartsandstats', logs, 'x', 'M'], setup['repeats'])
            result['programs'][program] = times
            print(program, {key: round(value['wall'], 4) for key, value in times.items() if key != 'files'},
                  'files', round(sum(value['wall'] for value in times['files'].values()), 4))
    with open(sys.argv[2], 'w') as file:
        json.dump(result, file, indent=1)


if __name__ == '__main__':
    main()
