"""Runs the Rattle program, which does all the computing. The Python code here only draws and reports.

The program is build/breakdown next to this folder, or the one that the environment variable BREAKDOWN_ENGINE names.
"""
import os
import subprocess
import warnings

DEFAULT_ENGINE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'build', 'breakdown')


class EngineError(ValueError):
    """The program stopped with an error."""


def runEngine(*arguments):
    """Run a command of the Rattle program, its warnings become Python warnings.

    Args:
        *arguments: Command and arguments, None is left out.

    Returns:
        str: What it printed.

    Raises:
        EngineError: Raised with its message if it stopped with an error.
    """
    engine = os.environ.get('BREAKDOWN_ENGINE') or os.path.normpath(DEFAULT_ENGINE)
    if not os.path.exists(engine):
        raise EngineError(f'{engine} does not exist, build it with ./build.sh first.')
    result = subprocess.run([engine] + [str(a) for a in arguments if a is not None], capture_output=True, text=True)
    errors = []
    for line in result.stderr.splitlines():
        if line.startswith('Warning: '):
            warnings.warn(line[len('Warning: '):])
        else:
            errors.append(line)
    if result.returncode:
        raise EngineError('\n'.join(errors).removeprefix('Error: ') or f'{engine} stopped ({result.returncode}).')
    return result.stdout


def option(name, value):
    """An option as a list of arguments, empty if the value is None, False or an empty list."""
    if value is None or value is False:
        return []
    if value is True:
        return [f'--{name}']
    if isinstance(value, (list, tuple)):
        return [f'--{name}={item}' for item in value]
    return [f'--{name}={value}']
