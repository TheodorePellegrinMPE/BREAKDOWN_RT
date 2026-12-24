# BREAKDOWN in Rattle

The computing of [BREAKDOWN](https://github.com/TheodorePellegrinMPE/BREAKDOWN), written in
[Rattle](https://github.com/anthropics/rattle). It reads the same trajectories, takes the same commands and options,
and writes the same files as version 0.2.0 of the Python program, byte for byte, except for the version and the time
that the files record. Two commands are [only here](#commands-that-the-python-program-does-not-have). The README of the
Python program explains the method and the output.

Plots, drawings, flow charts, the HTML report and the start of deMon-Nano stay in Python (`python/breakdown`), since
Rattle has no matplotlib or RDKit. Those scripts call the program for everything else.

## Build

First get the Rattle compiler, x86-64 Linux only: clone its repository and run `rattle/bootstrap.sh`, which takes four
to six hours. `build.sh` looks for it in `../../rattle-toolchain/rattle`, and so do `MODULE.bazel` and `.bazelrc`, so
change the path there for `--proved` if it is elsewhere. The Rust compiler is enough for `--rust`.

```bash
./build.sh                # with the Rattle compiler in ../../rattle-toolchain/rattle, or name its folder
./build.sh --proved       # the same, with a proof of memory safety (needs Bazelisk; 7 minutes the first time)
./build.sh --rust         # with the Rust compiler
pip install -e .          # the `breakdown` command, only needed for plots, flow charts and the report
```

The sources are in the part of Rust that Rattle accepts, so both compilers take them. They use only the standard
library.

`--proved` makes Rattle check that the program has no undefined behaviour for any input, down to its machine code.
That is all it proves: the program can still stop with an error, and only the tests show that its results are those of
the Python program. Rattle is a research preview, and its `docs/THREAT_MODEL.md` lists what has to be trusted. A build
without `--proved` has no guarantee at all.

## Use

```bash
build/breakdown analysedemon FOLDER run1.mol
build/breakdown analysedemonfolder FOLDER -j 8
build/breakdown makechartsandstats FOLDER CHARTS NAME --num_carbons 6    # numbers only
breakdown makechartsandstats FOLDER CHARTS NAME --num_carbons 6          # and the plots
```

`build/breakdown --help` lists every option. The Python scripts use `build/breakdown`, or the program that the
environment variable `BREAKDOWN_ENGINE` names.

## Commands that the Python program does not have

### `bondsensitivity`: do the results depend on the bond distances?

```bash
breakdown bondsensitivity FOLDER                                     # break distances 2, 2.25, 2.5, 2.75 and 3 Å
breakdown bondsensitivity FOLDER --break_distances 2,2.5,3 --formation_distances 1.5,1.63,1.75
```

Repeats the analysis with every setting and compares it with the reference (`-fd 1.63 -bd 2.5`). It prints which results
change, and which runs end with other molecules. The logs in `FOLDER` stay as they are. In `FOLDER/bond_sensitivity`:

| File | What it is |
|---|---|
| `summary.csv` | Per setting: runs with each event, events, distinct structures, and agreement with the reference. |
| `final_molecules.csv` | Per final molecule: the number of runs that end with it, with every setting. |
| `runs.csv` | The same for each run, to find the ones that change. |
| `bond_sensitivity.pdf`, `.png` | The summary as a plot. |

A formation distance does not change bonds with S, Cl and other heavier elements if it is below the one from their
covalent radii (1.99 Å for C–S).

### `fragmentenergies`: where the energy goes when a molecule breaks

```bash
breakdown fragmentenergies FOLDER
```

Uses the velocities and charges in the `.mol` files. A dissociation is counted when two groups of atoms get more than 5 Å
apart (`--separation`) and never come closer again. From that step on, the energies are averaged over 100 steps
(`--window`), or fewer if a piece breaks again or the run ends. In `FOLDER/fragment_energies`:

| File | What it is |
|---|---|
| `events.csv` | Every dissociation: when the last bond broke, when the pieces were apart, and the energy release: the kinetic energy of the pieces moving away from each other. |
| `pieces.csv` | Every piece: charge, and kinetic energy of its translation, rotation and vibration. |
| `channels.csv`, `channel_pieces.csv` | The averages for each channel, such as `C13H10 -> C13H9 + H`. |
| `energy_release.pdf`, `.png` | The energy release of every dissociation, by channel. |

- `vibration_kinetic_eV` is only the kinetic part. The vibrational energy is about twice that, as for springs.
- `vibration_K` is the temperature that belongs to it when every vibration has kT/2 of kinetic energy. It shows how hot a
  piece is compared with others of another size. For small pieces it varies a lot from one event to the next.
- The charge is the sum of the atomic charges in the file. DFTB can spread a charge over pieces that are far apart, where
  a real one would be on one of them.
- The count can differ from the `Fragmentation` events in the logs, which only need a broken bond. The command says how
  often pieces met again, and how many runs ended before the pieces were apart.
- Every step is checked: a file whose velocities do not give the kinetic energy that deMon wrote is refused.

## Performance

`benchmark/performance.html` shows the times: 29 to 41 times faster than the Python program, about the same with
either compiler. Remake them with `tools/benchmark.py` and `tools/plot_performance.py`.
What makes it faster, apart from the compiled code:

- The file is read once as bytes. Lines with the usual fixed columns are converted eight digits at a time, all others
  go through a slower reader with the same results.
- Bonds are found with squared distances and a loop without branches over all pairs. A neighbour list was slower,
  since atoms move 0.2 to 0.3 Å between stored steps.
- SMILES strings are made once per bond pattern, and the canonical order is computed without RDKit objects.
- Only the current step is in memory: 11 MB in place of 240 to 350 MB.

## Tests

```bash
BREAKDOWN=build/breakdown python -m pytest tests/test_bugs.py tests/test_sensitivity_energies.py
PYTHONPATH=python python -m pytest tests/test_plot_bugs.py
python tests/compare_with_python.py build/breakdown BREAKDOWN/src 200    # random folders, both programs
```

The last one compares every file byte for byte and needs RDKit 2026.09.3, the version that `src/canon.rs` follows.
Other versions write some SMILES strings differently. `NOTICE` has the license of RDKit.
