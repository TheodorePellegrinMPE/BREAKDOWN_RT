"""Kinetic energy release of each fragmentation channel, from the table that fragmentenergies writes."""
import csv
import os
import re
import statistics
from breakdown.plot_style import COLORS, newFigure, plotStyle, saveFigure

MAX_CHANNELS = 15


def formulaLabel(channel):
    """The channel with subscripts and a real arrow."""
    text = re.sub(r'(?<=[A-Za-z])(\d+)', r'$_{\1}$', channel)
    return text.replace('->', '→').replace('.', '·')


def plotEnergyRelease(folder):
    """One dot per dissociation and a line at the median, for the most common channels.

    Args:
        folder (str): Folder with events.csv, where the plot is saved too.

    Returns:
        str or None: Path of the pdf, None if nothing dissociated.
    """
    channels = {}
    with open(os.path.join(folder, 'events.csv'), newline='') as file:
        for row in csv.DictReader(file):
            channels.setdefault(row['channel'], []).append(float(row['energy_release_eV']))
    if not channels:
        return None
    shown = sorted(channels.items(), key=lambda item: (-len(item[1]), item[0]))[:MAX_CHANNELS]
    with plotStyle():
        fig, ax = newFigure('medium', 0.7 + 0.3 * len(shown))
        for place, (_, values) in enumerate(shown):
            values = sorted(values)
            # Neighbours are shifted up and down, so that equal values do not hide each other
            shift = [0.0 if len(values) < 4 else 0.12 * (i % 3 - 1) for i in range(len(values))]
            ax.scatter(values, [place + s for s in shift], s=14, color=COLORS[0], alpha=0.6, linewidth=0, zorder=3,
                       clip_on=False, label='One dissociation' if place == 0 else None)
            if len(values) > 1:
                middle = statistics.median(values)
                ax.plot([middle, middle], [place - 0.32, place + 0.32], color=COLORS[1], linewidth=1.8, zorder=4)
        if any(len(values) > 1 for _, values in shown):
            ax.plot([], [], color=COLORS[1], linewidth=1.8, label='Median')
        ax.set_yticks(range(len(shown)), [f'{formulaLabel(name)}  (n = {len(values)})' for name, values in shown])
        ax.set_ylim(len(shown) - 0.5, -0.5)
        ax.set_xlim(left=0)
        ax.grid(axis='x', color='#E5E5E5', linewidth=0.6)
        ax.set_xlabel('Energy released into the motion of the pieces (eV)')
        ax.legend(loc='lower right', bbox_to_anchor=(1, 1), ncols=2)
        if len(channels) > len(shown):
            ax.text(0, 1.02, f'{len(shown)} most common of {len(channels)} channels', transform=ax.transAxes,
                    fontsize=7, color='#555555')
        return saveFigure(fig, folder, 'energy_release')
