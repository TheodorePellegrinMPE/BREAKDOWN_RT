"""How the results change with the bond distances, from the tables that bondsensitivity writes."""
import csv
import os
from breakdown.plot_style import COLORS, LINE_STYLES, newFigure, plotStyle, saveFigure

# Column of summary.csv and its label
CURVES = [('runs_with_isomerization', 'With an isomerization'), ('runs_with_fragmentation', 'With a fragmentation'),
          ('runs_ending_fragmented', 'Fragmented at the end'),
          ('runs_with_other_final_molecules', 'Other final molecules\nthan the reference')]


def plotSensitivity(folder):
    """Percentage of the runs with each outcome against the break distance, one panel per formation distance.

    Args:
        folder (str): Folder with summary.csv, where the plot is saved too.

    Returns:
        str or None: Path of the pdf, None if there is only one break distance.
    """
    with open(os.path.join(folder, 'summary.csv'), newline='') as file:
        rows = list(csv.DictReader(file))
    formations = sorted({float(row['formation_distance']) for row in rows})
    if len(rows) == len(formations):
        return None
    reference = next(row for row in rows if row['reference'] == 'yes')
    with plotStyle():
        fig, axes = newFigure(max(3.2, 2.3 * len(formations)), 2.6, ncols=len(formations), sharey=True, squeeze=False)
        for ax, formation in zip(axes[0], formations):
            own = [row for row in rows if float(row['formation_distance']) == formation]
            distances = [float(row['break_distance']) for row in own]
            for i, (column, label) in enumerate(CURVES):
                ax.plot(distances, [100 * int(row[column]) / int(row['runs']) for row in own], color=COLORS[i],
                        linestyle=LINE_STYLES[i], marker='osD^'[i], markersize=4, clip_on=False, label=label)
            if formation == float(reference['formation_distance']):
                ax.axvline(float(reference['break_distance']), color='#777777', linewidth=0.6, linestyle=(0, (2, 2)),
                           label='Reference')
            if len(formations) > 1:
                ax.set_title(f'Formation distance {formation:g} Å')
            ax.set_xlabel('Break distance (Å)')
            ax.set_xticks(distances)
            ax.set_ylim(0, 100)
        axes[0][0].set_ylabel(f"Runs (% of {reference['runs']})")
        # The panel with the reference has all labels
        ax = axes[0][formations.index(float(reference['formation_distance']))]
        handles, labels = ax.get_legend_handles_labels()
        axes[0][-1].legend(handles, labels, loc='center left', bbox_to_anchor=(1.04, 0.5))
        return saveFigure(fig, folder, 'bond_sensitivity')
