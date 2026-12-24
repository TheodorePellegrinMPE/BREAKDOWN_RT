import json
import os
from breakdown.auto_detect_utils import countAtoms, orderElements
from breakdown.isomer_frag_pie_chart import IsomerFragPieChart
from breakdown.fragments_pie_chart import FragmentsPieChart
from breakdown.fragments_bar_chart import FragmensBarChart
from breakdown.dissociation_time_chart import DissociationTimeChart
from breakdown.coordinates_file_maker import CoordinatesFileMaker
from breakdown.auto_detect_utils import getFragmentNames
from breakdown.engine import option, runEngine
from breakdown.event_survival_chart import EVENT_NAMES, EventSurvivalChart
from breakdown.isomer_drawer import IsomerDrawer
from breakdown.run_log import iterSteps, listRunLogs
from breakdown.run_summary import loadBlock

CHART_DATA_FILE = 'chart_data.json'


class ChartRun:
    """What the charts need of a run, from chart_data.json.

    Attributes:
        final (list): Chemical formulas present at the end.
        isomerized (bool): Whether the run had any isomerization.
        fragmentedAtEnd (bool): Whether the last step is in more than one piece.
        visits (list): (SMILES string, number of steps) of the states the run went through, in order.
    """
    def __init__(self, record, smiles):
        self.name = record['name']
        self.final = record['final']
        self.isomerized = record['isomerized']
        self.fragmentedAtEnd = record['fragmentedAtEnd']
        self.visits = [(smiles[state], count) for state, count in record['visits']]


def inferMoleculeFromLogs(folder):
    """Get the number of carbons and the elements of the starting molecule from the
    first step of the first log in a folder.

    Args:
        folder (str): Path to folder with _log.txt files.

    Returns:
        Tuple[int, list]: Number of carbon atoms and list of element symbols, C and H first.

    Raises:
        ValueError: Raised if no log with a first step is found.
    """
    for logName in listRunLogs(folder):
        with open(f'{folder}/{logName}') as file:
            for _, _, smiles in iterSteps(file):
                counts = {}
                for fragment in smiles.split('.'):
                    for element, count in countAtoms(fragment).items():
                        counts[element] = counts.get(element, 0) + count
                return counts.get('C', 0), orderElements(counts)
    raise ValueError(f'No _log.txt files with steps found in {folder}.')


class GenerateChartsStats:
    def __init__(self, folder, chartName, moleculeName, numCarbons, moleculeElements,
                 functionalGroup, drawIsomers, makeCoordinates, legendCarbons=None,
                 timePerStepFs=5.0):
        """Initialize the GenerateChartsStats class.

        Args:
            folder (str): Path to folder with log.txt files.
            chartName (str): Name to be used in the 3 plots, such as the molecule
                name, a suffix to specify which plot will be appended onto this name.
            moleculeName (str): Name of the molecule.
            numCarbons (int): Number of carbon atoms in the starting molecule.
            moleculeElements (list): Elements present in the starting molecule.
            functionalGroup (str or None): Original functional group to track.
            drawIsomers (bool): Draw every isomer.
            makeCoordinates (bool): Make a coordinates file for every isomer.
            legendCarbons (list, optional): Carbon counts to show in the dissociation legend.
            timePerStepFs (float): Simulated time between steps of the logs, in femtoseconds.
        """
        self.moleculeElements = moleculeElements
        self.folder = folder
        self.chartName = chartName
        self.moleculeName = moleculeName
        self.isoFragPieChart = IsomerFragPieChart(chartName, folder)
        self.fragmentPieChart = FragmentsPieChart(chartName, folder)
        self.fragmentBarChart = FragmensBarChart(chartName, folder)
        self.disTimeChart = DissociationTimeChart(chartName, folder, numCarbons, legendCarbons,
                                                  timePerStepFs=timePerStepFs,
                                                  heteroatoms=[e for e in moleculeElements if e not in ('C', 'H')])
        self.timePerStepFs = timePerStepFs
        self.numCarbons = numCarbons
        self.legendCarbons = legendCarbons
        self.drawIsomers = drawIsomers
        self.makeCoordinates = makeCoordinates
        self.functionalGroup = functionalGroup

    def autoAnalyseInFolder(self):
        """Makes full_log.txt and run_summary.json from the logs of the folder, and plots the statistics."""
        if not listRunLogs(self.folder):
            print(f'No _log.txt files found in {self.folder}.')
            return
        runEngine('makechartsandstats', self.folder, self.chartName, self.moleculeName,
                  f'--num_carbons={self.numCarbons}', f'--elements={",".join(self.moleculeElements)}',
                  *option('func_group', self.functionalGroup),
                  *([f'--legend_carbons={",".join(map(str, self.legendCarbons))}'] if self.legendCarbons else []),
                  f'--time_per_step_fs={self.timePerStepFs}', *option('draw', self.drawIsomers),
                  *option('coordinates', self.makeCoordinates), '--chart_data')
        dataPath = f'{self.folder}/{CHART_DATA_FILE}'
        with open(dataPath) as file:
            data = json.load(file)
        os.remove(dataPath)
        self.runs = [ChartRun(record, data['smiles']) for record in data['runs']]
        isomerNames = loadBlock(self.folder, 'isomerNames')
        if self.drawIsomers:
            self.makeAllMoleculeDrawings(isomerNames)
        if self.makeCoordinates:
            self.makeAllIsomerCoordinates(isomerNames)
        self.createCharts()

    def makeAllMoleculeDrawings(self, isomerNames):
        """Make drawings of all molecules.

        Args:
            isomerNames (dict): SMILES string to state name.
        """
        isomerDrawer = IsomerDrawer(f'{self.folder}/drawings')
        for smiles, name in isomerNames.items():
            try:
                isomerDrawer.drawAndSaveSmiles(smiles, name)
            except Exception as e:
                print(f'Error drawing {name}: {e}')

    def makeAllIsomerCoordinates(self, isomerNames):
        """Generate force-field coordinates for the fragments of all states and save them to files.

        Args:
            isomerNames (dict): SMILES string to state name.
        """
        fileMaker = CoordinatesFileMaker(f'{self.folder}/coordinates')
        for smiles, name in isomerNames.items():
            for fragment, fragmentName in zip(*getFragmentNames(smiles, name)):
                fileMaker.makeXYZForSmiles(fragment, fragmentName)

    def createEventSurvivalChart(self):
        """Plot the time to the first change, isomerization and fragmentation across the runs."""
        firstEvents = loadBlock(self.folder, 'firstEvents')
        chart = EventSurvivalChart(self.chartName, f'{self.folder}/plots')
        for event in ('anyChange', 'isomerization', 'fragmentation'):
            chart.addCurve(EVENT_NAMES[event], firstEvents, event, self.timePerStepFs)
        chart.createPlot()

    def createCharts(self):
        """Run method to make and save the plots from each chart object.
        """
        for run in self.runs:
            for chart in (self.disTimeChart, self.isoFragPieChart, self.fragmentBarChart, self.fragmentPieChart):
                chart.addRun(run)
        self.isoFragPieChart.createIsomerFragPieChart()
        self.fragmentBarChart.createFragmentsBarChart()
        self.fragmentPieChart.createFragmentsPieChart()
        self.disTimeChart.createDissociationTimeChart()
        self.createEventSurvivalChart()
