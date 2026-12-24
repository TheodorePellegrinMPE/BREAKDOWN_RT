"""Bugs that once were in the flow charts and the oxygen fate charts. Graphviz itself is not needed.

    PYTHONPATH=python python -m pytest tests/test_plot_bugs.py
"""
from types import SimpleNamespace
import matplotlib
matplotlib.use('Agg')
import pytest
from graphviz import Digraph
from breakdown.fragments_bar_chart import FragmensBarChart
from breakdown.molecule_transition_graph import MoleculeTransitionGraph
from breakdown.oxygen_fate_pie_chart import OxygenFatePieChart

NAMES = {'CCCC': 'M_A1', 'CCC.C': 'M_B1', 'CC.CC': 'M_C1', 'Cl.Cl.Cl.Cl': 'M_A2'}
TRANSITIONS = {'M_B1': {'M_A1': 5}, 'M_C1': {'M_B1': 3, 'M_A1': 1}, 'M_A1': {'M_B1': 2}, 'M_A2': {'M_C1': 1}}
TIMES = {'M_A1': 100, 'M_B1': 90, 'M_C1': 80, 'M_A2': 70}


def makeGraph(folder, numStates=4):
    return MoleculeTransitionGraph(str(folder), NAMES, TRANSITIONS, TIMES, TRANSITIONS, 'M_A1', numStates, 5, 5, 20, [])


@pytest.mark.parametrize('group, endings, changed', [
    ('ketone_2', {'ketone_2': 5, 'ketone / ketone': 3, 'ketone': 2, 'other': 1}, 3),
    ('Ketone_2', {'Ketone_2': 5, 'ketone / ketone / ketone': 3}, 3),
    ('ketone', {'ketone': 5, 'ketone / ketone': 3}, 3),
])
def testOxygenFate(group, endings, changed):
    chart = OxygenFatePieChart('x', 'x')
    chart.processFateData('A', group, endings)
    assert chart.dataSeries[0]['totalDissociated'] == changed
    assert chart.dataSeries[0]['totalRuns'] == sum(endings.values())


def testChlorineIsNotCarbon(tmp_path):
    assert makeGraph(tmp_path).countCSubstrings('M_A2') == 0
    assert makeGraph(tmp_path).countCSubstrings('M_C1') == 2


def testFlowCharts(tmp_path, monkeypatch):
    drawings = tmp_path / 'drawings'
    drawings.mkdir()
    for name in TIMES:
        (drawings / f'{name}.png').touch()
    sources = {}
    monkeypatch.setattr(Digraph, 'render', lambda self, path: sources.__setitem__(path.rsplit('/', 1)[1], self.source))
    results = []
    for _ in range(20):
        sources.clear()
        makeGraph(tmp_path).makeTransitionGraph()
        visited = (tmp_path / 'visited_states.txt').read_text()
        makeGraph(tmp_path).makeDirectTransitionGraph()
        results.append((dict(sources), visited))
    assert all(result == results[0] for result in results)
    assert results[0][1].split() == ['M_A1', 'M_B1', 'C', 'M_C1', 'CC', 'M_A2', 'Cl']
    assert len(sources) == 6
    for source in sources.values():
        assert source.index('shape=box') < source.index('[label=')


def testBarChartCountsRuns(tmp_path):
    chart = FragmensBarChart('x', str(tmp_path))
    for final in (['C13H10', 'CO', 'CO'], ['C14H10O', 'CO']):
        chart.addRun(SimpleNamespace(final=final))
    assert chart.fragmentCounts == {'C13H10': 1, 'CO': 2, 'C14H10O': 1}
