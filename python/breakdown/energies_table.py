from breakdown.engine import runEngine


class EnergiesTable:
    def __init__(self, folder):
        """Initialize the EnergiesTable with the folder."""
        self.folder = folder
        self.output = ''

    def processOutFiles(self):
        """Extract the DFTB electronic energies of all .out files in the folder into energies_table.csv."""
        self.output = runEngine('makeenergiestable', self.folder)

    def saveToCsv(self):
        """Tell where the table was saved, or that there were no energies."""
        print(self.output, end='')
