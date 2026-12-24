import os
from breakdown.engine import option, runEngine
from breakdown.run_log import LOG_SUFFIX
from breakdown.run_settings import parseSettings


class AutoDetectIsomerization:
    def __init__(self, folder, fileName, moleculeSize=None, moleculeElements=None,
                 formationDistance=1.63, breakDistance=2.5, minLifetime=1):
        """Initialize AutoDetectIsomerization object.

        Args:
            folder (str): Path to folder with .mol file.
            fileName (str): Name of .mol file.
            moleculeSize (int or None): Number of atoms in starting molecule, if None
                it is read from the file.
            moleculeElements (list or None): Elements present in the starting molecule,
                if None they are read from the file.
            formationDistance (float): Distance in angstroms where a new bond will form.
            breakDistance (float): Distance in angstroms where a bond will dissociate.
            minLifetime (int): Number of steps a new molecule state has to last to be reported.
        """
        self.moleculeSize = moleculeSize
        self.moleculeElements = list(moleculeElements) if moleculeElements else None
        self.folder = folder
        self.fileName = fileName
        self.formationDistance = formationDistance
        self.breakDistance = breakDistance
        self.minLifetime = minLifetime

    def autoAnalyseFile(self):
        """Analyse data in a file, make a log file of SMILES strings at each step.
        Returns nothing if it is not a valid mol file.

        Returns:
            str or None: Path of the log file that was made, None if the file was skipped.
        """
        output = runEngine('analysedemon', self.folder, self.fileName, *option('molecule_size', self.moleculeSize),
                           *option('elements', self.moleculeElements),
                           *option('formation_distance', self.formationDistance),
                           *option('break_distance', self.breakDistance),
                           *option('min_lifetime', self.minLifetime))
        if output:
            print(output, end='')
            return None
        saveFile = os.path.join(self.folder, f'{os.path.splitext(self.fileName)[0]}{LOG_SUFFIX}')
        with open(saveFile) as file:
            settings = parseSettings(file.read(4096))
        self.moleculeSize = settings['molecule_size']
        self.moleculeElements = settings['elements']
        return saveFile
