"""Write real MD geometries of a state, or of the steps around a transition, as .xyz files."""
import os
from breakdown.engine import EngineError, option, runEngine

FRAMES_FOLDER = 'frames'


class FrameExtractor:
    def __init__(self, folder, state, fromState=None, before=20, after=20, maxRuns=5, largestFragment=False,
                 outputFolder=None):
        """Initialize FrameExtractor.

        Args:
            folder (str): Folder with the .mol files, their run logs and full_log.txt.
            state (str): Name of the state, as in full_log.txt.
            fromState (str, optional): Write the transitions from this state into state instead of state alone.
            before (int): Steps before a transition to write, at most back to the start of the visit of fromState.
            after (int): Steps after a transition to write, at most to the end of the visit of state.
            maxRuns (int): Number of runs to take frames from, the runs are taken in file name order.
            largestFragment (bool): Only write the atoms of the largest fragment. For a transition, the atoms of the
                largest fragment at its first or at its last frame, so every frame has the same atoms.
            outputFolder (str, optional): Where to write, folder/frames by default.
        """
        self.folder = folder
        self.state = state
        self.fromState = fromState
        self.before = before
        self.after = after
        self.maxRuns = maxRuns
        self.largestFragment = largestFragment
        self.outputFolder = outputFolder or os.path.join(folder, FRAMES_FOLDER)

    def extract(self):
        """Write the frames.

        Returns:
            list: Paths of the files written.

        Raises:
            ValueError: Raised if the folder has no statistics or a state name is unknown.
        """
        try:
            output = runEngine('extractframes', self.folder, self.state, *option('from_state', self.fromState),
                               *option('before', self.before), *option('after', self.after),
                               *option('max_runs', self.maxRuns), *option('largest_fragment', self.largestFragment),
                               *option('output_dir', self.outputFolder))
        except EngineError as error:
            if str(error).startswith('No run with'):
                return []
            raise
        return [line.removeprefix('Wrote ') for line in output.splitlines()]
