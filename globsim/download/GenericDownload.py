import numpy as np
import tomlkit
import logging

from os import path, makedirs
from abc import ABC, abstractmethod

from globsim.meteorology import pressure_from_elevation

logger = logging.getLogger(__name__)


def select_pressure_levels(levels: list, min_elev: float, max_elev: float) -> "list[float]":
    """Select available levels in hPa for an elevation range in metres."""
    # Pressure decreases with height. Use the same 55 hPa margin as ERA5 and MERRA.
    min_pressure = pressure_from_elevation(max_elev) - 55
    max_pressure = pressure_from_elevation(min_elev) + 55
    return [level for level in levels if min_pressure <= level <= max_pressure]


class GenericDownload(ABC):
    """
    Generic functionality for download classes
    """
    REANALYSIS: str = ''
    retry_delay_min = 0.5
    
    def __init__(self, pfile):
        # read parameter file
        self.pfile = pfile
        with open(self.pfile) as FILE:
            config = tomlkit.parse(FILE.read())
            self.par = par = config['download']

        self._set_elevation(par)
        self._set_area(par)
        self._check_area(par)

        self.variables = par['variables']

    @abstractmethod
    def retrieve(self):
        raise NotImplementedError("This method must be implemented by a subclass.")

    def _check_area(self, par):
        if (par['bbN'] < par['bbS']) or (par['bbE'] < par['bbW']):
            raise ValueError("Bounding box is invalid: {}".format(self.area))

        if (np.abs(par['bbN'] - par['bbS']) < 1.5) or (np.abs(par['bbE'] - par['bbW']) < 1.5):
            raise ValueError("Download area is too small to conduct interpolation.")

    def _set_area(self, par):
        logger.info(f"Bounding box: {par['bbS']} (S) to {par['bbN']} (N) and {par['bbW']} (W) to {par['bbE']} (E)")
        self.area = {'north': par['bbN'],
                     'south': par['bbS'],
                     'west': par['bbW'],
                     'east': par['bbE']}

    def _set_elevation(self, par):
        self.elevation = {'min': par['ele_min'],
                          'max': par['ele_max']}

    def _set_input_directory(self, name):
        self.directory = path.join(self.par['project_directory'], name)
        if not path.isdir(self.directory):
            makedirs(self.directory)
        
        if self.par.get("output_directory") is not None:
            self.output_directory = self.par.get("output_directory")
            if not path.isdir(self.output_directory):
                makedirs(self.output_directory)
        else:
            self.output_directory = self.directory

    @staticmethod
    def getPressureLevels(elevations: list, min, max):
        """Format pressure levels as a slash-separated string, retaining legacy keywords."""
        levels = select_pressure_levels(elevations, min, max)
        return '/'.join(map(str, levels))
