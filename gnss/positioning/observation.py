"""Turn raw measurements into corrected observations. Shared by SPP and the Kalman filter."""
import math
from dataclasses import dataclass

import numpy as np

from gnss.constants import SPEED_OF_LIGHT, WAVELENGTH
from gnss.corrections.atmosphere import klobuchar, saastamoinen
from gnss.corrections.coordinates import azimuth_elevation, ecef_to_geodetic, sagnac


@dataclass
class SatelliteState:
    """One satellite at the moment it sent the signal."""
    name: str
    pseudorange: float              # m
    position: np.ndarray            # ECEF, m
    clock: float                    # m
    accuracy: float                 # m
    range_rate: float = math.nan    # from Doppler, m/s
    velocity: np.ndarray = None     # m/s
    clock_drift: float = 0.0        # m/s

    @property
    def system(self):
        return self.name[0]


@dataclass
class Sight:
    """The line from the receiver to one satellite, with the model corrections."""
    state: SatelliteState
    distance: float                 # m
    direction: np.ndarray           # unit vector, receiver -> satellite
    elevation: float                # rad
    ionosphere: float               # m
    troposphere: float              # m
    variance: float                 # of the pseudorange, m^2

    @property
    def modelled_range(self):
        """Pseudorange without the receiver clock."""
        return self.distance - self.state.clock + self.ionosphere + self.troposphere


class ObservationModel:
    def __init__(self, navigation, settings):
        self.navigation, self.settings = navigation, settings

    # ------------------------------------------------------- satellites
    def satellite_states(self, epoch, with_velocity=False):
        """Position and clock of every satellite that passes the settings."""
        states = []
        for name, m in sorted(epoch.satellites.items()):
            ephemeris = self._usable_ephemeris(name, m, epoch.tow)
            if ephemeris:
                states.append(self._state(name, m, ephemeris, epoch.tow, with_velocity))
        return states

    def _usable_ephemeris(self, name, measurement, tow):
        s = self.settings
        if name[0] not in s.systems or name in s.excluded or measurement.snr < s.snr_mask:
            return None
        return self.navigation.select(name, tow)

    @staticmethod
    def _state(name, m, ephemeris, tow, with_velocity):
        sent = tow - m.pseudorange / SPEED_OF_LIGHT             # remove the travel time
        sent -= ephemeris.clock_polynomial(sent)                # remove the satellite clock error
        position, clock = ephemeris.position_and_clock(sent)
        state = SatelliteState(name, m.pseudorange, position, clock * SPEED_OF_LIGHT, ephemeris.accuracy)
        if with_velocity:
            before, clock_before = ephemeris.position_and_clock(sent - 0.5)
            after, clock_after = ephemeris.position_and_clock(sent + 0.5)
            state.velocity = after - before
            state.clock_drift = (clock_after - clock_before) * SPEED_OF_LIGHT
            state.range_rate = -WAVELENGTH[name[0]] * m.doppler
        return state

    # ------------------------------------------------------- lines of sight
    def sights(self, states, receiver, tow):
        """Geometry and corrections for all satellites above the elevation mask."""
        if np.linalg.norm(receiver) < 1e6:                      # first guess is the Earth's centre
            return [self._rough_sight(s, receiver) for s in states]
        lat, lon, height = ecef_to_geodetic(receiver)
        sights = []
        for state in states:
            position = sagnac(state.position, receiver)
            azimuth, elevation = azimuth_elevation(receiver, position)
            if elevation < np.radians(self.settings.elevation_mask):
                continue
            iono = tropo = 0.0
            if self.settings.ionosphere:
                iono = klobuchar(tow, lat, lon, azimuth, elevation, self.navigation.ionosphere, state.system)
            if self.settings.troposphere:
                tropo = saastamoinen(lat, height, elevation)
            sights.append(self._sight(state, position, receiver, elevation, iono, tropo))
        return sights

    def _rough_sight(self, state, receiver):
        return self._sight(state, state.position, receiver, np.pi / 2, 0.0, 0.0)

    def _sight(self, state, position, receiver, elevation, iono, tropo):
        line = position - receiver
        distance = np.linalg.norm(line)
        variance = self.pseudorange_variance(elevation, iono, state.accuracy)
        return Sight(state, distance, line / distance, elevation, iono, tropo, variance)

    def pseudorange_variance(self, elevation, iono, accuracy):
        """Sum of all error sources (m^2). Low satellites get a large variance = small weight."""
        sin_el = np.sin(elevation)
        noise = 0.3**2 + (0.3 / sin_el)**2
        code_bias = 0.3**2
        iono_error = (0.5 * iono)**2 if self.settings.ionosphere else 5.0**2    # Klobuchar removes ~50 %
        tropo_error = (0.3 / (sin_el + 0.1))**2
        return noise + accuracy**2 + code_bias + iono_error + tropo_error
