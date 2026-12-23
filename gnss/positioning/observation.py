"""Turn raw measurements into corrected observations. Shared by SPP and the Kalman filter."""
import math
from dataclasses import dataclass

import numpy as np

from gnss.constants import SPEED_OF_LIGHT, WAVELENGTH
from gnss.corrections.atmosphere import klobuchar, saastamoinen
from gnss.corrections.coordinates import azimuth_elevation, ecef_to_geodetic, sagnac

SHORTEST, LONGEST = 1.9e7, 4.3e7        # m, possible distances to a satellite (range check)
EARTH_RADIUS = 6.375e6                  # m


@dataclass
class SatelliteState:
    """One satellite at the moment it sent the signal."""
    name: str
    pseudorange: float              # m
    position: np.ndarray            # ECEF, m
    clock: float                    # m
    accuracy: float                 # m
    snr: float                      # dB-Hz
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
        possible = SHORTEST < measurement.pseudorange < LONGEST
        if name[0] not in s.systems or not possible or measurement.snr < s.snr_mask:
            return None
        return self.navigation.select(name, tow)

    @staticmethod
    def _state(name, m, ephemeris, tow, with_velocity):
        sent = tow - m.pseudorange / SPEED_OF_LIGHT             # remove the travel time
        sent -= ephemeris.clock_polynomial(sent)                # remove the satellite clock error
        position, clock = ephemeris.position_and_clock(sent)
        state = SatelliteState(name, m.pseudorange, position, clock * SPEED_OF_LIGHT,
                               ephemeris.accuracy, m.snr)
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
        if abs(np.linalg.norm(receiver) - EARTH_RADIUS) > 5e4:  # not near the ground yet (first guess)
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
        variance = self.pseudorange_variance(state, elevation, iono)
        return Sight(state, distance, line / distance, elevation, iono, tropo, variance)

    def pseudorange_variance(self, state, elevation, iono):
        """Expected error of one pseudorange (m^2). Large variance = small weight."""
        kind = self.settings.weights
        if kind == "equal":
            return 1.0
        if kind == "elevation":                                 # low satellites count less
            return 0.3**2 + (0.3 / np.sin(elevation))**2
        if kind == "signal":                                    # weak signals count less (SIGMA-epsilon)
            return 0.3**2 + 1e4 * 10**(-state.snr / 10)
        return self._rtklib_variance(state, elevation, iono)

    @staticmethod
    def _rtklib_variance(state, elevation, iono):
        """The error model of RTKLIB, only used to compare our code with RTKLIB."""
        noise = 0.9**2 * (1 + 1 / np.sin(elevation))
        code_bias = 0.3**2
        orbit = rtklib_orbit_error(state.system, state.accuracy)**2
        return noise + code_bias + orbit + (0.5 * iono)**2 + (0.3 / (np.sin(elevation) + 0.1))**2


def rtklib_orbit_error(system, accuracy):
    """RTKLIB replaces the broadcast accuracy by the upper limit of its class (m)."""
    if system == "E":
        return accuracy if accuracy > 0 else 3.12
    broadcast = [2.0, 2.8, 4.0, 5.7, 8.0, 11.3, 16.0, 32.0, 64.0, 128.0]
    limits = [2.4, 3.4, 4.85, 6.85, 9.65, 13.65, 24.0, 48.0, 96.0, 192.0]
    return limits[min(range(10), key=lambda k: abs(broadcast[k] - accuracy))]
