"""The result of one epoch, the same for every method."""
from dataclasses import dataclass, field

import numpy as np

from gnss.corrections.coordinates import ecef_to_geodetic, enu_rotation


@dataclass
class Solution:
    tow: float
    position: np.ndarray                        # ECEF, m
    clocks: dict                                # receiver clock per system, m
    satellites: int
    dop: dict = field(default_factory=dict)     # PDOP, HDOP, VDOP
    removed: str = ""                           # satellites removed by RAIM
    speed: float = float("nan")                 # m/s, Kalman filter only
    standing_still: bool = False
    used: tuple = ()                            # names of the satellites
    signal: float = float("nan")                # mean C/N0 of the satellites, dB-Hz

    @property
    def geodetic(self):
        lat, lon, height = ecef_to_geodetic(self.position)
        return np.degrees(lat), np.degrees(lon), height


def dilution_of_precision(fit):
    """How the satellite geometry multiplies the range errors (Chapter 7.5)."""
    lat, lon, _ = ecef_to_geodetic(fit.unknowns[:3])
    to_enu = enu_rotation(lat, lon)
    position_part = np.linalg.inv(fit.design.T @ fit.design)[:3, :3]
    e, n, u = np.diag(to_enu @ position_part @ to_enu.T)
    return {"PDOP": np.sqrt(e + n + u), "HDOP": np.sqrt(e + n), "VDOP": np.sqrt(u)}
