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
    dop: dict = field(default_factory=dict)     # GDOP, PDOP, HDOP, VDOP, TDOP
    removed: str = ""                           # satellite removed by RAIM
    speed: float = float("nan")                 # m/s, Kalman filter only
    standing_still: bool = False

    @property
    def geodetic(self):
        lat, lon, height = ecef_to_geodetic(self.position)
        return np.degrees(lat), np.degrees(lon), height


def dilution_of_precision(sights, receiver):
    """How the satellite geometry multiplies the range errors (Chapter 7.5)."""
    lat, lon, _ = ecef_to_geodetic(receiver)
    directions = np.array([s.direction for s in sights]) @ enu_rotation(lat, lon).T
    geometry = np.column_stack([-directions, np.ones(len(sights))])
    e, n, u, t = np.diag(np.linalg.inv(geometry.T @ geometry))
    return {"GDOP": np.sqrt(e + n + u + t), "PDOP": np.sqrt(e + n + u),
            "HDOP": np.sqrt(e + n), "VDOP": np.sqrt(u), "TDOP": np.sqrt(t)}
