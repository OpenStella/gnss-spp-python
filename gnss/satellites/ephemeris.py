"""Satellite position and clock from the broadcast orbit (Chapters 3 and 8.2)."""
from dataclasses import dataclass

import numpy as np

from gnss.constants import SPEED_OF_LIGHT

GRAVITY = {"G": 3.986005e14, "J": 3.986005e14,              # m^3/s^2
           "C": 3.986004418e14, "E": 3.986004418e14}
ROTATION = {"G": 7.2921151467e-5, "J": 7.2921151467e-5,     # rad/s
            "E": 7.2921151467e-5, "C": 7.292115e-5}
BEIDOU_TIME_OFFSET = 14.0                                   # BeiDou time = GPS time - 14 s


def seconds_between(t, t0):
    """t - t0 in seconds of week, also correct when a new week starts between them."""
    return (t - t0 + 302400) % 604800 - 302400


@dataclass
class Ephemeris:
    satellite: str
    health: int             # 0 = healthy
    accuracy: float         # broadcast accuracy (URA), m
    # clock
    toc: float
    af0: float
    af1: float
    af2: float
    tgd: float
    # orbit
    toe: float
    sqrt_a: float
    eccentricity: float
    m0: float
    delta_n: float
    omega: float
    omega0: float
    omega_dot: float
    i0: float
    i_dot: float
    cuc: float
    cus: float
    crc: float
    crs: float
    cic: float
    cis: float

    @property
    def system(self):
        return self.satellite[0]

    def system_time(self, tow):
        """GPS time of week -> the satellite's own system time."""
        return tow - BEIDOU_TIME_OFFSET if self.system == "C" else tow

    # ------------------------------------------------------------------ clock
    def clock_polynomial(self, tow):
        """Satellite clock error (s) without relativity, used to find the transmit time."""
        dt = seconds_between(self.system_time(tow), self.toc)
        dt -= self._polynomial(dt)
        return self._polynomial(dt)

    def _polynomial(self, dt):
        return self.af0 + self.af1 * dt + self.af2 * dt * dt

    # --------------------------------------------------------- position and clock
    def position_and_clock(self, tow):
        """ECEF position (m) and clock error (s) at the GPS transmit time tow."""
        t = self.system_time(tow)
        tk = seconds_between(t, self.toe)
        anomaly = self._eccentric_anomaly(tk)
        x, y, inclination = self._orbital_plane(anomaly, tk)
        position = self._to_ecef(x, y, inclination, tk)

        clock = self._polynomial(seconds_between(t, self.toc))
        relativity = (-2 * np.sqrt(GRAVITY[self.system]) / SPEED_OF_LIGHT**2
                      * self.eccentricity * self.sqrt_a * np.sin(anomaly))
        return position, clock + relativity - self.tgd

    def _eccentric_anomaly(self, tk):
        """Solve Kepler's equation E = M + e sin(E) by iteration."""
        mean_motion = np.sqrt(GRAVITY[self.system] / self.sqrt_a**6) + self.delta_n
        mean_anomaly = self.m0 + mean_motion * tk
        anomaly = mean_anomaly
        for _ in range(30):
            previous, anomaly = anomaly, mean_anomaly + self.eccentricity * np.sin(anomaly)
            if abs(anomaly - previous) < 1e-14:
                break
        return anomaly

    def _orbital_plane(self, anomaly, tk):
        """Position in the orbital plane, with the six harmonic corrections."""
        e = self.eccentricity
        true_anomaly = np.arctan2(np.sqrt(1 - e**2) * np.sin(anomaly), np.cos(anomaly) - e)
        phi = true_anomaly + self.omega
        s2, c2 = np.sin(2 * phi), np.cos(2 * phi)
        u = phi + self.cus * s2 + self.cuc * c2
        r = self.sqrt_a**2 * (1 - e * np.cos(anomaly)) + self.crs * s2 + self.crc * c2
        inclination = self.i0 + self.i_dot * tk + self.cis * s2 + self.cic * c2
        return r * np.cos(u), r * np.sin(u), inclination

    def _to_ecef(self, x, y, inclination, tk):
        """Rotate from the orbital plane to Earth-fixed coordinates (GPS, BeiDou MEO and IGSO)."""
        rate = ROTATION[self.system]
        node = self.omega0 + (self.omega_dot - rate) * tk - rate * self.toe
        return np.array([x * np.cos(node) - y * np.cos(inclination) * np.sin(node),
                         x * np.sin(node) + y * np.cos(inclination) * np.cos(node),
                         y * np.sin(inclination)])
