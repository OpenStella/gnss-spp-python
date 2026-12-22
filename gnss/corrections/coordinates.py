"""Coordinate systems (Chapter 2): ECEF, latitude/longitude/height and East-North-Up."""
import numpy as np

from gnss.constants import EARTH_ROTATION, SPEED_OF_LIGHT

SEMI_MAJOR, FLATTENING = 6378137.0, 1 / 298.257223563       # WGS-84
E2 = FLATTENING * (2 - FLATTENING)


def ecef_to_geodetic(position):
    """ECEF (m) -> latitude, longitude (rad), height above the ellipsoid (m)."""
    x, y, z = position
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - E2))
    for _ in range(10):
        n = SEMI_MAJOR / np.sqrt(1 - E2 * np.sin(lat)**2)
        height = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1 - E2 * n / (n + height)))
    n = SEMI_MAJOR / np.sqrt(1 - E2 * np.sin(lat)**2)
    return lat, np.arctan2(y, x), p / np.cos(lat) - n


def geodetic_to_ecef(lat, lon, height):
    n = SEMI_MAJOR / np.sqrt(1 - E2 * np.sin(lat)**2)
    return np.array([(n + height) * np.cos(lat) * np.cos(lon),
                     (n + height) * np.cos(lat) * np.sin(lon),
                     (n * (1 - E2) + height) * np.sin(lat)])


def enu_rotation(lat, lon):
    """Rotation matrix from ECEF to local East, North, Up."""
    sl, cl, sp, cp = np.sin(lon), np.cos(lon), np.sin(lat), np.cos(lat)
    return np.array([[-sl, cl, 0],
                     [-sp * cl, -sp * sl, cp],
                     [cp * cl, cp * sl, sp]])


def azimuth_elevation(receiver, satellite):
    """Direction of the satellite seen from the receiver (rad)."""
    lat, lon, _ = ecef_to_geodetic(receiver)
    e, n, u = enu_rotation(lat, lon) @ (satellite - receiver)
    return np.arctan2(e, n) % (2 * np.pi), np.arcsin(u / np.sqrt(e * e + n * n + u * u))


def sagnac(satellite, receiver):
    """Turn the satellite position by the Earth's rotation while the signal travels."""
    angle = EARTH_ROTATION * np.linalg.norm(satellite - receiver) / SPEED_OF_LIGHT
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]]) @ satellite
