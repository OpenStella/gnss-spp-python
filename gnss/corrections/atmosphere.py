"""Atmosphere models (Chapter 8): Klobuchar and Saastamoinen."""
import numpy as np

from gnss.constants import FREQUENCY, SPEED_OF_LIGHT


def klobuchar(tow, lat, lon, azimuth, elevation, coefficients, system):
    """Ionosphere delay (m), from the 8 coefficients broadcast by GPS."""
    alpha, beta = coefficients
    psi = 0.0137 / (elevation / np.pi + 0.11) - 0.022                   # Earth angle, semicircles
    lat_i = np.clip(lat / np.pi + psi * np.cos(azimuth), -0.416, 0.416)
    lon_i = lon / np.pi + psi * np.sin(azimuth) / np.cos(lat_i * np.pi)
    lat_m = lat_i + 0.064 * np.cos((lon_i - 1.617) * np.pi)             # geomagnetic latitude
    local_time = (43200 * lon_i + tow) % 86400
    slant = 1 + 16 * (0.53 - elevation / np.pi)**3
    amplitude = max(0.0, sum(a * lat_m**k for k, a in enumerate(alpha)))
    period = max(72000.0, sum(b * lat_m**k for k, b in enumerate(beta)))
    x = 2 * np.pi * (local_time - 50400) / period                       # peak at 14:00
    day_part = amplitude * (1 - x**2 / 2 + x**4 / 24) if abs(x) < 1.57 else 0.0
    delay_l1 = SPEED_OF_LIGHT * slant * (5e-9 + day_part)
    return delay_l1 * (FREQUENCY["G"] / FREQUENCY[system])**2           # the delay grows as 1/f^2


def saastamoinen(lat, height, elevation, humidity=0.7):
    """Troposphere delay (m) for a standard atmosphere."""
    if not -100 <= height <= 1e4:
        return 0.0
    height = max(height, 0.0)
    pressure = 1013.25 * (1 - 2.2557e-5 * height)**5.2568
    temperature = 15.0 - 6.5e-3 * height + 273.16
    vapour = 6.108 * humidity * np.exp((17.15 * temperature - 4684.0) / (temperature - 38.45))
    dry = 0.0022768 * pressure / (1 - 0.00266 * np.cos(2 * lat) - 0.00028 * height / 1e3)
    wet = 0.002277 * (1255.0 / temperature + 0.05) * vapour
    return (dry + wet) / np.sin(elevation)
