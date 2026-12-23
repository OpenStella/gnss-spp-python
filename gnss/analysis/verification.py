"""Compare our positions with RTKLIB: is our program correct? (slides "8. Verify code" and A10)"""
import numpy as np

from gnss.corrections.coordinates import ecef_to_geodetic, enu_rotation


def read_rtklib(path):
    """{second: ECEF position} from an RTKLIB .pos file with x, y, z."""
    rows = (line.split() for line in path.read_text().splitlines() if line and line[0] != "%")
    return {round(float(row[1])): np.array(row[2:5], dtype=float) for row in rows}


def horizontal_distances(solutions, rtklib):
    """d = sqrt((E1 - E2)^2 + (N1 - N2)^2) in metres, for every second that both programs solved."""
    distances = []
    for s in solutions:
        if round(s.tow) in rtklib:
            lat, lon, _ = ecef_to_geodetic(s.position)
            east, north, _ = enu_rotation(lat, lon) @ (s.position - rtklib[round(s.tow)])
            distances.append(np.hypot(east, north))
    return np.array(distances)


def print_check(name, d):
    print(f"{name:18}{len(d):6} s   95 % within {np.percentile(d, 95):7.3f} m   below 1 mm {np.mean(d < 0.001):4.0%}"
          f"   below 1 cm {np.mean(d < 0.01):4.0%}   largest {d.max():.3f} m")
