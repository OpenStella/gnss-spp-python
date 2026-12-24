"""Why are we wrong, and how far can we trust our numbers?

The ideas come from our teammate's analysis; the calculation is our own.
"""
import numpy as np

from gnss.corrections.coordinates import enu_rotation

STOP = (291754, 291796)                         # GPS time of week, 17:02:16 to 17:02:58: we stood still
REFERENCE_LIMITS = (3, 5, 10, np.inf)           # m, the receiver's own accuracy estimate


class QualityAnalysis:
    def __init__(self, receiver_track, geometry):
        """`geometry` = least-squares solutions, for PDOP and the mean C/N0 of the satellites used."""
        self.fixes = {round(f.tow): f for f in receiver_track if f.fix_type >= 3}
        self.geometry = {round(s.tow): s for s in geometry}

    def causes(self, differences):
        """Mean C/N0, PDOP and horizontal difference of every compared second."""
        rows = [(self.geometry[round(t)].signal, self.geometry[round(t)].dop["PDOP"], d)
                for t, d in zip(*differences) if round(t) in self.geometry]
        return np.array(rows).T

    def limits_by_reference(self, tow, differences):
        """[(limit, seconds, 95 % value)] when we trust the receiver up to different limits."""
        accuracy = np.array([self.fixes[round(t)].accuracy for t in tow])
        return [(limit, int((accuracy < limit).sum()), np.percentile(differences[accuracy < limit], 95))
                for limit in REFERENCE_LIMITS]

    @staticmethod
    def standing_still(solutions):
        """East, North, Up (m) around the mean position while we stood still. Needs no reference."""
        points = np.array([s.position for s in solutions if STOP[0] <= round(s.tow) <= STOP[1]])
        lat, lon, _ = solutions[0].geodetic
        return (points - points.mean(axis=0)) @ enu_rotation(np.radians(lat), np.radians(lon)).T


def print_quality(causes, limits, still):
    signal, pdop, difference = causes
    print("\nlink between the difference and its possible causes (correlation r, final method)")
    print(f"  signal strength {np.corrcoef(signal, difference)[0, 1]:+.2f}"
          f"   geometry (PDOP) {np.corrcoef(pdop, difference)[0, 1]:+.2f}   largest PDOP {pdop.max():.1f}")
    print("95 % value if we compare the seconds where the receiver reports an error below ...")
    for limit, seconds, value in limits:
        print(f"  {'any value' if np.isinf(limit) else f'{limit} m':10}{seconds:6} seconds{value:8.2f} m")
    print("standard deviation while standing still, East / North / Up")
    for name, enu in still.items():
        print(f"  {name:32}" + " / ".join(f"{v:.2f}" for v in enu.std(axis=0, ddof=1)) + " m")
