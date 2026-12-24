"""Compare our positions with the receiver's own track."""
from dataclasses import dataclass

import numpy as np

from gnss.corrections.coordinates import enu_rotation, geodetic_to_ecef


@dataclass
class Accuracy:
    solved: float               # percent of all epochs
    horizontal_median: float    # m
    horizontal_95: float        # m, 95 % of the errors are smaller
    vertical_95: float          # m


class AccuracyAnalysis:
    MAX_REFERENCE_ERROR = 3.0   # m, only compare where the receiver trusts itself

    def __init__(self, receiver_track, epoch_count, max_error=MAX_REFERENCE_ERROR):
        self.epoch_count = epoch_count
        self.reference = {round(f.tow): geodetic_to_ecef(np.radians(f.latitude), np.radians(f.longitude), f.height)
                          for f in receiver_track
                          if f.fix_type >= 3 and f.accuracy < max_error}
        start = next(f for f in receiver_track if f.fix_type >= 3)
        self.to_enu = enu_rotation(np.radians(start.latitude), np.radians(start.longitude))

    def horizontal_by_time(self, solutions):
        """Seconds (time of week) and horizontal difference (m)."""
        checked = [s.tow for s in solutions if round(s.tow) in self.reference]
        east, north, _ = self.errors(solutions).T
        return np.array(checked), np.hypot(east, north)

    def track(self, solutions):
        """East and North (m) from the first point of the receiver's own track."""
        origin = self.reference[min(self.reference)]
        ours = np.array([self.to_enu @ (s.position - origin) for s in solutions if round(s.tow) in self.reference])
        receiver = np.array([self.to_enu @ (self.reference[t] - origin) for t in sorted(self.reference)])
        return ours[:, :2], receiver[:, :2]

    def errors(self, solutions):
        """East, North, Up error (m) for every epoch that has a reference."""
        return np.array([self.to_enu @ (s.position - self.reference[round(s.tow)])
                         for s in solutions if round(s.tow) in self.reference])

    def evaluate(self, solutions):
        east, north, up = self.errors(solutions).T
        horizontal = np.hypot(east, north)
        return Accuracy(100 * len(solutions) / self.epoch_count, np.median(horizontal),
                        np.percentile(horizontal, 95), np.percentile(abs(up), 95))
