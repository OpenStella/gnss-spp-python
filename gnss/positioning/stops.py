"""Find the moments when we stood still, from Doppler only (Chapter 11.3)."""
import numpy as np

from gnss.corrections.coordinates import ecef_to_geodetic, enu_rotation
from gnss.positioning.observation import ObservationModel
from gnss.positioning.spp import SppSolver


class StopDetector:
    MIN_SATELLITES, MAX_RMS = 5, 1.0            # rms in m/s

    def __init__(self, navigation, settings, stop_speed, stop_seconds):
        self.model = ObservationModel(navigation, settings)
        self.solver = SppSolver(navigation, settings)
        self.stop_speed, self.stop_seconds = stop_speed, stop_seconds

    def detect(self, epochs):
        """One True/False per epoch."""
        slow = [self._is_slow(epoch) for epoch in epochs]
        return self._long_runs(slow)

    def _is_slow(self, epoch):
        solution = self.solver.solve(epoch)
        if solution is None:
            return False
        states = self.model.satellite_states(epoch, with_velocity=True)
        velocity = self._doppler_velocity(self.model.sights(states, solution.position, epoch.tow))
        if velocity is None:
            return False
        lat, lon, _ = ecef_to_geodetic(solution.position)
        east, north, _ = enu_rotation(lat, lon) @ velocity
        return np.hypot(east, north) < self.stop_speed

    def _doppler_velocity(self, sights):
        """Least-squares velocity of one epoch, or None if the Dopplers disagree."""
        if len(sights) < self.MIN_SATELLITES:
            return None
        design = np.array([np.r_[-s.direction, 1.0] for s in sights])
        rates = np.array([s.state.range_rate - s.state.velocity @ s.direction + s.state.clock_drift
                          for s in sights])
        solution = np.linalg.lstsq(design, rates, rcond=None)[0]
        rms = np.sqrt(np.mean((rates - design @ solution)**2))
        return solution[:3] if rms <= self.MAX_RMS else None

    def _long_runs(self, slow):
        """Keep only stops that last at least stop_seconds."""
        still, start = [False] * len(slow), None
        for k, value in enumerate(slow + [False]):
            if value and start is None:
                start = k
            elif not value and start is not None:
                if k - start >= self.stop_seconds:
                    still[start:k] = [True] * (k - start)
                start = None
        return still
