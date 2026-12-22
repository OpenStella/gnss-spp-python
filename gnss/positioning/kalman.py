"""Extended Kalman filter with pseudorange, Doppler and ZUPT (Chapter 11).

State (9): position x, y, z | velocity x, y, z | GPS clock | clock drift | BeiDou-GPS clock offset
"""
import numpy as np

from gnss.corrections.coordinates import ecef_to_geodetic, enu_rotation
from gnss.positioning.observation import ObservationModel
from gnss.positioning.solution import Solution
from gnss.positioning.spp import SppSolver
from gnss.positioning.stops import StopDetector

POSITION, VELOCITY = slice(0, 3), slice(3, 6)
CLOCK, DRIFT, OFFSET = 6, 7, 8


class ExtendedKalmanFilter:
    """The filter itself: only the matrices, no satellites."""

    def __init__(self, state, covariance, acceleration_noise):
        self.x, self.P, self.q = state, covariance, acceleration_noise

    def predict(self, dt):
        """Constant-velocity model: move the state forward by dt seconds."""
        F = np.eye(9)
        F[POSITION, VELOCITY] = np.eye(3) * dt
        F[CLOCK, DRIFT] = dt
        Q = np.zeros((9, 9))
        Q[POSITION, POSITION] = np.eye(3) * self.q * dt**3 / 3
        Q[POSITION, VELOCITY] = Q[VELOCITY, POSITION] = np.eye(3) * self.q * dt**2 / 2
        Q[VELOCITY, VELOCITY] = np.eye(3) * self.q * dt
        Q[CLOCK, CLOCK], Q[DRIFT, DRIFT], Q[OFFSET, OFFSET] = 1.0 * dt, 0.5 * dt, 1e-3 * dt
        self.x = F @ self.x
        self.P = F @ self.P @ F.T + Q

    def inside_gate(self, H, innovation, variance, gate):
        """True for each measurement that is less than `gate` sigma from the prediction."""
        expected = np.einsum("ij,jk,ik->i", H, self.P, H) + variance
        return innovation**2 / expected < gate**2

    def update(self, H, innovation, variance):
        """Correct the state with the measurements."""
        S = H @ self.P @ H.T + np.diag(variance)
        K = self.P @ H.T @ np.linalg.inv(S)                     # Kalman gain
        self.x = self.x + K @ innovation
        self.P = (np.eye(9) - K @ H) @ self.P
        self.P = (self.P + self.P.T) / 2                        # keep it symmetric

    def zero_velocity_update(self, noise):
        """ZUPT: tell the filter that the velocity is zero."""
        H = np.zeros((3, 9))
        H[:, VELOCITY] = np.eye(3)
        self.update(H, -self.x[VELOCITY], np.full(3, noise**2))


class KalmanPositioner:
    """Runs the filter over the whole walk."""

    MIN_MEASUREMENTS = 4

    def __init__(self, navigation, settings, filter_settings):
        self.navigation, self.settings, self.options = navigation, settings, filter_settings
        self.model = ObservationModel(navigation, settings)

    def solve_all(self, epochs):
        first, filter_ = self._start(epochs)
        still = self._find_stops(epochs)
        solutions, last_tow = [], epochs[first].tow
        for epoch, standing in list(zip(epochs, still))[first:]:
            filter_.predict(epoch.tow - last_tow)
            last_tow = epoch.tow
            used = self._use_satellites(filter_, epoch)
            if standing:
                filter_.zero_velocity_update(self.options.zupt_noise)
            solutions.append(self._solution(epoch, filter_, used, standing))
        return solutions

    def _start(self, epochs):
        """The first good SPP result starts the filter."""
        solver = SppSolver(self.navigation, self.settings)
        for k, epoch in enumerate(epochs):
            spp = solver.solve(epoch)
            if spp:
                break
        else:
            raise ValueError("no epoch could be solved, so the filter cannot start")
        state = np.zeros(9)
        state[POSITION] = spp.position
        state[CLOCK] = spp.clocks["G"]
        state[OFFSET] = spp.clocks.get("C", spp.clocks["G"]) - spp.clocks["G"]
        sigmas = np.array([10, 10, 10, 2, 2, 2, 10, 300, 5.0])
        return k, ExtendedKalmanFilter(state, np.diag(sigmas**2), self.options.acceleration_noise)

    def _find_stops(self, epochs):
        if not self.options.use_zupt:
            return [False] * len(epochs)
        return StopDetector(self.navigation, self.settings, self.options.stop_speed,
                            self.options.stop_seconds).detect(epochs)

    def _use_satellites(self, filter_, epoch):
        """Pseudorange and Doppler update. Returns the number of pseudoranges used."""
        states = self.model.satellite_states(epoch, with_velocity=True)
        sights = self.model.sights(states, filter_.x[POSITION], epoch.tow)
        rows = [self._pseudorange_row(s, filter_.x) for s in sights]
        if self.options.use_doppler:
            rows += [self._doppler_row(s, filter_.x) for s in sights]
        if not rows:
            return 0
        H, innovation, variance = (np.array(column) for column in zip(*rows))
        good = filter_.inside_gate(H, innovation, variance, self.options.gate)
        if good.sum() < self.MIN_MEASUREMENTS:
            return 0
        filter_.update(H[good], innovation[good], variance[good])
        return int(good[:len(sights)].sum())

    @staticmethod
    def _pseudorange_row(sight, x):
        """P = distance + receiver clock (+ BeiDou offset) - satellite clock + I + T"""
        beidou = 1.0 if sight.state.system == "C" else 0.0
        h = np.zeros(9)
        h[POSITION], h[CLOCK], h[OFFSET] = -sight.direction, 1.0, beidou
        predicted = sight.modelled_range + x[CLOCK] + beidou * x[OFFSET]
        return h, sight.state.pseudorange - predicted, sight.variance

    def _doppler_row(self, sight, x):
        """-wavelength * D = (satellite velocity - v) . direction + clock drifts"""
        h = np.zeros(9)
        h[VELOCITY], h[DRIFT] = -sight.direction, 1.0
        predicted = (sight.state.velocity - x[VELOCITY]) @ sight.direction + x[DRIFT] - sight.state.clock_drift
        return h, sight.state.range_rate - predicted, (self.options.doppler_noise / np.sin(sight.elevation))**2

    @staticmethod
    def _solution(epoch, filter_, used, standing):
        x = filter_.x
        lat, lon, _ = ecef_to_geodetic(x[POSITION])
        east, north, _ = enu_rotation(lat, lon) @ x[VELOCITY]
        return Solution(epoch.tow, x[POSITION].copy(), {"G": x[CLOCK], "C": x[CLOCK] + x[OFFSET]}, used,
                        speed=float(np.hypot(east, north)), standing_still=standing)
