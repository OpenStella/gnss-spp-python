"""Extended Kalman filter with pseudorange, Doppler and ZUPT (Chapter 11).

State (11): position x, y, z | velocity x, y, z | GPS clock | clock drift |
            clock offset to GPS of QZSS, Galileo and BeiDou
"""
from dataclasses import replace

import numpy as np

from gnss.constants import EARTH_ROTATION, SPEED_OF_LIGHT
from gnss.corrections.coordinates import ecef_to_geodetic, enu_rotation
from gnss.positioning.backward import FilterStep, backward_pass
from gnss.positioning.observation import ObservationModel
from gnss.positioning.solution import Solution
from gnss.positioning.stops import StopDetector

POSITION, VELOCITY = slice(0, 3), slice(3, 6)
CLOCK, DRIFT, FIRST_OFFSET = 6, 7, 8


class ExtendedKalmanFilter:
    """The filter itself: only the matrices, no satellites."""

    def __init__(self, state, covariance, acceleration_noise):
        self.x, self.P, self.q = state, covariance, acceleration_noise
        self.size = len(state)

    def predict(self, dt):
        """Constant-velocity model: move the state forward by dt seconds."""
        F = np.eye(self.size)
        F[POSITION, VELOCITY] = np.eye(3) * dt
        F[CLOCK, DRIFT] = dt
        Q = np.eye(self.size) * 1e-4 * dt                       # clock offsets hardly change
        Q[POSITION, POSITION] = self.q * dt**3 / 3
        Q[POSITION, VELOCITY] = Q[VELOCITY, POSITION] = self.q * dt**2 / 2
        Q[VELOCITY, VELOCITY] = self.q * dt
        Q[CLOCK, CLOCK] = Q[DRIFT, DRIFT] = dt
        self.x = F @ self.x
        self.P = F @ self.P @ F.T + Q
        self.prediction = F, self.x, self.P                     # kept for the backward pass

    def step(self):
        """Prediction and result of this second, for the backward pass."""
        return FilterStep(*self.prediction, self.x, self.P)

    def inside_gate(self, H, innovation, variance, gate):
        """True for each measurement that is less than `gate` sigma from the prediction."""
        expected = np.einsum("ij,jk,ik->i", H, self.P, H) + variance
        return innovation**2 < gate**2 * expected

    def update(self, H, innovation, variance):
        """Correct the state with the measurements."""
        R = np.diag(variance)
        K = self.P @ H.T @ np.linalg.inv(H @ self.P @ H.T + R)  # Kalman gain
        self.x = self.x + K @ innovation
        M = np.eye(self.size) - K @ H
        self.P = M @ self.P @ M.T + K @ R @ K.T                 # this form stays symmetric

    def zero_velocity_update(self, noise):
        """ZUPT: tell the filter that the velocity is zero."""
        H = np.zeros((3, self.size))
        H[:, VELOCITY] = np.eye(3)
        self.update(H, -self.x[VELOCITY], np.full(3, noise**2))


class KalmanPositioner:
    """Runs the filter over the whole walk. It starts from the first good WLS position."""

    MIN_START_SATELLITES = 8
    START_SIGMA = [10] * 3 + [2] * 3 + [10, 50]         # m, m/s, clock m, drift m/s
    OFFSET_SIGMA = 10                                   # m
    START_DRIFT = 110.0                                 # m/s, typical for this receiver clock

    def __init__(self, navigation, settings, filter_settings):
        self.options = filter_settings
        self.others = [s for s in settings.systems if s != "G"]
        self.scale = settings.test_scale                # campus errors are larger than expected
        self.model = ObservationModel(navigation, replace(settings, snr_mask=filter_settings.snr_mask))
        self.stops = StopDetector(navigation, settings, filter_settings.stop_speed, filter_settings.stop_seconds)

    def solve_all(self, epochs, wls):
        """`wls` = the weighted least squares solutions of the same epochs."""
        first = next(s for s in wls if s.satellites >= self.MIN_START_SATELLITES)
        still = self.stops.detect(epochs, wls) if self.options.use_zupt else set()
        filter_, last_tow, seconds, steps = self._start(first), first.tow, [], []
        for epoch in (e for e in epochs if e.tow >= first.tow):
            filter_.predict(epoch.tow - last_tow)
            last_tow = epoch.tow
            used = self._use_satellites(filter_, epoch)
            standing = round(epoch.tow) in still
            if standing:
                filter_.zero_velocity_update(self.options.zupt_noise)
            seconds.append((epoch, used, standing))
            steps.append(filter_.step())
        states = backward_pass(steps) if self.options.use_backward else [step.x for step in steps]
        return [self._solution(epoch, x, used, standing) for x, (epoch, used, standing) in zip(states, seconds)]

    def _start(self, wls):
        gps = wls.clocks["G"]
        offsets = [wls.clocks.get(s, gps) - gps for s in self.others]
        state = np.r_[wls.position, np.zeros(3), gps, self.START_DRIFT, offsets]
        sigma = np.array(self.START_SIGMA + [self.OFFSET_SIGMA] * len(offsets), dtype=float)
        lat, lon, _ = ecef_to_geodetic(wls.position)
        to_enu = enu_rotation(lat, lon)
        walking = to_enu.T @ np.diag([1.0, 1.0, 0.1]) @ to_enu  # speed changes less up and down
        return ExtendedKalmanFilter(state, np.diag(sigma**2), walking)

    def _use_satellites(self, filter_, epoch):
        """Pseudorange and Doppler update. Returns the number of satellites offered."""
        states = self.model.satellite_states(epoch, with_velocity=True)
        sights = self.model.sights(states, filter_.x[POSITION], epoch.tow)
        rows = [self._pseudorange_row(s, filter_.x) for s in sights]
        if self.options.use_doppler:
            rows += [self._doppler_row(s, filter_.x) for s in sights]
        if rows:
            H, innovation, variance = (np.array(column) for column in zip(*rows))
            good = filter_.inside_gate(H, innovation, variance, self.options.gate)
            if good.any():
                filter_.update(H[good], innovation[good], variance[good])
        return len(sights)

    def _pseudorange_row(self, sight, x):
        """P = distance + receiver clock (+ offset of the system) - satellite clock + I + T"""
        h = np.zeros(len(x))
        h[POSITION], h[CLOCK] = -sight.direction, 1.0
        predicted = sight.modelled_range + x[CLOCK]
        if sight.state.system in self.others:
            offset = FIRST_OFFSET + self.others.index(sight.state.system)
            h[offset] = 1.0
            predicted += x[offset]
        return h, sight.state.pseudorange - predicted, self.scale * sight.variance

    @staticmethod
    def _doppler_row(sight, x):
        """-wavelength * D = (satellite velocity - v) . direction + clock drifts"""
        h = np.zeros(len(x))
        h[VELOCITY], h[DRIFT] = -sight.direction, 1.0
        turn = EARTH_ROTATION * sight.modelled_range / SPEED_OF_LIGHT       # Sagnac, as for the position
        vx, vy, vz = sight.state.velocity
        velocity = np.array([vx + turn * vy, vy - turn * vx, vz])
        predicted = (velocity - x[VELOCITY]) @ sight.direction + x[DRIFT] - sight.state.clock_drift
        return h, sight.state.range_rate - predicted, 0.03**2 + 30 * 10**(-sight.state.snr / 10)

    def _solution(self, epoch, x, used, standing):
        lat, lon, _ = ecef_to_geodetic(x[POSITION])
        east, north, _ = enu_rotation(lat, lon) @ x[VELOCITY]
        clocks = {"G": x[CLOCK]} | {s: x[CLOCK] + x[FIRST_OFFSET + k] for k, s in enumerate(self.others)}
        return Solution(epoch.tow, x[POSITION].copy(), clocks, used,
                        speed=float(np.hypot(east, north)), standing_still=standing)
