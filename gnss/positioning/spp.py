"""Single point positioning by iterated weighted least squares (Chapter 7).

Unknowns: receiver position x, y, z and one receiver clock per satellite system.
"""
from dataclasses import dataclass

import numpy as np

from gnss.positioning.observation import EARTH_RADIUS, ObservationModel
from gnss.positioning.solution import Solution, dilution_of_precision


@dataclass
class Fit:
    """Result of one least-squares adjustment."""
    unknowns: np.ndarray
    residuals: np.ndarray
    sights: list
    columns: list           # which unknowns were estimated
    design: np.ndarray      # geometry matrix H

    @property
    def redundancy(self):
        return len(self.residuals) - len(self.columns)

    @property
    def chi_square(self):
        return sum(r**2 / s.variance for r, s in zip(self.residuals, self.sights))

    def passes_test(self, scale):
        """Chi-square test at 99.9 %: do the residuals agree with the expected errors?"""
        if self.redundancy < 2:
            return True                             # too few spare satellites to find a fault
        return self.chi_square <= scale * chi_square_limit(self.redundancy)


def chi_square_limit(freedom, z=3.0902):
    """99.9 % limit of the chi-square distribution (Wilson-Hilferty approximation)."""
    return freedom * (1 - 2 / (9 * freedom) + z * np.sqrt(2 / (9 * freedom)))**3


class SppSolver:
    MAX_ITERATIONS, CONVERGED = 12, 1e-3            # m
    MAX_EXCLUDED = 3                                # satellites per epoch

    def __init__(self, navigation, settings):
        self.settings = settings
        self.model = ObservationModel(navigation, settings)
        self._start = np.zeros(3 + len(settings.systems))       # the Earth's centre

    def solve_all(self, epochs):
        solutions = (self.solve(epoch) for epoch in epochs)
        return [s for s in solutions if s]

    def solve(self, epoch):
        """Position for one epoch, or None if there is no solution."""
        states = self.model.satellite_states(epoch)
        fit, removed = self._least_squares(states, self._start, epoch.tow), []
        if fit is None or abs(np.linalg.norm(fit.unknowns[:3]) - EARTH_RADIUS) > 5e4:
            return None
        if self.settings.fault_exclusion:
            fit, removed = self._exclude_faults(states, fit, epoch.tow)
        self._start = fit.unknowns                  # next epoch starts from here
        return self._solution(epoch, fit, removed)

    # ------------------------------------------------------- least squares
    def _least_squares(self, states, start, tow):
        """Repeat: linearise around the current position, solve, move, until it stops moving."""
        unknowns = start.copy()
        for _ in range(self.MAX_ITERATIONS):
            sights = self.model.sights(states, unknowns[:3], tow)
            if len(sights) < 4:
                return None
            design, misfit, weights = self._linearise(sights, unknowns)
            columns = [c for c in range(design.shape[1]) if design[:, c].any()]     # skip unseen systems
            if len(sights) < len(columns):
                return None
            design = design[:, columns]
            step = self._solve_normal_equations(design, misfit, weights)
            unknowns[columns] += step
            if np.linalg.norm(step) < self.CONVERGED:
                break
        return Fit(unknowns, misfit - design @ step, sights, columns, design)

    def _linearise(self, sights, unknowns):
        """Design matrix H, misfit (measured - predicted) and weights."""
        design = np.zeros((len(sights), len(unknowns)))
        misfit = np.zeros(len(sights))
        for row, sight in enumerate(sights):
            clock = 3 + self.settings.systems.index(self._clock_system(sight.state.system))
            design[row, :3] = -sight.direction
            design[row, clock] = 1.0
            misfit[row] = sight.state.pseudorange - (sight.modelled_range + unknowns[clock])
        return design, misfit, np.array([1 / s.variance for s in sights])

    def _clock_system(self, system):
        """Every system has its own clock offset. Bug 2 gave QZSS the clock of GPS."""
        return "G" if system == "J" and self.settings.qzss_uses_gps_clock else system

    @staticmethod
    def _solve_normal_equations(H, v, w):
        """dx = (H' W H)^-1 H' W v"""
        return np.linalg.solve(H.T @ (w[:, None] * H), H.T @ (w * v))

    # ------------------------------------------------------- fault exclusion
    def _exclude_faults(self, states, fit, tow):
        """RAIM: while the test fails, remove the satellite whose absence helps the most."""
        removed = []
        while not fit.passes_test(self.settings.test_scale) and len(removed) < self.MAX_EXCLUDED:
            trials = []
            for suspect in [s.state.name for s in fit.sights]:
                others = [s for s in states if s.name != suspect]
                trial = self._least_squares(others, fit.unknowns, tow)
                if trial and trial.redundancy >= 1:         # one spare satellite must remain
                    trials.append((trial.chi_square, suspect, others, trial))
            if not trials:
                break
            _, suspect, states, fit = min(trials, key=lambda t: t[0])
            removed.append(suspect)
        return fit, removed

    def _solution(self, epoch, fit, removed):
        clocks = {self.settings.systems[c - 3]: fit.unknowns[c] for c in fit.columns[3:]}
        return Solution(epoch.tow, fit.unknowns[:3].copy(), clocks, len(fit.sights),
                        dilution_of_precision(fit), " ".join(removed),
                        used=tuple(s.state.name for s in fit.sights),
                        signal=float(np.mean([s.state.snr for s in fit.sights])))
