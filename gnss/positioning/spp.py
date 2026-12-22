"""Single point positioning by iterated weighted least squares (Chapter 7).

Unknowns: receiver position x, y, z and one receiver clock per satellite system.
"""
from dataclasses import dataclass

import numpy as np

from gnss.positioning.observation import ObservationModel
from gnss.positioning.solution import Solution, dilution_of_precision


@dataclass
class Fit:
    """Result of one least-squares adjustment."""
    unknowns: np.ndarray
    residuals: np.ndarray
    sights: list
    columns: list           # which unknowns were estimated

    @property
    def redundancy(self):
        return len(self.residuals) - len(self.columns)

    @property
    def chi_square(self):
        return sum(r**2 / s.variance for r, s in zip(self.residuals, self.sights))

    @property
    def rms(self):
        return np.sqrt(np.mean(self.residuals**2))

    def passes_test(self):
        """Chi-square test at 99.9 %: do the residuals agree with the expected errors?"""
        if self.redundancy <= 0:
            return self.redundancy == 0             # nothing left over to test with
        return self.chi_square <= chi_square_limit(self.redundancy)


def chi_square_limit(freedom, z=3.0902):
    """99.9 % limit of the chi-square distribution (Wilson-Hilferty approximation)."""
    return freedom * (1 - 2 / (9 * freedom) + z * np.sqrt(2 / (9 * freedom)))**3


class SppSolver:
    MAX_ITERATIONS, CONVERGED = 10, 1e-4            # m

    def __init__(self, navigation, settings):
        self.settings = settings
        self.model = ObservationModel(navigation, settings)
        self._start = np.zeros(3 + len(settings.systems))

    def solve_all(self, epochs):
        solutions = (self.solve(epoch) for epoch in epochs)
        return [s for s in solutions if s]

    def solve(self, epoch):
        """Position for one epoch, or None if there is no reliable solution."""
        states = self.model.satellite_states(epoch)
        fit, removed = self._least_squares(states, self._start, epoch.tow), ""
        if fit is None:
            return None
        if not fit.passes_test():
            if not self.settings.fault_exclusion:
                return None
            fit, removed = self._exclude_fault(states, fit, epoch.tow)
            if fit is None:
                return None
        dop = dilution_of_precision(fit.sights, fit.unknowns[:3])
        if dop["GDOP"] > self.settings.max_gdop:
            return None
        self._start = fit.unknowns                  # next epoch starts from here
        return self._solution(epoch, fit, dop, removed)

    # ------------------------------------------------------- least squares
    def _least_squares(self, states, start, tow):
        """Repeat: linearise around the current position, solve, move, until it stops moving."""
        unknowns = start.copy()
        for _ in range(self.MAX_ITERATIONS):
            sights = self.model.sights(states, unknowns[:3], tow)
            if not sights:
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
        return Fit(unknowns, misfit - design @ step, sights, columns)

    def _linearise(self, sights, unknowns):
        """Design matrix H, misfit (measured - predicted) and weights."""
        design = np.zeros((len(sights), len(unknowns)))
        misfit = np.zeros(len(sights))
        for row, sight in enumerate(sights):
            clock = 3 + self.settings.systems.index(sight.state.system)
            design[row, :3] = -sight.direction
            design[row, clock] = 1.0
            misfit[row] = sight.state.pseudorange - (sight.modelled_range + unknowns[clock])
        if self.settings.weighted:
            weights = np.array([1 / s.variance for s in sights])
        else:
            weights = np.ones(len(sights))
        return design, misfit, weights

    @staticmethod
    def _solve_normal_equations(H, v, w):
        """dx = (H' W H)^-1 H' W v"""
        return np.linalg.solve(H.T @ (w[:, None] * H), H.T @ (w * v))

    # ------------------------------------------------------- fault exclusion
    def _exclude_fault(self, states, fit, tow):
        """RAIM: leave out one satellite at a time and keep the best fit that passes the test.

        At least one spare satellite must remain. Without it every fit is perfect, so the test
        cannot tell which satellite was wrong.
        """
        best, removed = None, ""
        for suspect in [s.state.name for s in fit.sights]:
            others = [s for s in states if s.name != suspect]
            trial = self._least_squares(others, fit.unknowns, tow)
            if trial is None or trial.redundancy < 1 or not trial.passes_test():
                continue
            if best is None or trial.rms < best.rms:
                best, removed = trial, suspect
        return best, removed

    def _solution(self, epoch, fit, dop, removed):
        clocks = {self.settings.systems[c - 3]: fit.unknowns[c] for c in fit.columns[3:]}
        return Solution(epoch.tow, fit.unknowns[:3].copy(), clocks, len(fit.sights), dop, removed)
