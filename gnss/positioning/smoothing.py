"""Carrier-smoothed pseudorange, the Hatch filter (Chapter 10.1).

    Ps(n) = P(n)/n + (n-1)/n * [Ps(n-1) + wavelength * (phase(n) - phase(n-1))]
"""
from dataclasses import dataclass, replace

import numpy as np

from gnss.constants import WAVELENGTH


@dataclass
class _History:
    time: int
    phase: float
    smoothed: float
    count: int


class HatchFilter:
    def __init__(self, max_epochs=100, max_jump=15.0):
        self.max_epochs = max_epochs    # limited, because the ionosphere moves code and phase apart
        self.max_jump = max_jump        # m, restart if code and phase disagree more than this
        self._history = {}

    def smooth(self, epochs):
        return [replace(epoch, satellites={name: self._smooth_one(name, m, round(epoch.tow))
                                           for name, m in epoch.satellites.items()})
                for epoch in epochs]

    def _smooth_one(self, name, m, time):
        if np.isnan(m.phase):
            self._history.pop(name, None)
            return m
        smoothed, count = m.pseudorange, 1
        old = self._history.get(name)
        if old and time - old.time == 1 and not m.slip:
            predicted = old.smoothed + WAVELENGTH[name[0]] * (m.phase - old.phase)
            if abs(m.pseudorange - predicted) < self.max_jump:
                count = min(old.count + 1, self.max_epochs)
                smoothed = m.pseudorange / count + (count - 1) / count * predicted
        self._history[name] = _History(time, m.phase, smoothed, count)
        return replace(m, pseudorange=smoothed)
