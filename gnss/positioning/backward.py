"""Backward pass after the Kalman filter: the Rauch-Tung-Striebel (RTS) smoother.

The filter only knows the past. After the walk we also know the future, so we go back from the
last second to the first and correct every state with what came later. No new measurements.
"""
from dataclasses import dataclass

import numpy as np


@dataclass
class FilterStep:
    """What the forward filter knew in one second."""
    F: np.ndarray               # motion model from the second before
    predicted_x: np.ndarray     # before the measurements
    predicted_P: np.ndarray
    x: np.ndarray               # after the measurements
    P: np.ndarray


def backward_pass(steps):
    """Returns the improved state of every second, in the order of time."""
    x = steps[-1].x                                             # the last second has no future
    states = [x]
    for now, after in zip(steps[-2::-1], steps[:0:-1]):
        C = np.linalg.solve(after.predicted_P, after.F @ now.P).T   # how much the future counts
        x = now.x + C @ (x - after.predicted_x)
        states.append(x)
    return states[::-1]
