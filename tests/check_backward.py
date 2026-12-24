"""Check the backward pass: it must equal one big least-squares fit of all seconds together.

Run:  python3 tests/check_backward.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gnss.positioning.backward import backward_pass             # noqa: E402
from gnss.positioning.kalman import ExtendedKalmanFilter        # noqa: E402

SIZE, SECONDS, MEASUREMENTS, VARIANCE = 11, 12, 6, 0.7


def whitened(matrix, values, covariance):
    """Scale the equations so that every error has size 1."""
    scale = np.linalg.inv(np.linalg.cholesky(covariance))
    return scale @ matrix, scale @ values


def main():
    random = np.random.default_rng(1)
    H = random.normal(size=(SECONDS, MEASUREMENTS, SIZE))
    z = random.normal(size=(SECONDS, MEASUREMENTS))
    start, start_P, noise = random.normal(size=SIZE), np.eye(SIZE) * 4, np.eye(3)

    filter_, steps = ExtendedKalmanFilter(start, start_P, noise), []
    for k in range(SECONDS):
        filter_.predict(1.0)
        filter_.update(H[k], z[k] - H[k] @ filter_.x, np.full(MEASUREMENTS, VARIANCE))
        steps.append(filter_.step())
    ours = np.array(backward_pass(steps))

    F = steps[0].F
    Q = steps[0].predicted_P - F @ start_P @ F.T
    rows = []
    for k in range(SECONDS):
        now = np.zeros((SIZE, SIZE * SECONDS))
        now[:, SIZE * k:SIZE * (k + 1)] = np.eye(SIZE)
        if k == 0:
            rows.append(whitened(now, F @ start, steps[0].predicted_P))
        else:
            motion = now.copy()
            motion[:, SIZE * (k - 1):SIZE * k] = -F
            rows.append(whitened(motion, np.zeros(SIZE), Q))
        rows.append(whitened(H[k] @ now, z[k], np.eye(MEASUREMENTS) * VARIANCE))
    A, b = np.vstack([r[0] for r in rows]), np.concatenate([r[1] for r in rows])
    exact = np.linalg.lstsq(A, b, rcond=None)[0].reshape(SECONDS, SIZE)

    worst = abs(ours - exact).max()
    assert worst < 1e-9, worst
    print(f"OK: the backward pass equals the big least-squares fit (largest difference {worst:.0e})")


if __name__ == "__main__":
    main()
