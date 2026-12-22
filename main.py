"""Campus single point positioning: from the raw .ubx file to the accuracy table.

Run:  python3 main.py
"""
from pathlib import Path

from gnss.analysis.accuracy import AccuracyAnalysis
from gnss.analysis.export import print_table, save_track
from gnss.config import BEST, KALMAN_EXPERIMENTS, SPP_EXPERIMENTS
from gnss.positioning.kalman import KalmanPositioner
from gnss.positioning.smoothing import HatchFilter
from gnss.positioning.spp import SppSolver
from gnss.ubx.recording import Recording

FOLDER = Path(__file__).parent


def main():
    # 1. Read the raw recording: measurements, orbits and the receiver's own track
    recording = Recording(FOLDER / "data" / "campus.ubx")
    epochs, navigation = recording.epochs, recording.navigation
    print(f"{len(epochs)} epochs, orbits for {len(navigation.ephemerides)} satellites")

    # 2. Weighted least squares with different settings
    results = {}
    for name, settings in SPP_EXPERIMENTS.items():
        print("running", name)
        results[name] = SppSolver(navigation, settings).solve_all(epochs)

    # 3. Carrier smoothing (Hatch filter), then least squares
    print("running hatch_smoothing")
    results["hatch_smoothing"] = SppSolver(navigation, BEST).solve_all(HatchFilter().smooth(epochs))

    # 4. Kalman filter
    for name, filter_settings in KALMAN_EXPERIMENTS.items():
        print("running", name)
        results[name] = KalmanPositioner(navigation, BEST, filter_settings).solve_all(epochs)

    # 5. Compare with the receiver's own track and save
    analysis = AccuracyAnalysis(recording.receiver_track, len(epochs))
    print_table({name: analysis.evaluate(solutions) for name, solutions in results.items()})
    for name, solutions in results.items():
        save_track(solutions, FOLDER / "results" / f"{name}.csv")
    print(f"\nTracks saved in {FOLDER / 'results'}")


if __name__ == "__main__":
    main()
