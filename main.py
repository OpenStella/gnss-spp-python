"""Campus single point positioning: from the raw .ubx file to the results on the slides.

Run:  python3 main.py
"""
from pathlib import Path

from gnss.analysis.accuracy import AccuracyAnalysis
from gnss.analysis.export import print_table, save_track
from gnss.analysis.plots import Plotter
from gnss.analysis.quality import QualityAnalysis, print_quality
from gnss.analysis.statistics import MeasurementStatistics, count_removed, print_checks
from gnss.analysis.verification import horizontal_distances, print_check, read_rtklib
from gnss.config import FINAL_WLS, KALMAN_EXPERIMENTS, RTKLIB_EXPERIMENTS, SPP_EXPERIMENTS
from gnss.positioning.kalman import KalmanPositioner
from gnss.positioning.smoothing import HatchFilter
from gnss.positioning.spp import SppSolver
from gnss.ubx.recording import Recording

FOLDER = Path(__file__).parent
# result name -> text in the improvement plot
IMPROVEMENT_STEPS = {
    "gps_only": "GPS only",
    "four_systems": "+ 3 more satellite systems",
    "signal_weights": "+ C/N₀ weights",
    "signal_weights_raim": "+ RAIM",
    "kalman_doppler": "Kalman filter + Doppler",
    "final": "+ C/N₀ mask, 30 dB-Hz",
}

# the same for the plot of the 43 seconds when we stood still
STANDING_STILL = {"signal_weights_raim": "Least squares + RAIM", "kalman_pseudorange": "Kalman filter, distances only",
                  "final": "Final method"}


def main():
    # 1. Read the raw recording: measurements, orbits and the receiver's own track
    recording = Recording(FOLDER / "data" / "campus.ubx", FOLDER / "data" / "galileo_qzss.nav")
    epochs, navigation = recording.epochs, recording.navigation
    statistics = MeasurementStatistics(epochs)
    statistics.print_table()

    # 2. Weighted least squares with different settings (SPP_EXPERIMENTS in gnss/config.py):
    #      gps_only              GPS satellites only
    #      four_systems          + BeiDou, Galileo and QZSS
    #      equal_weights         ordinary least squares: every satellite has the same weight
    #      elevation_weights     low satellites count less
    #      signal_weights        weak signals (C/N0) count less
    #      signal_weights_raim   signal_weights + RAIM, which removes faulty satellites
    results = {}        # {experiment name: list of solutions, one per solved epoch}
    for name, settings in SPP_EXPERIMENTS.items():
        print("running", name)
        results[name] = SppSolver(navigation, settings).solve_all(epochs)
    wls = results["signal_weights_raim"]

    # 3. Carrier smoothing (Hatch filter), then least squares
    print("running hatch_smoothing")
    results["hatch_smoothing"] = SppSolver(navigation, FINAL_WLS).solve_all(HatchFilter().smooth(epochs))

    # 4. Kalman filter, started by least squares. "final" is our final method
    for name, filter_settings in KALMAN_EXPERIMENTS.items():
        print("running", name)
        results[name] = KalmanPositioner(navigation, FINAL_WLS, filter_settings).solve_all(epochs, wls)

    # 5. Which measurements did the checks remove?
    checked = results["signal_weights"]
    print_checks(statistics.count, count_removed(epochs, navigation, checked, FINAL_WLS.elevation_mask))

    # 6. Is our program correct? Same settings as RTKLIB, then compare the positions
    print("\nour position and RTKLIB's position")
    rtklib = read_rtklib(FOLDER / "tests" / "reference" / "rtklib_4systems.pos")
    distances = {}
    for name, settings in RTKLIB_EXPERIMENTS.items():
        distances[name] = horizontal_distances(SppSolver(navigation, settings).solve_all(epochs), rtklib)
        print_check(name, distances[name])

    # 7. Compare with the receiver's own track and save
    analysis = AccuracyAnalysis(recording.receiver_track, len(epochs))
    accuracies = {name: analysis.evaluate(solutions) for name, solutions in results.items()}
    print_table(accuracies)
    (FOLDER / "results").mkdir(exist_ok=True)
    for name, solutions in results.items():
        save_track(solutions, FOLDER / "results" / f"{name}.csv")

    # 8. Why are we wrong, and how far can we trust the numbers?
    quality = QualityAnalysis(recording.receiver_track, wls)
    differences = analysis.horizontal_by_time(results["final"])
    causes = quality.causes(differences)
    every_fix = AccuracyAnalysis(recording.receiver_track, len(epochs), max_error=float("inf"))
    limits = quality.limits_by_reference(*every_fix.horizontal_by_time(results["final"]))
    still = {label: quality.standing_still(results[name]) for name, label in STANDING_STILL.items()}
    print_quality(causes, limits, still)

    # 9. Plots
    print()
    plot = Plotter(FOLDER / "results" / "figures")
    plot.measurement_statistics(statistics)
    fullest = max(checked, key=lambda s: s.satellites)
    plot.sky(fullest, next(e for e in epochs if e.tow == fullest.tow), navigation)
    plot.rtklib_check(distances)
    plot.improvement(accuracies, IMPROVEMENT_STEPS)
    plot.track(*analysis.track(results["final"]))
    plot.difference_over_time({"Weighted least squares": analysis.horizontal_by_time(results["signal_weights"]),
                               "Final method": differences})
    plot.causes(*causes)
    plot.reference_limits(limits)
    plot.standing_still(still)
    plot.track_differences(analysis.track(results["final"])[0], *differences)


if __name__ == "__main__":
    main()
