"""Print the accuracy table and save the results as CSV files."""
import csv


def print_table(accuracies):
    print(f"\n{'method':22}{'solved':>8}{'H median':>10}{'H 95 %':>8}{'V 95 %':>8}")
    for name, a in accuracies.items():
        print(f"{name:22}{a.solved:7.0f}%{a.horizontal_median:10.2f}{a.horizontal_95:8.2f}{a.vertical_95:8.2f}")


def save_track(solutions, path):
    """One row per epoch; opens in Excel, MATLAB or a map program."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["tow", "latitude", "longitude", "height_m", "satellites", "PDOP",
                         "speed_mps", "standing_still", "removed_satellite"])
        for s in solutions:
            lat, lon, height = s.geodetic
            pdop = f"{s.dop['PDOP']:.2f}" if s.dop else ""
            speed = "" if s.speed != s.speed else f"{s.speed:.3f}"
            writer.writerow([f"{s.tow:.3f}", f"{lat:.9f}", f"{lon:.9f}", f"{height:.3f}",
                             s.satellites, pdop, speed, int(s.standing_still), s.removed])
