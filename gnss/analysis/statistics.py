"""Numbers about the raw measurements: what we received and what the checks remove."""
from collections import Counter, defaultdict

import numpy as np

from gnss.constants import WAVELENGTH
from gnss.positioning.observation import LONGEST, SHORTEST


class MeasurementStatistics:
    """One measurement = one satellite in one second."""

    def __init__(self, epochs):
        self.by_satellite = defaultdict(list)           # {"G07": [(tow, Measurement), ...]}
        for epoch in epochs:
            for name, m in epoch.satellites.items():
                self.by_satellite[name].append((epoch.tow, m))
        every = [m for series in self.by_satellite.values() for _, m in series]
        self.count = len(every)
        self.seconds = len(epochs)
        self.distance = np.array([m.pseudorange for m in every if SHORTEST < m.pseudorange < LONGEST])
        self.doppler = np.array([m.doppler for m in every])
        self.snr = np.array([m.snr for m in every])
        self.phase_usable = np.mean([not np.isnan(m.phase) for m in every])

    def print_table(self):
        print(f"\n{self.count} measurements in {self.seconds} seconds")
        print(f"{'value':18}{'median':>10}{'90 % are between':>24}")
        for name, values, unit in (("pseudorange", self.distance / 1000, "km"),
                                   ("Doppler", self.doppler, "Hz"), ("C/N0", self.snr, "dB-Hz")):
            low, middle, high = np.percentile(values, [5, 50, 95])
            print(f"{name:18}{middle:10.0f}{low:12.0f}{high:12.0f} {unit}")
        print(f"{'carrier phase':18}usable in {self.phase_usable:.0%}, half of the unbroken runs last "
              f"{np.median([len(run) for run in self.phase_runs()]):.0f} s or less")

    def phase_runs(self, satellite=None):
        """Parts of the recording where the carrier phase was not interrupted."""
        runs = []
        for name in [satellite] if satellite else self.by_satellite:
            last = None
            for tow, m in self.by_satellite[name]:
                if np.isnan(m.phase):
                    last = None
                    continue
                if last is None or tow - last > 1.01 or m.slip:
                    runs.append([])                     # a new run starts here
                runs[-1].append((tow, m))
                last = tow
        return runs

    def code_minus_phase(self, satellite):
        """Pseudorange minus carrier phase (m) in the longest run of one satellite.

        Our movement and all clocks cancel. What is left is mainly the pseudorange error.
        """
        run = max(self.phase_runs(satellite), key=len)
        tow = np.array([t for t, _ in run])
        difference = np.array([m.pseudorange - WAVELENGTH[satellite[0]] * m.phase for _, m in run])
        return tow, difference - difference.mean()


def count_removed(epochs, navigation, solutions, elevation_mask):
    """Slide "3. Check measurements": how many measurements each check removes, by satellite."""
    removed = {"range check": Counter(), "ephemeris and health check": Counter(),
               f"elevation mask {elevation_mask:.0f} deg": Counter(), "no position yet": Counter()}
    in_range, usable_orbit, low, no_position = removed.values()
    used = {round(s.tow): s.used for s in solutions}
    for epoch in epochs:
        for name, m in epoch.satellites.items():
            if not SHORTEST < m.pseudorange < LONGEST:
                in_range[name] += 1
            elif not navigation.select(name, epoch.tow):
                usable_orbit[name] += 1
            elif round(epoch.tow) not in used:
                no_position[name] += 1
            elif name not in used[round(epoch.tow)]:
                low[name] += 1
    return removed


def print_checks(total, removed):
    print(f"\n{total} measurements (1 satellite in 1 second)")
    left = total
    for check, satellites in removed.items():
        left -= satellites.total()
        names = ", ".join(f"{n} {c}" for n, c in satellites.most_common(4))
        print(f"  {check:28}{-satellites.total():7}   {left:6} left   {names}")
