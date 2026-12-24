"""All figures of the project. Every function saves one PNG file in results/figures."""
import matplotlib
matplotlib.use("Agg")                                   # draw to files, no window needed
import matplotlib.pyplot as plt                         # noqa: E402
import numpy as np                                      # noqa: E402
from matplotlib import font_manager                     # noqa: E402

from gnss.constants import SYSTEM_NAMES                 # noqa: E402
from gnss.corrections.coordinates import azimuth_elevation, sagnac     # noqa: E402

GREEN, DARK, ORANGE, BLUE, PURPLE, GREY = "#00664d", "#044622", "#c8690f", "#2f6fb5", "#7b3fa0", "#8a949c"
SYSTEM_STYLE = {"G": (GREEN, "o"), "C": (ORANGE, "s"), "E": (BLUE, "^"), "J": (PURPLE, "D")}
INSTALLED = {font.name for font in font_manager.fontManager.ttflist}
FONT = next(name for name in ("Inter", "Arial", "DejaVu Sans") if name in INSTALLED)
plt.rcParams.update({"font.family": FONT, "font.size": 14, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titleweight": "bold", "axes.titlecolor": DARK,
                     "axes.titlelocation": "left", "axes.titlesize": 16})


def local_time(tow):
    """GPS time of week -> campus time hh:mm:ss (UTC + 8 h, GPS time is 18 s ahead of UTC)."""
    seconds = int(round(tow)) - 18 + 8 * 3600
    return f"{seconds // 3600 % 24:02d}:{seconds // 60 % 60:02d}:{seconds % 60:02d}"


class Plotter:
    def __init__(self, folder):
        self.folder = folder
        folder.mkdir(parents=True, exist_ok=True)

    def _save(self, figure, name):
        figure.savefig(self.folder / f"{name}.png", dpi=150, facecolor="white")
        plt.close(figure)
        print("saved", f"results/figures/{name}.png")

    # ------------------------------------------------------- the four measured values
    def measurement_statistics(self, stats, satellite="G30"):
        figure, axes = plt.subplots(1, 4, figsize=(17.28, 4.1), layout="constrained")
        km, khz = stats.distance / 1e6, stats.doppler / 1e3
        self._histogram(axes[0], km, np.arange(20, 43), GREEN, "1. Pseudorange", "thousand km")
        axes[0].set_ylabel("Number of measurements")
        self._histogram(axes[1], khz, np.arange(-4, 2.75, 0.25), BLUE, "2. Doppler", "kHz")

        tow, difference = stats.code_minus_phase(satellite)
        axes[2].axhline(0, color=GREEN, lw=2.5)
        axes[2].plot(tow - tow[0], difference, "o", ms=4, color=ORANGE)
        axes[2].set(title="3. Carrier phase", ylabel="Pseudorange − phase (m)",
                    xlabel=f"seconds from {local_time(tow[0])}, satellite {satellite}")

        bars = self._histogram(axes[3], stats.snr, np.arange(10, 54, 2), GREEN, "4. C/N₀", "dB-Hz, orange = below 30")
        for bar in bars:
            if bar.get_x() < 30:
                bar.set_color(ORANGE)
        self._save(figure, "measurement_statistics")

    @staticmethod
    def _histogram(ax, values, edges, color, title, unit):
        counts, _ = np.histogram(values, edges)
        bars = ax.bar(edges[:-1], counts, np.diff(edges) * 0.92, align="edge", color=color)
        ax.set(title=title, xlabel=unit)
        ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
        return bars

    # ------------------------------------------------------- satellites in the sky
    def sky(self, solution, epoch, navigation):
        figure = plt.figure(figsize=(9, 9), layout="constrained")
        ax = figure.add_subplot(projection="polar", theta_direction=-1, theta_offset=np.pi / 2)
        ax.fill_between(np.linspace(0, 2 * np.pi, 200), 80, 90, color="#dcdfe1")
        for name in solution.used:
            m = epoch.satellites[name]
            sent = epoch.tow - m.pseudorange / 299792458.0
            position, _ = navigation.select(name, epoch.tow).position_and_clock(sent)
            azimuth, elevation = azimuth_elevation(solution.position, sagnac(position, solution.position))
            color, marker = SYSTEM_STYLE[name[0]]
            distance = 90 - np.degrees(elevation)
            ax.plot(azimuth, distance, marker, color=color, ms=11, mec="white")
            above_or_below = -19 if name[0] in "GE" else 9          # keeps close names apart
            ax.annotate(name, (azimuth, distance), (0, above_or_below), textcoords="offset points", ha="center",
                        color=color, weight="bold", fontsize=11)
        for system, (color, marker) in SYSTEM_STYLE.items():
            count = sum(n[0] == system for n in solution.used)
            ax.plot([], [], marker, color=color, ms=11, label=f"{SYSTEM_NAMES[system]}: {count}")
        ax.set_rlim(0, 90)
        ax.set_rticks([30, 60, 80], ["60°", "30°", "10°"], color="#6b7280", fontsize=11)
        ax.set_xticks(np.radians([0, 90, 180, 270]), ["North", "East", "South", "West"])
        ax.tick_params(axis="x", pad=12)
        ax.legend(loc="lower left", bbox_to_anchor=(-0.08, -0.08), frameon=False)
        ax.set_title(f"{len(solution.used)} satellites at {local_time(epoch.tow)}")
        self._save(figure, "sky")

    # ------------------------------------------------------- comparison with RTKLIB
    def rtklib_check(self, distances):
        """`distances` = {experiment name: distance to RTKLIB in every second (m)}"""
        figure, (left, right) = plt.subplots(1, 2, figsize=(16, 4.6), layout="constrained")
        d = distances["both bugs fixed"]
        groups = {"less than 1 cm": d < 0.01, "1 to 2 cm": (d >= 0.01) & (d < 0.02), "more than 2 cm": d >= 0.02}
        self._bars(left, groups, [100 * g.mean() for g in groups.values()], [GREEN, GREEN, ORANGE], "{:.0f} %")
        left.set_title("Our position and RTKLIB: share of all seconds")
        limits = [np.percentile(v, 95) for v in distances.values()]
        self._bars(right, distances, limits, [GREY, ORANGE, GREEN], "{:.2f} m")
        right.set_title("95 % distance to RTKLIB, with and without the bugs")
        self._save(figure, "rtklib_check")

    @staticmethod
    def _bars(ax, names, values, colors, text):
        bars = ax.barh(list(names), values, color=colors, height=0.6)
        ax.bar_label(bars, [text.format(v) for v in values], padding=6, weight="bold")
        ax.invert_yaxis()
        ax.set_xlim(0, max(values) * 1.18)
        ax.xaxis.set_visible(False)
        ax.spines["bottom"].set_visible(False)

    # ------------------------------------------------------- results
    def improvement(self, accuracies, labels):
        figure, ax = plt.subplots(figsize=(12, 5.4), layout="constrained")
        colors = [GREY] * (len(labels) - 1) + [GREEN]
        self._bars(ax, labels.values(), [accuracies[n].horizontal_95 for n in labels], colors, "{:.2f} m")
        ax.set_title("95 % of the horizontal differences to the receiver are smaller than ...")
        self._save(figure, "improvement")

    def track(self, ours, receiver):
        figure, ax = plt.subplots(figsize=(5.2, 10), layout="constrained")
        ax.plot(*receiver.T, color="#c5ccd1", lw=7, label="Receiver's own track (reference)")
        ax.plot(*ours.T, color=GREEN, lw=1.8, label="Our program, final method")
        ax.set(aspect="equal", xlabel="East (m)", ylabel="North (m)", title="Our walk on campus")
        figure.legend(frameon=False, loc="outside lower center", fontsize=12)
        self._save(figure, "track")

    def difference_over_time(self, series):
        """`series` = {label: (tow, horizontal difference in m)}"""
        figure, ax = plt.subplots(figsize=(14, 5.2), layout="constrained")
        for (label, (tow, difference)), color in zip(series.items(), (ORANGE, GREEN)):
            ax.plot(tow, difference, color=color, lw=1.6, label=label)
        ticks = np.arange(np.ceil(tow[0] / 300) * 300 + 18, tow[-1], 300)
        ax.set_xticks(ticks, [local_time(t)[:5] for t in ticks])
        ax.set(ylabel="Horizontal difference (m)", title="Difference to the receiver's own track", ylim=(0, None))
        ax.legend(frameon=False)
        self._save(figure, "difference_over_time")

    # ------------------------------------------------------- causes and limits
    def causes(self, signal, pdop, difference):
        """Does the difference follow the signal strength or the satellite geometry?"""
        figure, axes = plt.subplots(1, 2, figsize=(14, 5.4), layout="constrained", sharey=True)
        for ax, x, color, name, label in (
                (axes[0], signal, GREEN, "Signal strength", "Mean C/N₀ of the satellites (dB-Hz)"),
                (axes[1], pdop, ORANGE, "Satellite geometry", "PDOP")):
            ax.plot(x, difference, "o", ms=4, color=color, alpha=0.35, mew=0)
            ax.set(xlabel=label, title=f"{name}: r = {np.corrcoef(x, difference)[0, 1]:.2f}".replace("-", "−"))
            ax.margins(0.04)
        axes[0].set_ylabel("Horizontal difference (m)")
        self._save(figure, "signal_or_geometry")

    def reference_limits(self, limits):
        """`limits` = [(limit in m, seconds, 95 % value)]"""
        figure, ax = plt.subplots(figsize=(12, 4.2), layout="constrained")
        names = [("every second with a fix" if np.isinf(limit) else f"below {limit} m") + f" ({n:,} s)"
                 for limit, n, _ in limits]
        self._bars(ax, names, [value for *_, value in limits], [GREEN, GREY, GREY, ORANGE], "{:.2f} m")
        ax.set_title("95 % value, for the seconds where the receiver reports an error ...")
        self._save(figure, "reference_limits")

    def standing_still(self, still):
        """`still` = {label: East, North, Up around the mean position}"""
        figure, axes = plt.subplots(1, len(still), figsize=(14, 4.9), layout="constrained", sharex=True, sharey=True)
        for ax, (label, enu), color in zip(axes, still.items(), (ORANGE, BLUE, GREEN)):
            ax.plot(enu[:, 0], enu[:, 1], "o", ms=6, color=color, alpha=0.6, mew=0)
            east, north, _ = enu.std(axis=0, ddof=1)
            ax.set(aspect="equal", xlabel="East (m)")
            ax.set_title(f"{label}\nSTD East {east:.2f} m, North {north:.2f} m", fontsize=14)
            ax.margins(0.08)
        axes[0].set_ylabel("North (m)")
        self._save(figure, "standing_still")

    def track_differences(self, track, tow, difference):
        """Where (left) and when (right) are we far from the receiver?"""
        classes = [(0, 2, GREEN, "o", "below 2 m"), (2, 5, "#b8901a", "s", "2 to 5 m"),
                   (5, np.inf, "#b3261e", "^", "above 5 m")]
        figure, (left, right) = plt.subplots(1, 2, figsize=(14, 7), layout="constrained", width_ratios=[1, 2.2])
        for low, high, color, marker, label in classes:
            chosen = (difference >= low) & (difference < high)
            left.plot(*track[chosen].T, marker, ms=5, color=color, mew=0)
            right.plot(tow[chosen], difference[chosen], marker, ms=5, color=color, mew=0,
                       label=f"{label}: {100 * chosen.mean():.0f} % of the seconds")
        left.set(aspect="equal", xlabel="East (m)", ylabel="North (m)", title="Where")
        ticks = np.arange(np.ceil(tow[0] / 300) * 300 + 18, tow[-1], 300)
        right.set_xticks(ticks, [local_time(t)[:5] for t in ticks])
        right.set(ylabel="Horizontal difference (m)", title="When", ylim=(-0.3, None))
        right.legend(frameon=False, markerscale=1.8)
        self._save(figure, "track_differences")
