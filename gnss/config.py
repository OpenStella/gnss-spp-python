"""The settings of every experiment on the slides, in one place."""
from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Settings:
    systems: str = "GJEC"               # G = GPS, J = QZSS, E = Galileo, C = BeiDou
    elevation_mask: float = 10.0        # degrees
    snr_mask: float = 0.0               # dB-Hz, 0 = off
    ionosphere: bool = True             # Klobuchar model
    troposphere: bool = True            # Saastamoinen model
    weights: str = "signal"             # "equal", "elevation", "signal" (C/N0) or "rtklib"
    fault_exclusion: bool = False       # RAIM: find and remove faulty satellites
    test_scale: float = 2.84            # RAIM limit, fitted to our data (campus errors are larger)
    qzss_uses_gps_clock: bool = False   # True puts bug 2 of slide A10 back


FINAL_WLS = Settings(fault_exclusion=True)                      # starts the Kalman filter

# weighted least squares, every second alone: {result name: settings}
SPP_EXPERIMENTS = {
    "gps_only": Settings("G", elevation_mask=15, weights="elevation"),
    "four_systems": Settings(elevation_mask=15, weights="elevation"),
    "equal_weights": Settings(weights="equal"),
    "elevation_weights": Settings(weights="elevation"),
    "signal_weights": Settings(),
    "signal_weights_raim": FINAL_WLS,
}


@dataclass(frozen=True)
class FilterSettings:
    snr_mask: float = 0.0               # dB-Hz, 0 = off
    use_doppler: bool = True
    use_zupt: bool = False              # zero-velocity update when standing still
    use_backward: bool = False          # after the walk, go back and use the future too (RTS smoother)
    gate: float = 4.0                   # reject a measurement beyond 4 sigma
    zupt_noise: float = 0.02            # m/s
    stop_speed: float = 0.2             # m/s, slower than this = standing still ...
    stop_seconds: int = 3               # ... if it lasts at least this long


KALMAN_EXPERIMENTS = {
    "kalman_pseudorange": FilterSettings(use_doppler=False),
    "kalman_doppler": FilterSettings(),
    "kalman_doppler_zupt": FilterSettings(use_zupt=True),
    "final": FilterSettings(snr_mask=30.0),
    "final_backward": FilterSettings(snr_mask=30.0, use_backward=True),     # extra test
}

# slide "8. Verify code" and A10: the same calculation as RTKLIB, and with our two old bugs
VERIFY = Settings(weights="rtklib")
RTKLIB_EXPERIMENTS = {
    "both bugs": replace(VERIFY, systems="GEC"),                # bug 1 rejected QZSS and so hid bug 2
    "only bug 1 fixed": replace(VERIFY, qzss_uses_gps_clock=True),
    "both bugs fixed": VERIFY,
}
