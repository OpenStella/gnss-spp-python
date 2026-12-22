"""The settings of every experiment on the slides, in one place."""
from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Settings:
    systems: str = "GC"                 # G = GPS, C = BeiDou
    elevation_mask: float = 15.0        # degrees
    snr_mask: float = 0.0               # dB-Hz, 0 = off
    ionosphere: bool = True             # Klobuchar model
    troposphere: bool = True            # Saastamoinen model
    weighted: bool = True               # False = every satellite has the same weight
    fault_exclusion: bool = False       # RAIM: find and remove one faulty satellite
    max_gdop: float = 30.0
    excluded: tuple = ("C58",)          # BeiDou satellite that broadcasts itself as unhealthy


BASELINE = Settings()
BEST = replace(BASELINE, snr_mask=30.0, fault_exclusion=True)

# weighted least squares experiments: {result name: settings}
SPP_EXPERIMENTS = {
    "gps_only": replace(BASELINE, systems="G"),
    "baseline": BASELINE,
    "no_ionosphere": replace(BASELINE, ionosphere=False),
    "equal_weights": replace(BASELINE, weighted=False),
    "signal_mask": replace(BASELINE, snr_mask=30.0),
    "mask_raim": BEST,
}


@dataclass(frozen=True)
class FilterSettings:
    use_doppler: bool = True
    use_zupt: bool = False              # zero-velocity update when standing still
    acceleration_noise: float = 1.0     # how much the walking speed may change
    doppler_noise: float = 0.15         # m/s, for a satellite straight overhead
    gate: float = 4.0                   # reject a measurement beyond 4 sigma
    zupt_noise: float = 0.02            # m/s
    stop_speed: float = 0.2             # m/s, slower than this = standing still ...
    stop_seconds: int = 3               # ... if it lasts at least this long


KALMAN_EXPERIMENTS = {
    "kalman_pseudorange": FilterSettings(use_doppler=False),
    "kalman_doppler": FilterSettings(),
    "kalman_doppler_zupt": FilterSettings(use_zupt=True),
}
