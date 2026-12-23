"""Decode the satellite measurements: message RXM-RAWX (class 02, id 15)."""
import math
import struct
from dataclasses import dataclass


@dataclass
class Measurement:
    """One satellite in one epoch."""
    pseudorange: float          # m
    doppler: float              # Hz
    snr: float                  # dB-Hz
    phase: float = math.nan     # carrier phase in cycles, nan if not available
    slip: bool = False          # True if the carrier phase was interrupted


@dataclass
class Epoch:
    """All satellites measured at the same moment."""
    week: int                   # GPS week
    tow: float                  # GPS time of week, s
    satellites: dict            # {"G07": Measurement, ...}


class MeasurementDecoder:
    MESSAGE = (0x02, 0x15)
    # (gnssId, sigId) -> system letter: GPS L1 C/A, BeiDou B1I, Galileo E1, QZSS L1 C/A
    SIGNALS = {(0, 0): "G", (3, 0): "C", (3, 1): "C", (2, 0): "E", (2, 1): "E", (5, 0): "J"}
    PSEUDORANGE_OK, PHASE_OK, HALF_CYCLE_REMOVED = 1, 2, 8  # bits of the tracking status
    MAX_PHASE_NOISE = 5         # unit 0.004 cycles, so 0.02 cycles; noisier phase is not used

    def __init__(self):
        self.epochs = []
        self._last_lock = {}            # {satellite: (lock time, half cycle removed?)}

    def decode(self, payload):
        tow, week, _, count = struct.unpack_from("<dHbB", payload, 0)
        satellites = {}
        for k in range(count):
            name, measurement = self._decode_one(payload, 16 + 32 * k)
            if name and measurement:
                satellites[name] = measurement
        if count:
            self.epochs.append(Epoch(week, tow, satellites))

    def _decode_one(self, payload, start):
        (pseudorange, phase, doppler, gnss, number, signal, _, lock_ms, snr,
         _, phase_std, _, status) = struct.unpack_from("<ddfBBBBHBBBBB", payload, start)
        system = self.SIGNALS.get((gnss, signal))
        if system is None:
            return None, None
        name = f"{system}{number:02d}"
        half_cycle = bool(status & self.HALF_CYCLE_REMOVED)
        last_lock, last_half_cycle = self._last_lock.get(name, (0, False))
        # The lock time only grows while the receiver keeps the carrier. If it drops, or if
        # the receiver corrects the phase by half a cycle, the phase is not continuous.
        slip = lock_ms == 0 or lock_ms < last_lock or half_cycle != last_half_cycle
        self._last_lock[name] = (lock_ms, half_cycle)
        if not status & self.PSEUDORANGE_OK or pseudorange == 0:
            return name, None
        if not status & self.PHASE_OK or phase_std & 15 > self.MAX_PHASE_NOISE:
            phase = math.nan
        return name, Measurement(pseudorange, doppler, float(snr), phase, slip)
