"""Decode the receiver's own position: message NAV-PVT (class 01, id 07).

This is used only as the reference for the accuracy analysis, never in our positioning.
"""
import struct
from dataclasses import dataclass


@dataclass
class ReceiverFix:
    tow: float              # s
    latitude: float         # degrees
    longitude: float        # degrees
    height: float           # m above the ellipsoid
    fix_type: int           # 3 = 3D fix
    accuracy: float         # the receiver's own horizontal accuracy estimate, m


class ReceiverTrackDecoder:
    MESSAGE = (0x01, 0x07)

    def __init__(self):
        self.fixes = []

    def decode(self, payload):
        tow_ms, = struct.unpack_from("<I", payload, 0)
        fix_type = payload[20]
        lon, lat, height, _, accuracy = struct.unpack_from("<iiiiI", payload, 24)
        self.fixes.append(ReceiverFix(tow_ms / 1000, lat * 1e-7, lon * 1e-7, height / 1000,
                                      fix_type, accuracy / 1000))
