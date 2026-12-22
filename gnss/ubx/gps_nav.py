"""Decode the GPS navigation message (LNAV, IS-GPS-200, Chapter 3).

One subframe = 10 words of 30 bits; the last 6 bits of each word are parity.
Subframe 1 holds the clock, 2 and 3 the orbit, and 4 (page 18) the ionosphere.
"""
import math

from gnss.satellites.ephemeris import Ephemeris
from gnss.ubx.bits import BitField

URA_METRES = [2.0, 2.8, 4.0, 5.7, 8.0, 11.3, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0, 4096.0, 8192.0]
IONOSPHERE_PAGE = 56


class GpsNavDecoder:
    def __init__(self):
        self._subframes = {}            # {satellite: {1: BitField, 2: ..., 3: ...}}
        self.ionosphere = None          # (alpha, beta) of the Klobuchar model

    def decode(self, satellite, words):
        """Add one subframe. Returns an Ephemeris when subframes 1, 2 and 3 fit together."""
        bits = BitField([(w >> 6) & 0xFFFFFF for w in words], [24] * 10)
        number = bits.unsigned(43, 3)
        if number == 4 and bits.unsigned(50, 6) == IONOSPHERE_PAGE:
            self.ionosphere = self._ionosphere(bits)
        if number not in (1, 2, 3):
            return None
        frames = self._subframes.setdefault(satellite, {})
        frames[number] = bits
        if len(frames) == 3 and self._same_issue(frames):
            return self._ephemeris(satellite, frames)
        return None

    @staticmethod
    def _same_issue(frames):
        """All three subframes must come from the same upload (same issue of data)."""
        return frames[1].unsigned(168, 8) == frames[2].unsigned(48, 8) == frames[3].unsigned(216, 8)

    @staticmethod
    def _ephemeris(satellite, frames):
        clock, orbit1, orbit2 = frames[1], frames[2], frames[3]
        semi = math.pi                  # angles are sent in semicircles
        return Ephemeris(
            satellite=satellite,
            accuracy=URA_METRES[clock.unsigned(60, 4)],
            health=clock.unsigned(64, 6),
            tgd=clock.signed(160, 8, 2**-31),
            toc=clock.unsigned(176, 16, 16),
            af2=clock.signed(192, 8, 2**-55),
            af1=clock.signed(200, 16, 2**-43),
            af0=clock.signed(216, 22, 2**-31),
            crs=orbit1.signed(56, 16, 2**-5),
            delta_n=orbit1.signed(72, 16, 2**-43 * semi),
            m0=orbit1.signed(88, 32, 2**-31 * semi),
            cuc=orbit1.signed(120, 16, 2**-29),
            eccentricity=orbit1.unsigned(136, 32, 2**-33),
            cus=orbit1.signed(168, 16, 2**-29),
            sqrt_a=orbit1.unsigned(184, 32, 2**-19),
            toe=orbit1.unsigned(216, 16, 16),
            cic=orbit2.signed(48, 16, 2**-29),
            omega0=orbit2.signed(64, 32, 2**-31 * semi),
            cis=orbit2.signed(96, 16, 2**-29),
            i0=orbit2.signed(112, 32, 2**-31 * semi),
            crc=orbit2.signed(144, 16, 2**-5),
            omega=orbit2.signed(160, 32, 2**-31 * semi),
            omega_dot=orbit2.signed(192, 24, 2**-43 * semi),
            i_dot=orbit2.signed(224, 14, 2**-43 * semi),
        )

    @staticmethod
    def _ionosphere(bits):
        scales = (2**-30, 2**-27, 2**-24, 2**-24, 2**11, 2**14, 2**16, 2**16)
        values = [bits.signed(56 + 8 * k, 8, scale) for k, scale in enumerate(scales)]
        return values[:4], values[4:]
