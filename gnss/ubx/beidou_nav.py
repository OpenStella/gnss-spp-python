"""Decode the BeiDou D1 navigation message (BeiDou ICD, B1I signal, Chapter 3).

One subframe = 10 words of 30 bits. Word 1 ends with 4 parity bits, the other words
with 8. D1 is sent by the MEO and IGSO satellites. The GEO satellites send D2, which
is not decoded: no GEO satellite gave a usable orbit in our recording.
"""
import math

from gnss.satellites.ephemeris import Ephemeris
from gnss.ubx.bits import BitField

URA_METRES = [2.0, 2.8, 4.0, 5.7, 8.0, 11.3, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0, 4096.0, 8192.0]
GEO_NUMBERS = {1, 2, 3, 4, 5, 59, 60, 61, 62, 63}


class BeidouNavDecoder:
    def __init__(self):
        self._subframes = {}

    def decode(self, satellite, words):
        """Add one subframe. Returns an Ephemeris when subframes 1, 2 and 3 fit together."""
        if int(satellite[1:]) in GEO_NUMBERS:
            return None
        data = [(words[0] >> 4) & 0x3FFFFFF] + [(w >> 8) & 0x3FFFFF for w in words[1:]]
        bits = BitField(data, [26] + [22] * 9)
        number = bits.unsigned(15, 3)
        if number not in (1, 2, 3):
            return None
        frames = self._subframes.setdefault(satellite, {})
        frames[number] = bits
        if len(frames) == 3 and self._consecutive(frames):
            return self._ephemeris(satellite, frames)
        return None

    @staticmethod
    def _consecutive(frames):
        """The three subframes must follow each other, 6 seconds apart."""
        t1, t2, t3 = (frames[k].unsigned(18, 20) for k in (1, 2, 3))
        return t2 == t1 + 6 and t3 == t2 + 6

    @staticmethod
    def _ephemeris(satellite, frames):
        clock, orbit1, orbit2 = frames[1], frames[2], frames[3]
        semi = math.pi
        toe = (orbit1.unsigned(222, 2) << 15 | orbit2.unsigned(38, 15)) * 8     # split over two subframes
        toc = clock.unsigned(61, 17, 8)
        if toe != toc:                  # mixed old and new data
            return None
        return Ephemeris(
            satellite=satellite,
            health=clock.unsigned(38, 1),
            accuracy=URA_METRES[clock.unsigned(44, 4)],
            toc=toc,
            tgd=clock.signed(78, 10, 1e-10),
            af2=clock.signed(162, 11, 2**-66),
            af0=clock.signed(173, 24, 2**-33),
            af1=clock.signed(197, 22, 2**-50),
            delta_n=orbit1.signed(38, 16, 2**-43 * semi),
            cuc=orbit1.signed(54, 18, 2**-31),
            m0=orbit1.signed(72, 32, 2**-31 * semi),
            eccentricity=orbit1.unsigned(104, 32, 2**-33),
            cus=orbit1.signed(136, 18, 2**-31),
            crc=orbit1.signed(154, 18, 2**-6),
            crs=orbit1.signed(172, 18, 2**-6),
            sqrt_a=orbit1.unsigned(190, 32, 2**-19),
            toe=toe,
            i0=orbit2.signed(53, 32, 2**-31 * semi),
            cic=orbit2.signed(85, 18, 2**-31),
            omega_dot=orbit2.signed(103, 24, 2**-43 * semi),
            cis=orbit2.signed(127, 18, 2**-31),
            i_dot=orbit2.signed(145, 14, 2**-43 * semi),
            omega0=orbit2.signed(159, 32, 2**-31 * semi),
            omega=orbit2.signed(191, 32, 2**-31 * semi),
        )
