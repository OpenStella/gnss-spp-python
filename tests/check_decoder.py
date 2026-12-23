"""Check our .ubx decoder against RTKLIB's convbin, number by number (GPS and BeiDou).

Run:  python3 tests/check_decoder.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]

from gnss.ubx.recording import Recording        # noqa: E402
from rinex_reader import read_nav, read_obs     # noqa: E402

# our name -> name in the RINEX reader
FIELDS = dict(health="health", accuracy="sva", toc="toc", af0="af0", af1="af1", af2="af2", tgd="tgd",
              toe="toe", sqrt_a="sqrta", eccentricity="e", m0="m0", delta_n="deltan", omega="omega",
              omega0="omega0", omega_dot="omegadot", i0="i0", i_dot="idot", cuc="cuc", cus="cus",
              crc="crc", crs="crs", cic="cic", cis="cis")


def check_measurements(ours, theirs):
    assert len(ours) == len(theirs), "different number of epochs"
    count, worst = 0, {"P": 0.0, "D": 0.0, "SNR": 0.0}
    for mine, (_, tow, satellites) in zip(ours, theirs):
        ours_gc = {name: m for name, m in mine.satellites.items() if name[0] in "GC"}
        assert abs(mine.tow - tow) < 1e-3 and set(ours_gc) == set(satellites), f"epoch {tow} differs"
        for name, m in ours_gc.items():
            count += 1
            for key, value in (("P", m.pseudorange), ("D", m.doppler), ("SNR", m.snr)):
                worst[key] = max(worst[key], abs(value - satellites[name][key]))
    assert max(worst.values()) < 0.00051, worst         # RINEX keeps only 3 decimals
    print(f"measurements: {len(ours)} epochs, {count} satellites compared, largest difference "
          f"{worst['P'] * 1000:.1f} mm in pseudorange")


def check_orbits(ours, theirs):
    assert set(ours) == set(theirs), "different satellites"
    count = 0
    for name, orbits in theirs.items():
        assert len(orbits) == len(ours[name]), name
        for mine, orbit in zip(ours[name], orbits):
            count += 1
            for field, rinex in FIELDS.items():
                a, b = getattr(mine, field), orbit[rinex]
                assert abs(a - b) <= 1e-11 * max(abs(b), 1e-300), (name, field, a, b)
    print(f"orbits: {count} orbits of {len(ours)} satellites, {len(FIELDS)} values each, all equal")


if __name__ == "__main__":
    recording = Recording(HERE.parent / "data" / "campus.ubx")
    check_measurements(recording.epochs, read_obs(HERE / "reference" / "convbin.obs"))
    check_orbits(recording.navigation.ephemerides, read_nav(HERE / "reference" / "convbin.nav")[0])
    print("OK: our decoder agrees with convbin")
