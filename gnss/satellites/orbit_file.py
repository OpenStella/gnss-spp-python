"""Read the Galileo and QZSS orbits from a RINEX 3 navigation file.

Our own decoder reads the GPS and BeiDou orbits from the .ubx file. For Galileo and QZSS we use
the file that RTKLIB's convbin made from the same .ubx recording. It is not a public orbit file.
"""
import datetime

from gnss.satellites.ephemeris import Ephemeris

GPS_START = datetime.datetime(1980, 1, 6)
# order of the numbers in one record, "-" = not used
FIELDS = ("af0 af1 af2 - crs delta_n m0 cuc eccentricity cus sqrt_a toe cic omega0 cis i0 crc omega "
          "omega_dot i_dot - - - accuracy health tgd_first tgd_second").split()
L6_HEALTH_BIT = 1       # QZSS: the last bit is only about the L6 signal, which we do not use


def read_orbits(path):
    lines = path.read_text().split("END OF HEADER")[1].splitlines()[1:]
    return [_decode(lines[k:k + 8]) for k in range(0, len(lines), 8)]


def _decode(record):
    satellite = record[0][:3]
    numbers = [record[0][23 + 19 * k:42 + 19 * k] for k in range(3)]
    for line in record[1:]:
        numbers += [line[4 + 19 * k:23 + 19 * k] for k in range(4)]
    values = {name: float(text.replace("D", "E") or 0) for name, text in zip(FIELDS, numbers) if name != "-"}

    since = datetime.datetime(*map(int, record[0][4:23].split())) - GPS_START
    values["toc"] = since.total_seconds() % 604800
    health = int(values.pop("health"))
    values["health"] = health & ~L6_HEALTH_BIT if satellite[0] == "J" else health
    # Galileo sends two group delays; E1 together with E5b uses the second one
    first, second = values.pop("tgd_first"), values.pop("tgd_second")
    values["tgd"] = second if satellite[0] == "E" else first
    return Ephemeris(satellite=satellite, **values)
