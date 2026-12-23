"""Open a .ubx recording and give every message to the right decoder."""
import struct

from gnss.satellites.navigation import NavigationData
from gnss.satellites.orbit_file import read_orbits
from gnss.ubx.beidou_nav import BeidouNavDecoder
from gnss.ubx.gps_nav import GpsNavDecoder
from gnss.ubx.measurements import MeasurementDecoder
from gnss.ubx.reader import UbxReader
from gnss.ubx.receiver_track import ReceiverTrackDecoder


class Recording:
    """Everything we need from the raw file: measurements, orbits and the receiver's track."""

    NAVIGATION_BITS = (0x02, 0x13)          # message RXM-SFRBX
    # (gnssId, sigId) of the signals that carry GPS LNAV or BeiDou D1
    GPS_LNAV, BEIDOU_D1 = {(0, 0)}, {(3, 0), (3, 2)}

    def __init__(self, path, orbit_file=None):
        self.navigation = NavigationData()
        self._measurements = MeasurementDecoder()
        self._track = ReceiverTrackDecoder()
        self._gps, self._beidou = GpsNavDecoder(), BeidouNavDecoder()
        self._read(UbxReader(path))
        self.epochs = self._measurements.epochs
        self.receiver_track = self._track.fixes
        self.navigation.ionosphere = self._gps.ionosphere
        for ephemeris in read_orbits(orbit_file) if orbit_file else []:     # Galileo and QZSS
            self.navigation.add(ephemeris)

    def _read(self, reader):
        for message_class, message_id, payload in reader.messages():
            message = (message_class, message_id)
            if message == MeasurementDecoder.MESSAGE:
                self._measurements.decode(payload)
            elif message == self.NAVIGATION_BITS:
                self._decode_navigation(payload)
            elif message == ReceiverTrackDecoder.MESSAGE:
                self._track.decode(payload)

    def _decode_navigation(self, payload):
        gnss, number, signal, _, count = struct.unpack_from("<5B", payload, 0)
        if count != 10:
            return
        words = struct.unpack_from("<10I", payload, 8)
        if (gnss, signal) in self.GPS_LNAV:
            self.navigation.add(self._gps.decode(f"G{number:02d}", words))
        elif (gnss, signal) in self.BEIDOU_D1:
            self.navigation.add(self._beidou.decode(f"C{number:02d}", words))
