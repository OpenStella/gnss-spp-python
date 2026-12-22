"""Split a u-blox .ubx recording into messages (Chapter 9.7).

Every UBX message has the same structure:

    B5 62 | class | id | length (2 bytes) | payload | checksum (2 bytes)
"""
import struct


class UbxReader:
    """Yields (class, id, payload) for every message with a correct checksum."""

    SYNC = b"\xb5\x62"

    def __init__(self, path):
        with open(path, "rb") as f:
            self.data = f.read()
        self.bad_checksums = 0

    def messages(self):
        data, i = self.data, self.data.find(self.SYNC)
        while 0 <= i <= len(data) - 8:
            length = struct.unpack_from("<H", data, i + 4)[0]
            end = i + 6 + length
            if data[end:end + 2] == self._checksum(data[i + 2:end]):
                yield data[i + 2], data[i + 3], data[i + 6:end]
                i = data.find(self.SYNC, end + 2)
            else:
                self.bad_checksums += 1
                i = data.find(self.SYNC, i + 2)

    @staticmethod
    def _checksum(content):
        """8-bit Fletcher checksum over class, id, length and payload."""
        a = b = 0
        for byte in content:
            a = (a + byte) & 0xFF
            b = (b + a) & 0xFF
        return bytes((a, b))
