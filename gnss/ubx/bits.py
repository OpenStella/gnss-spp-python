"""Read numbers from a string of navigation bits."""


class BitField:
    """Navigation bits with the parity already removed. Position 0 is the first bit sent."""

    def __init__(self, words, sizes):
        """words: integers; sizes: number of data bits in each word."""
        self.value, self.length = 0, sum(sizes)
        for word, size in zip(words, sizes):
            self.value = (self.value << size) | word

    def unsigned(self, start, size, scale=1):
        return ((self.value >> (self.length - start - size)) & ((1 << size) - 1)) * scale

    def signed(self, start, size, scale=1):
        """Two's complement number."""
        raw = self.unsigned(start, size)
        return (raw - (1 << size) if raw >> (size - 1) else raw) * scale
