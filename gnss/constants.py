"""Physical constants and signal frequencies used everywhere in the project."""
SPEED_OF_LIGHT = 299792458.0                           # m/s
EARTH_ROTATION = 7.2921151467e-5                       # rad/s
FREQUENCY = {"G": 1575.42e6, "C": 1561.098e6}          # Hz: GPS L1 C/A, BeiDou B1I
WAVELENGTH = {s: SPEED_OF_LIGHT / f for s, f in FREQUENCY.items()}   # m
