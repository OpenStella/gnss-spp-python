"""Store the decoded orbits and choose the right one for each moment."""
from gnss.satellites.ephemeris import seconds_between


class NavigationData:
    MAX_AGE = 7200.0                            # s, an orbit may be used up to 2 hours from toe

    def __init__(self):
        self.ephemerides = {}                   # {satellite: [Ephemeris, ...]}
        self.ionosphere = None                  # Klobuchar (alpha, beta)

    def add(self, ephemeris):
        """Keep each new orbit once; satellites repeat the same message every 30 seconds."""
        if ephemeris is None:
            return
        known = self.ephemerides.setdefault(ephemeris.satellite, [])
        if ephemeris not in known:
            known.append(ephemeris)

    def select(self, satellite, tow):
        """Healthy orbit with the reference time closest to tow, or None."""
        candidates = []
        for eph in self.ephemerides.get(satellite, []):
            age = abs(seconds_between(eph.system_time(tow), eph.toe))
            if eph.health == 0 and age <= self.MAX_AGE:
                candidates.append((age, eph))
        return min(candidates, key=lambda c: c[0])[1] if candidates else None
