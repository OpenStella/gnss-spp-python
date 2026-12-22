"""Read the RINEX files made by RTKLIB convbin. Used only by the check, not by our positioning."""
import datetime as dt
import numpy as np

GPS_EPOCH = dt.datetime(1980, 1, 6)


def gps_week_tow(t):
    """Calendar time (GPST) -> (GPS week, seconds of week)."""
    d = t - GPS_EPOCH
    week = d.days // 7
    tow = (d.days - week * 7) * 86400 + d.seconds + d.microseconds * 1e-6
    return week, tow


# ---------------------------------------------------------------- observations
def read_obs(path, systems=("G", "C"), codes=None):
    """Return a list of epochs: (week, tow, {sat: {'P': m, 'SNR': dB-Hz}}).

    codes: which pseudorange/SNR observable to take per system.
    Defaults to single-frequency L1: GPS C1C, BeiDou B1I (C2I).
    """
    codes = codes or {"G": ("C1C", "S1C", "D1C"), "C": ("C2I", "S2I", "D2I")}
    types, epochs = {}, []
    with open(path) as f:
        # header
        cur = None
        for line in f:
            label = line[60:].strip()
            if label == "SYS / # / OBS TYPES":
                if line[0] != " ":
                    cur = line[0]
                    types[cur] = []
                types[cur] += line[7:60].split()
            elif label == "END OF HEADER":
                break
        idx = {}
        for s, cs in codes.items():
            pc, sc = cs[0], cs[1]
            dc = cs[2] if len(cs) > 2 else None
            if s in types and pc in types[s]:
                idx[s] = (types[s].index(pc), types[s].index(sc) if sc in types[s] else None,
                          types[s].index(dc) if dc in types[s] else None)
        # body
        week = tow = None
        sats = None
        for line in f:
            if line.startswith(">"):
                if sats is not None:
                    epochs.append((week, tow, sats))
                y, mo, d, h, mi = (int(v) for v in line[2:18].split())
                sec = float(line[19:30])
                flag = int(line[31:32])
                t = dt.datetime(y, mo, d, h, mi) + dt.timedelta(seconds=sec)
                week, tow = gps_week_tow(t)
                sats = {} if flag <= 1 else None
                continue
            if sats is None:
                continue
            sys = line[0]
            if sys not in systems or sys not in idx:
                continue
            ip, isn, idp = idx[sys]

            def field(i):
                s = line[3 + 16 * i: 3 + 16 * i + 14].strip()
                return float(s) if s else np.nan

            p = field(ip)
            if np.isnan(p) or p == 0:
                continue
            sats[line[:3]] = {"P": p, "SNR": field(isn) if isn is not None else np.nan,
                              "D": field(idp) if idp is not None else np.nan}   # Doppler (Hz)
        if sats is not None:
            epochs.append((week, tow, sats))
    return epochs


# ---------------------------------------------------------------- navigation
def _num(s):
    s = s.strip().replace("D", "E").replace("d", "e")
    return float(s) if s else 0.0


def read_nav(path, systems=("G", "C")):
    """Return (ephemerides {sat: [dict, ...]}, header {'ion_gps': (a, b)}).

    Field order follows the RINEX 3.04 navigation record (8 lines for
    GPS and BeiDou). BeiDou times are in BDT, as broadcast.
    """
    eph, hdr = {}, {}
    with open(path) as f:
        a = b = None
        for line in f:
            label = line[60:].strip()
            if label == "IONOSPHERIC CORR":
                key = line[:4]
                vals = [_num(line[5 + 12 * i: 17 + 12 * i]) for i in range(4)]
                if key == "GPSA":
                    a = vals
                elif key == "GPSB":
                    b = vals
            elif label == "END OF HEADER":
                break
        hdr["ion_gps"] = (a, b)
        lines = f.readlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        sys = line[0]
        nlines = {"G": 8, "C": 8, "E": 8, "J": 8, "I": 8, "R": 4, "S": 4}.get(sys, 1)
        if sys in systems and line[1:3].strip().isdigit():
            rec = lines[i:i + nlines]
            y, mo, d, h, mi, s = (int(v) for v in rec[0][4:23].split())
            toc_t = dt.datetime(y, mo, d, h, mi, s)
            v = [_num(rec[0][23 + 19 * k: 42 + 19 * k]) for k in range(3)]
            for r in rec[1:]:
                v += [_num(r[4 + 19 * k: 23 + 19 * k]) for k in range(4)]
            e = dict(sat=line[:3], sys=sys, af0=v[0], af1=v[1], af2=v[2],
                     iode=v[3], crs=v[4], deltan=v[5], m0=v[6],
                     cuc=v[7], e=v[8], cus=v[9], sqrta=v[10],
                     toe=v[11], cic=v[12], omega0=v[13], cis=v[14],
                     i0=v[15], crc=v[16], omega=v[17], omegadot=v[18],
                     idot=v[19], week=v[21],
                     sva=v[23], health=v[24], tgd=v[25])
            # toc as seconds of week in the satellite's own time system
            if sys == "C":
                # BDT week 0 started 2006-01-01; toc is given in BDT
                d0 = toc_t - dt.datetime(2006, 1, 1)
            else:
                d0 = toc_t - GPS_EPOCH
            e["toc"] = (d0.days % 7) * 86400 + d0.seconds
            e["toc_week"] = d0.days // 7
            eph.setdefault(e["sat"], []).append(e)
        i += nlines
    return eph, hdr
