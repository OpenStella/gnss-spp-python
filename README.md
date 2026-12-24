# GNSS single point positioning in Python

Calculates a walking track from a raw u-blox recording with four satellite systems:
GPS L1 C/A, BeiDou B1I, Galileo E1 and QZSS L1 C/A. Decoding, corrections, positioning, checks and
plots are our own Python code. The libraries are numpy and matplotlib (only for the plots).
Course project for SE5227 Satellite Navigation.

## Results

A 32-minute walk on campus with trees and buildings, 1,945 seconds. The numbers are differences to
the receiver's own dual-frequency track, in 1,728 seconds where the receiver reports an error below 3 m.
There is no surveyed point, so this is not the error to the true position.

| Method | Result name | Horizontal, 95 % | Vertical, 95 % |
|---|---|---|---|
| Weighted least squares, GPS only | gps_only | 21.0 m | 42.2 m |
| + BeiDou, Galileo, QZSS | four_systems | 19.1 m | 33.8 m |
| + weights from the signal strength (C/N0) | signal_weights | 6.8 m | 12.2 m |
| + RAIM | signal_weights_raim | 5.4 m | 10.4 m |
| Kalman filter, pseudorange only | kalman_pseudorange | 4.8 m | 7.8 m |
| Kalman filter + Doppler | kalman_doppler | 4.0 m | 5.5 m |
| **+ C/N0 mask, 30 dB-Hz (final method)** | final | **3.75 m** | **4.25 m** |

Tested, but not used in the final method:

| Test | Result name | Horizontal, 95 % |
|---|---|---|
| Ordinary least squares, equal weights | equal_weights | 21.8 m |
| Weights from the elevation | elevation_weights | 19.2 m |
| RAIM + Hatch filter | hatch_smoothing | 5.4 m |
| Kalman filter + Doppler + ZUPT | kalman_doppler_zupt | 4.0 m |
| Final method + backward pass (RTS smoother) | final_backward | 3.6 m, but vertical is worse: 4.25 → 4.65 m |

With the same settings, 95 % of our positions are within 1.8 cm of RTKLIB (EX 2.5.1).

How far can we trust 3.75 m? `main.py` prints these too:

- The difference follows the signal strength (r = -0.45) more than the satellite geometry (PDOP, r = 0.21).
  This comes from the rooftop. Without it both links are about equally weak (-0.30 and 0.34).
- 3.75 m is for the seconds where the receiver reports an error below 3 m. With every second: 6.76 m.
- Standing still for 43 s, East / North / Up scatter is 0.59 / 0.54 / 0.42 m (least squares: 1.51 / 1.14 / 4.86 m).

## Run

    pip install -r requirements.txt
    python3 main.py                     # all results and plots, about 2 minutes
    python3 tests/check_decoder.py      # compare our decoder with RTKLIB convbin
    python3 tests/check_backward.py     # compare the backward pass with one big least-squares fit

## Plots

`main.py` saves these in `results/figures/`:

| File | Shows | Slide |
|---|---|---|
| measurement_statistics.png | pseudorange, Doppler, carrier phase, C/N0 | A11 |
| sky.png | all satellites above us at one moment | 3. Check measurements |
| rtklib_check.png | distance to RTKLIB, with and without the two bugs | 8. Verify code, A10 |
| improvement.png | 95 % limit after each step | 9. Compare with receiver |
| track.png | our track and the receiver's own track | 10. Explain errors |
| difference_over_time.png | where the differences are large | 10. Explain errors |
| signal_or_geometry.png | difference against C/N0 and against PDOP | 10. Explain errors, A16 |
| track_differences.png | where and when we are far from the receiver | 10. Explain errors |
| reference_limits.png | 95 % value for other limits of the reference | A7, A16 |
| standing_still.png | scatter while we stood still | A16 |

## Structure

    main.py                     runs all the steps in order
    data/campus.ubx             our recording (zedf9p_campus_20261216_164440.ubx)
    data/galileo_qzss.nav       Galileo and QZSS orbits, converted from our recording by RTKLIB convbin
    results/                    one CSV track per method, and the figures
    gnss/
      config.py                 the settings of every experiment
      constants.py
      ubx/                      1. DECODE the raw file
        reader.py                 UbxReader: split the file into messages, Fletcher checksum
        bits.py                   BitField: read numbers from the navigation bits
        measurements.py           MeasurementDecoder: pseudorange, Doppler, phase, C/N0 (RAWX)
        gps_nav.py                GpsNavDecoder: GPS LNAV orbits, Klobuchar values (SFRBX)
        beidou_nav.py             BeidouNavDecoder: BeiDou D1 orbits (SFRBX)
        receiver_track.py         the receiver's own track, reference only (NAV-PVT)
        recording.py              Recording: gives each message to the right decoder
      satellites/               2. SATELLITES
        ephemeris.py              Ephemeris: Kepler orbit, clock, relativity, TGD
        orbit_file.py             read the Galileo and QZSS orbits
        navigation.py             NavigationData: choose the right orbit for each epoch
      corrections/              3. CORRECTIONS
        coordinates.py            ECEF, latitude/longitude, East-North-Up, Sagnac
        atmosphere.py             Klobuchar, Saastamoinen
      positioning/              4. POSITION
        observation.py            ObservationModel: corrected observations and weights
        spp.py                    SppSolver: Gauss-Newton WLS, chi-square test, RAIM
        smoothing.py              HatchFilter: carrier-smoothed pseudorange
        kalman.py                 ExtendedKalmanFilter, KalmanPositioner
        backward.py               backward pass after the walk (RTS smoother), extra test
        stops.py                  StopDetector: when to use ZUPT
        solution.py               Solution, DOP
      analysis/                 5. ANALYSIS
        statistics.py             numbers about the measurements, what the checks remove
        verification.py           comparison with RTKLIB
        accuracy.py               differences to the receiver's own track
        quality.py                causes of the differences, trust in the numbers
        plots.py                  all figures
        export.py                 result table and CSV files
    tests/                      decoder check; reference files from RTKLIB

GLONASS and the ionosphere-free combination (slide A4) were tested separately and are not in this code.
