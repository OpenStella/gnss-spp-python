# GNSS single point positioning in Python

Calculates a walking track from a raw u-blox recording (GPS L1 C/A + BeiDou B1I).
Everything from the raw `.ubx` file to the accuracy table is our own Python code.
The only library is numpy. Course project for SE5227 Satellite Navigation.

## Results

A 32-minute walk on campus with trees and buildings, 1,945 epochs. Errors are measured
against the receiver's own dual-frequency track.

| Method | Horizontal error, 95 % | Vertical error, 95 % |
|---|---|---|
| Weighted least squares, GPS only | 14.6 m | 24.8 m |
| + BeiDou | 9.9 m | 19.4 m |
| + C/N0 mask and RAIM | 7.1 m | 14.2 m |
| Extended Kalman filter with Doppler | **4.6 m** | **8.5 m** |

Our baseline agrees with RTKLIB 2.4.3 b34 to 8 cm (median, horizontal).

## Run

    pip install numpy
    python3 main.py                     # all results, about 1 minute
    python3 tests/check_decoder.py      # compare our decoder with RTKLIB convbin

## Structure

    main.py                     runs all the steps in order
    data/campus.ubx             our recording (zedf9p_campus_20261216_164440.ubx)
    results/                    one CSV track per method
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
        navigation.py             NavigationData: choose the right orbit for each epoch
      corrections/              3. CORRECTIONS
        coordinates.py            ECEF, latitude/longitude, East-North-Up, Sagnac
        atmosphere.py             Klobuchar, Saastamoinen
      positioning/              4. POSITION
        observation.py            ObservationModel: corrected observations and weights
        spp.py                    SppSolver: Gauss-Newton WLS, chi-square test, RAIM
        smoothing.py              HatchFilter: carrier-smoothed pseudorange
        kalman.py                 ExtendedKalmanFilter, KalmanPositioner
        stops.py                  StopDetector: when to use ZUPT
        solution.py               Solution, DOP
      analysis/                 5. ANALYSIS
        accuracy.py               errors against the receiver's own track
        export.py                 accuracy table and CSV files
    tests/                      decoder check; the convbin files are used only here

## Methods

| Method | Result name | Class | Lesson |
|---|---|---|---|
| 1 Gauss-Newton WLS, GPS only | gps_only | SppSolver | 7, 9.3 |
| 2 GPS + BeiDou (baseline) | baseline | SppSolver | 7.6, 9.3 |
| 3 WLS without Klobuchar | no_ionosphere | SppSolver | 8.4 |
| 4 Ordinary least squares | equal_weights | SppSolver | 7.3 |
| 7 C/N0 mask | signal_mask | SppSolver | 8.6 |
| 8 C/N0 mask + RAIM | mask_raim | SppSolver | 7.6 |
| 9 Hatch filter | hatch_smoothing | HatchFilter | 10.1 |
| 10 EKF, pseudorange only | kalman_pseudorange | KalmanPositioner | 11.1 |
| 11 EKF + Doppler | kalman_doppler | KalmanPositioner | 5.6, 11.1 |
| 12 EKF + Doppler + ZUPT | kalman_doppler_zupt | KalmanPositioner, StopDetector | 11.3 |

Methods 5 (GLONASS) and 6 (ionosphere-free) were run in RTKLIB 2.4.3 b34, not in this code.
