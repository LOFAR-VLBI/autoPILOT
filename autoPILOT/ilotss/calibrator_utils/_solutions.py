"""Shared station selection and polarisation-delay calculations."""

import numpy as np


def is_station_of_interest(ant_name):
    return ant_name.startswith('RS') or ant_name.startswith('CS')


def yy_to_delay_ns(freq_hz, yy_phase):
    """Fit the finite YY phase samples and return the X-Y delay in nanoseconds.

    The radio convention is φ(ν) = −2π τ ν, so τ = −slope / (2π).
    Return NaN when fewer than two finite channels are available.
    """
    mask = np.isfinite(freq_hz) & np.isfinite(yy_phase)
    f, p = freq_hz[mask], yy_phase[mask]
    if len(f) < 2:
        return np.nan
    slope, _intercept = np.polyfit(f, np.unwrap(p), 1)
    return -slope / (2.0 * np.pi) * 1e9   # nanoseconds
