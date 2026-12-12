# SPDX-License-Identifier: BSD-3-Clause
"""Overscan, bias, dark, flat and cosmic-ray steps, built on ccdproc.

Follows the ideas of the Astropy CCD Data Reduction Guide (Craig & Chambers).
This is a teaching pipeline. It is NOT a replacement for STScI's calstis.
"""
import astropy.units as u
import ccdproc
import numpy as np
from astropy.stats import mad_std

from .io import gain_of

# STIS full-frame layout as 0-based numpy slices [rows, columns]
TRIM = (slice(20, 1044), slice(19, 1043))
OVERSCAN_COLS = slice(1046, 1059)  # trailing serial overscan, edges avoided


def remove_overscan(frame):
    """Subtract the row-by-row overscan level, then trim to 1024x1024."""
    out = ccdproc.subtract_overscan(
        frame, overscan=frame[:, OVERSCAN_COLS], overscan_axis=1, median=True
    )
    return ccdproc.trim_image(out[TRIM])


def clipped_combine(frames, low=5, high=5):
    """Sigma-clipped average using the median and MAD as robust estimators."""
    if len(frames) < 3:
        raise ValueError("Sigma clipping needs at least 3 frames to be meaningful")
    return ccdproc.combine(
        frames,
        method="average",
        sigma_clip=True,
        sigma_clip_low_thresh=low,
        sigma_clip_high_thresh=high,
        sigma_clip_func=np.ma.median,
        sigma_clip_dev_func=mad_std,
        mem_limit=2e9,
    )


def read_noise(bias_a, bias_b):
    """Estimate read noise (electrons) from the difference of two bias frames."""
    # Use the raw pixels: overscan subtraction would add its own row noise.
    diff = bias_a.data[TRIM] - bias_b.data[TRIM]
    diff = diff - np.median(diff, axis=1, keepdims=True)
    return float(mad_std(diff) / np.sqrt(2) * gain_of(bias_a))


def make_master_bias(bias_frames):
    """Combine overscan-subtracted bias frames (DN)."""
    return clipped_combine([remove_overscan(f) for f in bias_frames])


def make_master_dark(dark_frames, master_bias):
    """Combine darks as a rate (DN per second), so they scale to any exposure."""
    rates = []
    for frame in dark_frames:
        exptime = float(frame.meta["EXPTIME"])
        if exptime <= 0:
            raise ValueError("Dark frame has zero exposure time")
        out = ccdproc.subtract_bias(remove_overscan(frame), master_bias)
        rates.append(out.divide(exptime, handle_meta="first_found"))
    return clipped_combine(rates)


def calibrate(frame, master_bias, master_dark=None, flat=None):
    """Return (image in electrons, dict of the image after every step in DN).

    flat is an optional normalised 1024x1024 CCDData.
    """
    steps = {"raw": frame}
    out = steps["overscan"] = remove_overscan(frame)
    out = steps["bias"] = ccdproc.subtract_bias(out, master_bias)
    if master_dark is not None:
        exptime = float(frame.meta["EXPTIME"])
        scaled = master_dark.multiply(exptime, handle_meta="first_found")
        out = steps["dark"] = ccdproc.subtract_bias(out, scaled)
    if flat is not None:
        out = steps["flat"] = ccdproc.flat_correct(out, flat, norm_value=1.0)
    electrons = ccdproc.gain_correct(out, gain_of(frame) * u.electron / u.adu)
    return electrons, steps


def reject_cosmic_rays(frames, readnoise):
    """Combine calibrated science reads (electrons) without cosmic rays.

    With 3 or more reads: sigma clipping. With 1 or 2 reads: L.A.Cosmic
    (van Dokkum 2001, via astroscrappy) on each read, then an average.
    All reads must be the same pointing and exposure time.
    """
    if len(frames) >= 3:
        return clipped_combine(frames)
    cleaned = [
        ccdproc.cosmicray_lacosmic(
            f, readnoise=readnoise, gain=1.0, gain_apply=False, sigclip=5
        )
        for f in frames
    ]
    data = np.mean([c.data for c in cleaned], axis=0)
    out = cleaned[0].copy()
    out.data = data
    return out
