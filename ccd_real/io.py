# SPDX-License-Identifier: BSD-3-Clause
"""Read raw STIS/CCD files into astropy CCDData objects."""
from astropy.io import fits
from astropy.nddata import CCDData


def read_stis_raw(path):
    """Return one CCDData (in DN) per SCI extension of a raw STIS/CCD file.

    A raw file can hold several reads (CR-SPLIT or repeat exposures).
    Only full-frame, unbinned, amplifier D data are accepted, because the
    overscan regions used later are specific to that layout.
    """
    frames = []
    with fits.open(path) as hdul:
        primary = hdul[0].header
        for hdu in hdul:
            if hdu.name != "SCI":
                continue
            if hdu.data is None or hdu.data.shape != (1044, 1062):
                raise ValueError(f"{path}: expected a full-frame 1062x1044 image")
            if primary.get("CCDAMP", "D").strip() != "D":
                raise ValueError(f"{path}: only amplifier D is supported")
            meta = primary.copy()
            meta.extend(hdu.header, update=True)
            frames.append(CCDData(hdu.data.astype("float32"), unit="adu", meta=meta))
    if not frames:
        raise ValueError(f"{path}: no SCI extension found")
    return frames


def read_many(paths):
    """Read several raw files into one flat list of frames."""
    return [frame for path in paths for frame in read_stis_raw(path)]


def read_matching(paths, gain):
    """Read calibration files, skipping (and reporting) unusable or mismatched ones."""
    frames = []
    for path in paths:
        try:
            new = read_stis_raw(path)
        except ValueError as error:
            print(f"Skipped: {error}")
            continue
        if gain_of(new[0]) != gain:
            print(f"Skipped: {path} has a different gain")
            continue
        frames.extend(new)
    return frames


def gain_of(frame):
    """Gain in electrons per DN. ATODGAIN is preferred, CCDGAIN is the fallback."""
    gain = frame.meta.get("ATODGAIN", 0) or frame.meta.get("CCDGAIN", 0)
    if gain <= 0:
        raise ValueError("No usable gain keyword in header")
    return float(gain)
