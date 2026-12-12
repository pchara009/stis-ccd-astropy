"""Tests on tiny synthetic stand-ins with the STIS raw layout (no download needed)."""
import numpy as np
import pytest
from astropy.io import fits

from ccd_real import reduction, sky
from ccd_real.io import read_stis_raw

rng = np.random.default_rng(1)


def fake_raw(path, exptime, signal, reads=1, cosmic=False):
    primary = fits.PrimaryHDU()
    primary.header["CCDAMP"] = "D"
    primary.header["CCDGAIN"] = 1
    hdus = [primary]
    for i in range(reads):
        data = 1500 + rng.normal(0, 4, (1044, 1062))
        data[reduction.TRIM] += signal
        if cosmic and i == 0:
            data[500, 500] += 5000
        hdu = fits.ImageHDU(data.astype("float32"), name="SCI", ver=i + 1)
        hdu.header["EXPTIME"] = exptime
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path)
    return read_stis_raw(path)


def test_full_chain(tmp_path):
    bias = fake_raw(tmp_path / "b.fits", 0, 0, reads=3)
    dark = fake_raw(tmp_path / "d.fits", 100, 10, reads=3)
    sci = fake_raw(tmp_path / "s.fits", 50, 105, reads=3, cosmic=True)

    master_bias = reduction.make_master_bias(bias)
    master_dark = reduction.make_master_dark(dark, master_bias)
    frames = [reduction.calibrate(f, master_bias, master_dark)[0] for f in sci]
    combined = reduction.reject_cosmic_rays(frames, readnoise=4)

    assert combined.data.shape == (1024, 1024)
    assert np.median(combined.data) == pytest.approx(100, abs=0.5)
    assert combined.data[500, 500] < 150  # cosmic ray rejected
    flattened, level, _ = sky.subtract_sky(combined)
    assert level == pytest.approx(100, abs=0.5)
    assert np.median(flattened.data) == pytest.approx(0, abs=0.5)
    assert reduction.read_noise(bias[0], bias[1]) == pytest.approx(4, rel=0.05)

    # fewer than 3 reads: L.A.Cosmic branch
    two = reduction.reject_cosmic_rays(frames[:2], readnoise=4)
    assert two.data[500, 500] < 150


def test_flat_and_matching(tmp_path):
    from astropy.nddata import CCDData
    from ccd_real.io import read_matching

    bias = fake_raw(tmp_path / "b.fits", 0, 0, reads=3)
    sci = fake_raw(tmp_path / "s.fits", 50, 100)
    flat = CCDData(np.full((1024, 1024), 0.5), unit="adu")
    flat.data[:, 512:] = 1.0
    master = reduction.make_master_bias(bias)
    out, _ = reduction.calibrate(sci[0], master, flat=flat)
    assert np.median(out.data[:, :512]) == pytest.approx(200, abs=1)
    assert read_matching([tmp_path / "b.fits"], gain=4) == []
