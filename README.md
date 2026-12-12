# CCD reduction with Astropy on real Hubble data

Bias, darks, sigma clipping, cosmic rays and sky subtraction, shown on real
HST/STIS CCD frames instead of simulated images.

An independent, non-commercial learning project. It is **not** an official
Astropy, STScI or NASA product.

## Status
The reduction code is tested on synthetic stand-ins with the STIS file layout.
<!-- Update this after your first successful run on MAST data. -->
It has not yet been validated on real frames or against `calstis`.

## Quick start
```bash
pip install -r requirements.txt
pytest
python scripts/download_data.py search "NGC 6397"
python scripts/download_data.py get <obs_id>
jupyter lab notebooks/01_real_data_reduction.ipynb
```
Choose a sparse field, a full-frame unbinned image and, ideally, 3 or more reads.
All frames must share the same gain.

## Layout
| Path | Contents |
|---|---|
| `ccd_real/io.py` | read raw files into `CCDData` |
| `ccd_real/reduction.py` | overscan, bias, dark, flat, cosmic rays |
| `ccd_real/sky.py` | sigma-clipped sky |
| `ccd_real/plots.py` | display |
| `scripts/download_data.py` | MAST search and download |
| `notebooks/` | walkthrough |
| `tests/` | offline tests |

## Flat fields
The science header keyword `PFLTFILE` names STScI's reference flat. Fetch it with
the CRDS tools as in STScI's calstis notebook, then load the SCI extension as a
`CCDData` and pass it as `calibrate(..., flat=flat)`.

## Limitations
No uncertainty propagation, data-quality flags, CTI correction or flux calibration.

## Credits, license, AI use
See [REFERENCES.md](REFERENCES.md). Code is BSD-3-Clause. The first draft was
written with help from an AI assistant (Claude).
