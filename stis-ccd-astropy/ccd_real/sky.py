# SPDX-License-Identifier: BSD-3-Clause
"""Sky background estimation."""
import astropy.units as u
from astropy.stats import sigma_clipped_stats


def subtract_sky(image, sigma=3.0, maxiters=5):
    """Subtract one constant sky level; return (image, median_sky, std).

    Suitable for sparse fields. A large galaxy or nebula filling the frame
    would be counted as sky, so inspect the result.
    """
    mask = image.mask
    _, median, std = sigma_clipped_stats(
        image.data, mask=mask, sigma=sigma, maxiters=maxiters
    )
    out = image.subtract(median * u.Unit(image.unit), handle_meta="first_found")
    return out, float(median), float(std)
