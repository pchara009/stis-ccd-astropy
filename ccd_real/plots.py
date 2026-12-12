# SPDX-License-Identifier: BSD-3-Clause
"""Plotting with astropy.visualization."""
import matplotlib.pyplot as plt
import numpy as np
from astropy.visualization import ImageNormalize, ZScaleInterval


def show(images, titles):
    """Show images side by side, each with its own zscale stretch."""
    fig, axes = plt.subplots(1, len(images), figsize=(5 * len(images), 4.5), squeeze=False)
    for ax, image, title in zip(axes[0], images, titles):
        data = np.asarray(getattr(image, "data", image))
        norm = ImageNormalize(data, interval=ZScaleInterval())
        artist = ax.imshow(data, origin="lower", cmap="gray", norm=norm)
        ax.set_title(title)
        fig.colorbar(artist, ax=ax, fraction=0.046)
    fig.tight_layout()
    return fig
