"""Run physical sampling / finite-kernel convergence: python -m sim_forward.validation."""
from dataclasses import replace
import json
import numpy as np
from .config import SimulationConfig, Grid
from .optics import detection
from .illumination import two_beam
from .acquisition import blur, integrate_pixels


def convergence():
    base = SimulationConfig(camera_shape=(96, 96))
    images = {}
    for sampling in (4, 8):
        c = replace(base, oversampling=sampling)
        g = Grid.from_config(c)
        x, y = np.meshgrid(g.x, g.y)
        # Smooth, grid-independent physical object; no peak renormalization.
        specimen = np.exp(-((x-.13)**2+(y+.07)**2)/(2*.12**2))
        specimen += .7*np.exp(-((x+.17)**2+(y-.11)**2)/(2*.08**2))
        o = detection(c)
        illum = two_beam(g, c, 60, 120).intensity
        images[sampling] = integrate_pixels(blur(specimen*illum, o.psf), sampling)
    error = float(np.linalg.norm(images[8]-images[4]) / np.linalg.norm(images[8]))
    c = replace(base, oversampling=4, psf_extent_factor=2)
    g = Grid.from_config(c)
    x, y = np.meshgrid(g.x, g.y)
    specimen = np.exp(-((x-.13)**2+(y+.07)**2)/(2*.12**2))
    specimen += .7*np.exp(-((x+.17)**2+(y-.11)**2)/(2*.08**2))
    larger = detection(c)
    wide_kernel_image = integrate_pixels(blur(specimen*two_beam(g, c, 60, 120).intensity, larger.psf), 4)
    kernel_error = float(np.linalg.norm(wide_kernel_image-images[4]) / np.linalg.norm(wide_kernel_image))
    small = detection(base)
    n = small.psf.shape[0]; center = larger.psf.shape[0]//2
    retained = float(larger.psf[center-n//2:center+n//2+1, center-n//2:center+n//2+1].sum())
    report = {'representative': '96×96 camera, two physical Gaussian features, SIM 60°/120°',
              'sampling_4_to_8_relative_L2_error': error, 'sampling_limit': .01,
              'kernel_extent_1_to_2_relative_L2_error': kernel_error,
              'small_kernel_energy_fraction_in_doubled_kernel': retained}
    if error >= .01 or kernel_error >= .01:
        raise AssertionError(json.dumps(report, indent=2))
    return report


if __name__ == '__main__':
    print(json.dumps(convergence(), indent=2))
