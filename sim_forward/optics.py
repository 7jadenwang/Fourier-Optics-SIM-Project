"""Intensity detection optics, distinct from coherent excitation fields."""
from dataclasses import dataclass
from types import SimpleNamespace
from functools import lru_cache
import numpy as np
from scipy.special import j1
import psfmodels


@dataclass(frozen=True)
class OpticalResponse:
    psf: np.ndarray
    otf: np.ndarray # how strongly the microscope transmits each spatial frequency.
    scalar_psf: np.ndarray
    frequencies: np.ndarray
    pixel_um: float #	Internal sampling distance in µm
    metadata: dict


def centered_otf(psf):
    return np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(psf)))


def detection(config):
    # Exclude acquisition/specimen/noise settings from the optical cache key.
    return _detection(config.camera_shape, config.oversampling, config.camera_pitch_um,
        config.magnification, config.emission_um, config.na, config.immersion_index,
        config.coverslip_index, config.specimen_index, config.coverslip_um, config.psf_extent_factor)


@lru_cache(maxsize=4)
def _detection(shape, sampling, pitch, magnification, emission, na, ni, ng, ns, thickness, extent):
    config = SimpleNamespace(camera_shape=shape, oversampling=sampling,
        internal_pixel_um=pitch/magnification/sampling, emission_um=emission, na=na,
        immersion_index=ni, coverslip_index=ng, specimen_index=ns, coverslip_um=thickness,
        psf_extent_factor=extent)
    n = int(np.ceil(max(config.camera_shape) * config.oversampling * config.psf_extent_factor))
    n += 1 - n % 2
    params = {'NA': config.na, 'ng0': config.coverslip_index, 'ng': config.coverslip_index,
        'ni0': config.immersion_index, 'ni': config.immersion_index,
        'ns': config.specimen_index, 'tg': config.coverslip_um, 'tg0': config.coverslip_um,
        'sf': 1}
    psf = np.asarray(psfmodels.vectorial_psf(zv=[0.0], nx=n, dxy=config.internal_pixel_um,
        pz=0.0, wvl=config.emission_um, params=params, normalize=False)).reshape(n, n)
    if not np.isfinite(psf).all() or psf.min() < -1e-12 or psf.sum() <= 0:
        raise RuntimeError('psfmodels returned an invalid vectorial PSF (no backend substitution)')
    psf = np.maximum(psf, 0)
    psf /= psf.sum()
    xy = (np.arange(n) - n // 2) * config.internal_pixel_um
    r = np.hypot(xy[:, None], xy[None, :])
    v = 2 * np.pi * config.na / config.emission_um * r
    amplitude = np.ones_like(v)
    np.divide(2 * j1(v), v, out=amplitude, where=v != 0)
    scalar = amplitude**2
    scalar /= scalar.sum()
    otf = centered_otf(psf)
    for arr in (psf, scalar, otf):
        arr.setflags(write=False)
    return OpticalResponse(psf, otf, scalar, np.fft.fftshift(np.fft.fftfreq(n, config.internal_pixel_um)),
        config.internal_pixel_um, {'backend': 'psfmodels.vectorial_psf', 'version': psfmodels.__version__,
        'params': params, 'zv_um': 0.0, 'pz_um': 0.0, 'kernel_shape': [n, n],
        'normalization': 'discrete intensity unit sum', 'boundary': 'zero outside specimen; linear convolution',
        'OTF_convention': 'fftshift(fft2(ifftshift(psf))); complex DC = 1',
        'scalar_reference': 'circular-pupil Airy intensity (not used for acquisition)'})
