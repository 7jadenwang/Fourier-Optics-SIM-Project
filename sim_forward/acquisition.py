"""Forward fluorescence formation, linear convolution, and camera sampling."""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.signal import fftconvolve
from .config import Grid
from .specimen import synthetic
from .illumination import two_beam
from .optics import detection, OpticalResponse


@dataclass
class SimulationResult:
    config: object
    grid: Grid
    specimen: object
    optics: OpticalResponse
    illumination: np.ndarray
    representative_fields: np.ndarray
    emitted_first: np.ndarray
    detected_first: np.ndarray
    widefield_signal: np.ndarray
    sim_signal: np.ndarray
    widefield_expected: np.ndarray
    sim_expected: np.ndarray
    widefield_noisy: np.ndarray
    sim_noisy: np.ndarray
    metadata: dict


def blur(emitted, psf):
    # 'same' crops full *linear* convolution; odd PSF gives unambiguous centering.
    return np.maximum(fftconvolve(emitted, psf, mode='same'), 0.0)


def integrate_pixels(image, oversampling):
    h, w = image.shape
    if h % oversampling or w % oversampling:
        raise ValueError('Internal image dimensions must be divisible by oversampling')
    # Area integral / camera pixel area. signal_electrons includes that area.
    return image.reshape(h // oversampling, oversampling, w // oversampling, oversampling).mean(axis=(1, 3))


def camera_noise(expected, read_noise, rng):
    expected = np.asarray(expected)
    if not np.isfinite(expected).all() or np.any(expected < 0) or not np.isfinite(read_noise) or read_noise < 0:
        raise ValueError('Noise requires finite nonnegative expectation and read-noise sigma')
    return rng.poisson(expected).astype(float) + rng.normal(0, read_noise, expected.shape)


def simulate(config, specimen=None, provider=two_beam):
    start = perf_counter()
    grid = Grid.from_config(config)
    specimen = synthetic(grid, config.seed) if specimen is None else specimen
    if specimen.data.shape != grid.shape:
        raise ValueError('Processed specimen must match the internal grid')
    optical = detection(config)
    wf = integrate_pixels(blur(specimen.data, optical.psf), config.oversampling) * config.signal_electrons
    signal = np.empty((3, 3, *config.camera_shape), dtype=float)
    patterns = np.empty((3, 3, *grid.shape), dtype=np.float32)
    mapping = []
    for a, angle in enumerate(config.angles_deg):
        for p, phase in enumerate(config.phases_deg):
            illum = provider(grid, config, angle, phase)
            if illum.intensity.shape != grid.shape or not np.isfinite(illum.intensity).all() or np.any(illum.intensity < 0):
                raise ValueError('Illumination provider returned invalid intensity')
            patterns[a, p] = illum.intensity
            emitted = specimen.data * illum.intensity
            detected = blur(emitted, optical.psf)
            signal[a, p] = integrate_pixels(detected, config.oversampling) * config.signal_electrons
            if a == 0 and p == 0:
                first_fields = np.stack([illum.field1, illum.field2])
                first_emitted, first_detected = emitted, detected
            mapping.append({'frame': 3 * a + p, 'angle_index': a, 'phase_index': p,
                            'angle_deg': angle, 'phase_deg': phase, 'pupil': illum.pupil})
    wf_expected = wf + config.background_electrons
    sim_expected = signal + config.background_electrons
    rng = np.random.default_rng(config.seed)
    wf_noisy = camera_noise(wf_expected, config.read_noise_electrons, rng)
    sim_noisy = camera_noise(sim_expected, config.read_noise_electrons, rng)
    metadata = {'stack_axes': ['angle', 'phase', 'y', 'x'], 'tiff_frame_mapping': mapping,
        'units': {'length': 'µm', 'frequency': 'cycles/µm', 'camera': 'detected electrons',
                  'specimen': 'relative density', 'field': 'relative s-polarized electric amplitude'},
        'seed': config.seed, 'exposure': 'Each SIM frame equals one widefield exposure; nine SIM frames use 9× total exposure.',
        'field_storage': 'Two complex s-basis beam components for first angle/phase; vector = component × metadata polarization. All intensities stored.',
        'boundary': 'zero extension outside finite field; edge signal loss is physical in this model',
        'assumptions': 'thin stationary linear fluorescence; in focus; ideal objective; no reconstruction or relay propagation',
        'simulation_seconds': perf_counter() - start}
    return SimulationResult(config, grid, specimen, optical, patterns, first_fields, first_emitted,
        first_detected, wf, signal, wf_expected, sim_expected, wf_noisy, sim_noisy, metadata)
