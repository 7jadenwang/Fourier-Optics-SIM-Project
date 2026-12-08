"""Replaceable hybrid illumination provider; no relay optics are propagated."""
from dataclasses import dataclass
from typing import Protocol
import numpy as np
from .config import Grid, SimulationConfig


@dataclass
class IlluminationResult:
    # Scalar complex components in the shared s-polarization basis.
    field1: np.ndarray
    field2: np.ndarray
    intensity: np.ndarray
    grid: Grid
    pupil: dict

    @property
    def phase(self):
        field = self.field1 + self.field2
        return np.ma.masked_where(abs(field) < 1e-8 * max(1, abs(field).max()), np.angle(field))


class IlluminationProvider(Protocol):
    def __call__(self, grid: Grid, config: SimulationConfig,
                 angle_deg: float, phase_deg: float) -> IlluminationResult: ...


def two_beam(grid, config, angle_deg, phase_deg):
    theta, phase = np.deg2rad([angle_deg, phase_deg])
    # a²+b²=1, 2ab=m. m=0 means the second beam has zero amplitude.
    a = np.sqrt((1 + np.sqrt(1 - config.modulation**2)) / 2)
    b = config.modulation / (2 * a)
    argument = np.pi * config.pattern_frequency * (np.cos(theta) * grid.x[None, :] + np.sin(theta) * grid.y[:, None])
    e1 = a * np.exp(1j * (argument + phase / 2))
    e2 = b * np.exp(-1j * (argument + phase / 2))
    intensity = abs(e1 + e2)**2
    pupil = {'model': 'two ideal symmetric s-polarized pupil modes; no finite spot or relay propagation',
        'angle_deg': angle_deg, 'phase_deg': phase_deg,
        'pattern_frequency_cycles_per_um': config.pattern_frequency,
        'beam_na': config.beam_na,
        'beam_angle_rad': float(np.arcsin(config.beam_na / config.specimen_index)),
        'positions_na': [[float(sign * config.beam_na * np.cos(theta)), float(sign * config.beam_na * np.sin(theta))] for sign in (1, -1)],
        's_polarization_xyz': [-float(np.sin(theta)), float(np.cos(theta)), 0.0],
        'amplitudes': [float(a), float(b)], 'analytic_mean_intensity': 1.0}
    return IlluminationResult(e1, e2, intensity, grid, pupil)
