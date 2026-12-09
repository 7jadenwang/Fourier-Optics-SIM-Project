"""Physical settings; all lengths are in micrometres, frequencies in cycles/µm."""
from dataclasses import dataclass, asdict
import math
import numpy as np


@dataclass(frozen=True)
class SimulationConfig:
    excitation_um: float = 0.488 # connects the illumination pattern’s spatial frequency to the required beam angles.
    emission_um: float = 0.520 # determines the detection blur together with the objective’s numerical aperture.
    na: float = 1.40
    
    ## Block 1: Camera settings block.
    magnification: float = 100.0
    camera_pitch_um: float = 6.5
    camera_shape: tuple[int, int] = (256, 256)
    oversampling: int = 4
    
    ## Block 2: Refractive indices and coverslip thickness
    ## Values are input for the PSF model
    immersion_index: float = 1.515 #Medium between the objective and coverslip
    coverslip_index: float = 1.515
    specimen_index: float = 1.515
    coverslip_um: float = 170.0
    
    angles_deg: tuple[float, ...] = (0.0, 60.0, 120.0)
    phases_deg: tuple[float, ...] = (0.0, 120.0, 240.0)

    ## Block 3: Illumination settings
    ## For each illumination I = 1+m * cos(2*pi*f(x*cos+y*sin)+phase)
    modulation: float = 0.8
    frequency_fraction: float = 0.8

    ## Signal, background, and read noise
    ## N_measured = Poisson (N_signal+N_background)+ Gaussian(0,N_read**2)
    signal_electrons: float = 1000.0
    background_electrons: float = 5.0
    read_noise_electrons: float = 2.0
    seed: int = 12345
    psf_extent_factor: float = 1.0

    def __post_init__(self):
        for name in ('camera_shape', 'angles_deg', 'phases_deg'):
            object.__setattr__(self, name, tuple(getattr(self, name)))
        for name in ('excitation_um', 'emission_um', 'na', 'magnification',
                     'camera_pitch_um', 'immersion_index', 'coverslip_index',
                     'specimen_index', 'coverslip_um', 'psf_extent_factor'):
            x = getattr(self, name)
            if not math.isfinite(x) or x <= 0:
                raise ValueError(f'{name} must be finite and positive')
        if self.na >= min(self.immersion_index, self.coverslip_index, self.specimen_index):
            raise ValueError('NA must be below all refractive indices')
        if (len(self.camera_shape) != 2 or any(type(n) is not int or n < 2 for n in self.camera_shape)
                or type(self.oversampling) is not int or self.oversampling < 1):
            raise ValueError('camera_shape needs two integers >=2; oversampling a positive integer')
        if not math.isfinite(self.modulation) or not 0 <= self.modulation <= 1:
            raise ValueError('modulation must be in [0, 1]')
        if not math.isfinite(self.frequency_fraction) or not 0 < self.frequency_fraction <= 1:
            raise ValueError('frequency_fraction must be in (0, 1]')
        if self.beam_na > self.na:
            raise ValueError('Excitation beams lie outside objective NA; lower pattern frequency')
        # Product of specimen and illumination can contain frequencies through Nyquist.
        # Require sampling of the optically relevant band plus illumination shift.
        if 1 / (2 * self.internal_pixel_um) <= self.cutoff + self.pattern_frequency:
            raise ValueError('Internal sampling too coarse; increase oversampling')
        if self.camera_pixel_um > 1 / (2 * self.cutoff):
            raise ValueError('Camera undersamples the detection cutoff; increase magnification')
        if self.psf_extent_factor < 1:
            raise ValueError('PSF kernel must span at least the simulated field')
        for name in ('signal_electrons', 'background_electrons', 'read_noise_electrons'):
            if not math.isfinite(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if type(self.seed) is not int or self.seed < 0:
            raise ValueError('seed must be a nonnegative integer')
        if len(self.angles_deg) != 3 or len(self.phases_deg) != 3:
            raise ValueError('This acquisition requires three angles and three phases')
        if not np.isfinite(self.angles_deg + self.phases_deg).all():
            raise ValueError('Angles and phases must be finite')
        if len(set(round(a % 180, 10) for a in self.angles_deg)) != 3:
            raise ValueError('Pattern directions must be distinct modulo 180 degrees')
        if abs(sum(np.exp(1j * np.deg2rad(self.phases_deg)))) > 1e-10:
            raise ValueError('Three phases must be equally spaced modulo 360 degrees')

    @property
    def camera_pixel_um(self):
        return self.camera_pitch_um / self.magnification

    @property
    def internal_pixel_um(self):
        return self.camera_pixel_um / self.oversampling

    @property
    def cutoff(self):
        return 2 * self.na / self.emission_um

    @property
    def pattern_frequency(self):
        return self.frequency_fraction * self.cutoff

    @property
    def beam_na(self):
        return self.pattern_frequency * self.excitation_um / 2

    def to_dict(self):
        return asdict(self)


@dataclass(frozen=True)
class Grid:
    shape: tuple[int, int]
    pixel_um: float

    def __post_init__(self):
        if len(self.shape) != 2 or any(type(n) is not int or n < 1 for n in self.shape):
            raise ValueError('Grid shape must contain two positive integers')
        if not math.isfinite(self.pixel_um) or self.pixel_um <= 0:
            raise ValueError('Grid sampling must be finite and positive (µm)')

    @classmethod
    def from_config(cls, config):
        return cls(tuple(n * config.oversampling for n in config.camera_shape), config.internal_pixel_um)

    @property
    def x(self):
        return (np.arange(self.shape[1]) - (self.shape[1] - 1) / 2) * self.pixel_um

    @property
    def y(self):
        return (np.arange(self.shape[0]) - (self.shape[0] - 1) / 2) * self.pixel_um

    @property
    def extent(self):
        h, w = np.array(self.shape) * self.pixel_um / 2
        return (-w, w, -h, h)
