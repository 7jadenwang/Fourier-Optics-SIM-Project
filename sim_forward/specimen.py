"""Specimens represent dimensionless fluorophore density, not integrated counts."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.special import ndtr
from PIL import Image
import tifffile
from .config import Grid


@dataclass
class Specimen:
    data: np.ndarray
    metadata: dict

    def __post_init__(self):
        if np.iscomplexobj(self.data):
            raise ValueError('Specimen must be a real intensity image')
        self.data = np.asarray(self.data, dtype=np.float64)
        if self.data.ndim != 2 or self.data.size == 0 or not np.isfinite(self.data).all() or np.any(self.data < 0):
            raise ValueError('Specimen must be a finite, nonnegative 2D grayscale array')


def synthetic(grid: Grid, seed=12345):
    """Gaussian point pairs (30 nm sigma) and curved 50 nm sigma filaments."""
    x, y = np.meshgrid(grid.x, grid.y)
    h, w = np.array(grid.shape) * grid.pixel_um
    data = np.zeros(grid.shape)
    pairs = []
    for i, separation in enumerate((0.1, 0.2, 0.3, 0.4)):
        cx, cy = (i - 1.5) * w / 5, h * 0.20
        for dx in (-separation / 2, separation / 2):
            data += np.exp(-((x - cx - dx)**2 + (y - cy)**2) / (2 * 0.03**2))
        pairs.append({'center_um': [cx, cy], 'separation_um': separation, 'sigma_um': 0.03})
    rng = np.random.default_rng(seed)
    curves = []
    for i in range(3):
        phase = float(rng.uniform(0, 2 * np.pi))
        center = -h * (0.12 + 0.10 * i) + 0.16 * np.sin(2 * np.pi * x / (w * 0.65) + phase)
        # Gaussian transverse profile about a smooth curve; dimensions recorded.
        taper = ndtr((x + w * 0.4) / .05) - ndtr((x - w * 0.4) / .05)
        data += (0.45 + 0.15 * i) * np.exp(-(y - center)**2 / (2 * 0.05**2)) * taper
        curves.append({'phase_rad': phase, 'transverse_sigma_um': 0.05, 'end_taper_sigma_um': 0.05})
    # Fixed physical density amplitudes: do not renormalize with grid sampling.
    return Specimen(data, {'mode': 'synthetic', 'seed': seed, 'point_pairs': pairs,
                           'filaments': curves, 'normalization_divisor': 1.0,
                           'normalization': 'fixed physical feature amplitudes; no per-grid peak scaling',
                           'units': 'relative fluorophore density'})


def imported(path, pixel_um, grid: Grid, *, source=None, license=None, attribution=None):
    """Resample at physical pixel centers, then center crop/pad; never stretch."""
    if pixel_um is None or not np.isfinite(pixel_um) or pixel_um <= 0:
        raise ValueError('Supply a positive specimen-plane input pixel size in µm')
    path = Path(path)
    if path.suffix.lower() in ('.tif', '.tiff'):
        data = tifffile.imread(path)
    elif path.suffix.lower() == '.png':
        with Image.open(path) as image:
            if image.mode not in ('L', 'I', 'I;16', 'F'):
                raise ValueError('Supply single-plane grayscale PNG; convert RGB/palette input explicitly')
            data = np.asarray(image)
    else:
        raise ValueError('Supported specimen inputs are grayscale TIFF or PNG')
    specimen = Specimen(data, {})
    data = specimen.data
    peak = float(data.max())
    if peak > 0:
        data = data / peak
    # Center-aligned, physical coordinate mapping. Outside source extent is zero.
    yy, xx = np.meshgrid(grid.y / pixel_um + (data.shape[0] - 1) / 2,
                         grid.x / pixel_um + (data.shape[1] - 1) / 2, indexing='ij')
    # Anti-alias when reducing resolution, with a physical pixel-area overlap
    # integrator; for finer output use bilinear interpolation of source samples.
    if grid.pixel_um > pixel_um:
        data_out = _area_resample(data, pixel_um, grid)
        method = 'pixel-area overlap (anti-aliased downsampling)'
    else:
        data_out = map_coordinates(data, [yy, xx], order=1, mode='grid-constant', cval=0, prefilter=False)
        method = 'bilinear physical-center interpolation; zero extension'
    return Specimen(data_out, {'mode': 'imported', 'path': str(path.resolve()),
        'source': source, 'license': license, 'attribution': attribution,
        'original_shape': list(data.shape), 'original_pixel_um': pixel_um,
        'original_fov_um': (np.array(data.shape) * pixel_um).tolist(),
        'normalization_divisor': peak, 'normalization': 'peak once before resampling (zero remains zero)',
        'output_shape': list(grid.shape), 'output_pixel_um': grid.pixel_um,
        'transformations': [method, 'center-aligned crop / zero-pad to requested physical FOV'],
        'interpretation': 'input image is the assumed specimen, including any pre-existing blur'})


def _area_resample(data, source_pixel, grid):
    from scipy.sparse import csr_matrix
    def weights(n_in, n_out):
        source_edges = (np.arange(n_in + 1) - n_in / 2) * source_pixel
        target_edges = (np.arange(n_out + 1) - n_out / 2) * grid.pixel_um
        rows, cols, vals = [], [], []
        for i in range(n_out):
            first = max(0, np.searchsorted(source_edges, target_edges[i], side='right') - 1)
            last = min(n_in, np.searchsorted(source_edges, target_edges[i + 1], side='left'))
            for j in range(first, last):
                overlap = min(target_edges[i+1], source_edges[j+1]) - max(target_edges[i], source_edges[j])
                if overlap > 0:
                    rows.append(i); cols.append(j); vals.append(overlap / grid.pixel_um)
        return csr_matrix((vals, (rows, cols)), shape=(n_out, n_in))
    return (weights(data.shape[0], grid.shape[0]) @ data) @ weights(data.shape[1], grid.shape[1]).T
