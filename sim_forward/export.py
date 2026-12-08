"""Lossless scientific arrays, explicit frame mapping, and reproducibility metadata."""
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from time import perf_counter
import json
import platform
import resource
import sys
import tempfile
import numpy as np
import tifffile
from .visualization import figures


def export_run(result, root='outputs', make_figures=True):
    start = perf_counter()
    root = Path(root); root.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_'), dir=root))
    r = result
    arrays = {'ground_truth': r.specimen.data, 'x_um': r.grid.x, 'y_um': r.grid.y,
        'illumination': r.illumination, 'first_beam_fields_s_basis': r.representative_fields,
        'first_emitted': r.emitted_first, 'first_detected': r.detected_first,
        'psf': r.optics.psf, 'otf': r.optics.otf, 'scalar_reference_psf': r.optics.scalar_psf,
        'otf_frequencies_cycles_per_um': r.optics.frequencies}
    for name in ('widefield_signal', 'widefield_expected', 'widefield_noisy', 'sim_signal', 'sim_expected', 'sim_noisy'):
        arr = getattr(r, name)
        arrays[name] = arr
        out = arr.reshape(-1, *r.config.camera_shape) if name.startswith('sim_') else arr
        # float64 preserves valid negative noise values and exact round trips.
        tifffile.imwrite(directory / f'{name}.tiff', out, photometric='minisblack',
            metadata={'axes': 'QYX' if name.startswith('sim_') else 'YX', 'unit': 'µm'},
            resolution=(1 / r.config.camera_pixel_um,) * 2, resolutionunit='NONE')
    np.savez_compressed(directory / 'scientific_arrays.npz', **arrays)
    if make_figures:
        figures(r, directory)
    metadata = {'config': r.config.to_dict(), 'derived': {'camera_pixel_um': r.config.camera_pixel_um,
        'internal_pixel_um': r.grid.pixel_um, 'detection_cutoff_cycles_per_um': r.config.cutoff,
        'pattern_frequency_cycles_per_um': r.config.pattern_frequency,
        'stripe_spacing_um': 1 / r.config.pattern_frequency, 'beam_na': r.config.beam_na},
        'specimen': r.specimen.metadata, 'optics': r.optics.metadata, **r.metadata,
        'software': {p: version(p) for p in ('numpy', 'scipy', 'matplotlib', 'tifffile', 'Pillow', 'psfmodels', 'sim-forward')},
        'python': platform.python_version(), 'platform': platform.platform(),
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'export_seconds': perf_counter() - start,
        'elapsed_simulation_and_export_seconds': r.metadata['simulation_seconds'] + perf_counter() - start,
        'process_peak_rss_mib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024**2 if sys.platform == 'darwin' else 1024),
        'display': 'Linear shared scales where compared; PSF cross-sections peak-normalized for display; frequency power log10(1+power). Scientific arrays unchanged.'}
    (directory / 'metadata.json').write_text(json.dumps(metadata, indent=2, allow_nan=False), encoding='utf-8')
    return directory
