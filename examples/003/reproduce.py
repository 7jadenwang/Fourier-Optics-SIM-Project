"""Re-run the illustrative uploaded-image trial from the repository root.

uv run --frozen python examples/003/reproduce.py

65 nm/input pixel is an assumption, not calibration from the TIFF.
"""
from pathlib import Path
import hashlib
import numpy as np
import tifffile
from sim_forward import SimulationConfig, Grid, imported, simulate
from sim_forward.export import export_run


def main():
    here = Path(__file__).resolve().parent
    original = here / '003.tif'
    raw = tifffile.imread(original)
    if raw.shape != (128, 128, 1) or not np.isfinite(raw).all():
        raise ValueError('Expected the finite 128×128×1 uploaded trial image')
    prepared = here / 'results' / '003_prepared_input.tif'
    np.testing.assert_array_equal(tifffile.imread(prepared), np.maximum(raw[:, :, 0], 0))
    config = SimulationConfig(camera_shape=(128, 128))
    specimen = imported(prepared, .065, Grid.from_config(config), source='User-uploaded 003.tif; physical sampling unknown')
    specimen.metadata['trial_preprocessing'] = {
        'original_path': str(original),
        'original_sha256': hashlib.sha256(original.read_bytes()).hexdigest(),
        'original_shape': list(raw.shape),
        'original_min': float(raw.min()), 'original_max': float(raw.max()),
        'negative_pixels_clipped': int(np.sum(raw < 0)),
        'steps': ['remove trailing singleton channel axis', 'clip negative specimen values to zero in separate copy'],
        'sampling_status': 'ASSUMED 65 nm/input pixel for illustration; not experimentally calibrated'}
    result = simulate(config, specimen)
    result.metadata['calibration_status'] = 'ILLUSTRATIVE: input sampling assumed at 65 nm/pixel, not present in original TIFF'
    destination = export_run(result)
    print(f'Saved {destination.resolve()}')
    print('Illustrative trial only: input sampling assumed at 65 nm/pixel.')


if __name__ == '__main__':
    main()
