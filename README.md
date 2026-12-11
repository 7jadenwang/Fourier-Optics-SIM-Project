# Hybrid 2D-SIM forward simulator

An educational, CPU-only fluorescence microscope simulator. It generates a specimen (point pairs and filaments) or imports a grayscale TIFF/PNG, then calculates a widefield exposure and nine structured-illumination exposures. **No reconstruction is performed.**

## Completed work

The implemented forward model includes:

- Validated physical grids, reproducible point-pair/filament specimens, and physically sampled TIFF/PNG imports with provenance.
- Explicit complex two-beam illumination, three directions × three phases, and a replaceable illumination-provider interface.
- High-NA vectorial PSF/OTF detection, zero-padded linear convolution, camera pixel integration, and seeded Poisson plus Gaussian noise.
- Widefield and all nine raw SIM frames, separate ideal expectations/noisy measurements, NPZ/TIFF/JSON export, PNG/PDF teaching figures, and a phase-cycle GIF.
- A locked Python 3.11 environment and **38 passing tests**, including optical, noise, import/export, and convergence checks.

The default 256×256 demonstration was measured at **23.53 seconds** wall time and **536.09 MiB** peak resident memory on the development Cloud instance. Representative 4×→8× sampling refinement changed the camera image by **0.0239%** relative L2; doubling PSF span changed it by **0.9841%**. These results apply to the documented validation cases; see [full validation](docs/VALIDATION.md).

### Trial with an uploaded image

The [003.tif example](examples/003/README.md) includes the original upload, documented preprocessing, all nine simulated camera frames, scientific arrays, and a reproduction script. Its **65 nm/input pixel size was assumed** because the file contained no physical calibration. One slightly negative input pixel was clipped to zero in a separate prepared copy, and its trailing singleton channel dimension was removed. The original is preserved.

![Uploaded input, simulated widefield, and one raw SIM frame — assumed 65 nm/input pixel](examples/003/results/003_comparison.png)

[View all nine raw SIM frames](examples/003/results/camera_frames.png) · [View phase animation](examples/003/results/phase_cycle.gif)

These are forward-simulated exposures, without reconstruction. The true input pixel size is required for a physically calibrated result.

## Run

Clone or download this repository onto your computer, then open a terminal in the project folder. Install [uv](https://docs.astral.sh/uv/), then run:

```sh
uv sync --frozen
uv run --frozen RUNME.py
uv run --frozen pytest -q
uv run --frozen python -m sim_forward.validation
```

The lockfile pins the tested Python 3.11 / NumPy 1.26 environment, including `psfmodels==0.3.3`. `uv` can install Python 3.11 if necessary. Installing requires package access; subsequent runs use local dependencies and need no network, credentials, GPU, or browser. On this Cloud instance, `.venv/bin/python RUNME.py` also works directly. The main entry point is [RUNME.py](RUNME.py); edit `CONFIG`, specimen/provenance settings, output directory, and figure flag there.

```sh
uv run --frozen RUNME.py --input specimen.tif --input-pixel-um 0.025
uv run --frozen RUNME.py --size 64 --no-figures
```

Choose your input by passing `--input` and `--input-pixel-um` as above, or edit `SPECIMEN_PATH` and `INPUT_PIXEL_UM` near the top of `RUNME.py`. Set `SPECIMEN_PATH = None` to use the generated specimen. For example, `0.025` µm means 25 nm per input pixel; use the actual sampling of your image. When running locally, use a path on your own computer. `/workspace` is the Cloud computer's folder and is not a required local folder. New runs write to the local project’s `outputs` directory.

Input pixel size is the **specimen-plane** size in µm. RGB, palette, negative, nonfinite, and multidimensional inputs are rejected: explicitly choose a plane / channel and convert to grayscale first. Input is normalized once by its original peak (zero stays zero), resampled at physical coordinates, then centered in the requested FOV by cropping or zero padding. It is never stretched to fit. Downsampling uses pixel-area overlap; upsampling uses bilinear interpolation with zero extension. Resampling cannot restore missing detail. Source, license, attribution, original sampling, normalization, and transformations are recorded. The stored processed array is the exact assumed ground truth, even when the original experimental image was already blurred.

## Model and units

All lengths in code are **µm**; directions/phases are degrees; frequencies are cycles/µm. Array axes are `(y, x)` with x increasing right and y increasing up in figures. Grid origin lies at the FOV center, between the central samples for even grids. Directions describe the pattern wavevector, perpendicular to stripes.

1. Prescribe two ideal symmetric s-polarized plane-wave pupil modes. Their shared s basis is perpendicular to the plane of incidence. Calculate complex fields with amplitudes `a²+b²=1`, `2ab=m`, then intensity `|E₁+E₂|² = 1 + m cos(2π f·r + φ)`. The **analytic mean** is one; a finite crop need not average exactly to one. Zero modulation leaves one beam. No SLM, beam shaping, relay propagation, or finite pupil spots are calculated.
2. Multiply dimensionless fluorophore density by excitation intensity (linear fluorescence).
3. Convolve with the **vectorial intensity PSF from psfmodels** at emission wavelength. Use an odd, centered kernel spanning at least the full FOV, normalize its discrete sum to one, and compute its OTF via `fftshift(fft2(ifftshift(psf)))`. The separate scalar Airy reference is for teaching only. `sf=1` evaluates at the fine internal sampling; camera integration is done afterward. The PSF cache is bounded and returns read-only arrays.
4. Use zero-padded **linear** convolution. Outside the finite specimen FOV is zero; signal can leave the edges and is not wrapped around or renormalized.
5. Integrate internal samples over each camera pixel: mean density × `signal_electrons`. This is equivalent to area integration calibrated so a uniform unit specimen under unit illumination gives 1,000 e⁻/pixel away from finite-field boundaries, independently of internal oversampling.
6. Add background, sample Poisson electrons, and add zero-mean Gaussian read noise. Floating-point negative readouts are preserved. No ADC, clipping, saturation, bleaching, or motion model is invented.

Each SIM frame uses the same exposure scale as the single widefield frame. The nine-frame SIM acquisition therefore uses **nine times the total exposure**. Individual frames are never independently normalized. Seeded randomness is reproducible in the locked software environment. PSF normalization and sampling are numerical approximations; evaluate convergence again for substantially changed optical settings or specimens with finer structure.

| Setting | Default |
|---|---|
| Excitation / emission | 488 / 520 nm |
| NA; refractive indices | 1.40; 1.515 for immersion, coverslip, specimen |
| Coverslip / emitter depth | 170 µm / 0 µm reference focal plane |
| Magnification / camera pitch | 100× / 6.5 µm |
| Camera / internal pixels | 65 nm / 16.25 nm (4× oversampling) |
| Camera dimensions | 256 × 256 (16.64 × 16.64 µm FOV) |
| Wavevector directions / phases | 0°, 60°, 120° / 0°, 120°, 240° |
| Contrast / pattern frequency | 0.8 / 0.8 × detection cutoff |
| Detection cutoff / pattern frequency | 5.3846 / 4.3077 cycles/µm |
| Stripe spacing / beam effective NA | 232.14 nm / 1.0511 |
| Signal / background / read sigma | 1,000 / 5 / 2 e⁻ per pixel per exposure |
| RNG seed | 12345 |

Settings enforce physical wavelengths, NA/index and excitation-aperture constraints, equal phase spacing, and camera/internal sampling. Refractive indices and coverslip thickness are editable ideal reference design parameters. This is a thin, stationary, in-focus, spatially invariant model, not a replica of a particular experimental microscope.

## Scientific output

Every run creates a unique `outputs/<UTC timestamp>_<suffix>/` without overwriting earlier runs:

- `scientific_arrays.npz`: processed ground truth, physical coordinates, all nine illumination intensities, two complex beam components in the shared s-polarization basis for the first frame, first emitted/detected fine-grid images, vectorial PSF, complex OTF, scalar reference PSF, frequency coordinates, and all camera arrays.
- Six floating-point TIFF files: widefield and SIM **signal only**, **expectation including background**, and **noisy measurement**. Values are electrons/pixel. TIFF X/Y resolution is pixels/µm, with no standard TIFF resolution unit (`NONE`); `metadata.json` is authoritative for physical units.
- `metadata.json`: full configuration, derived quantities, preprocessing/provenance, software versions, seed, timing, peak resident memory, assumptions, axes, and explicit TIFF frame mapping.
- PNG teaching figures, PDF summaries, and `phase_cycle.gif` (the three acquired phases at the first direction). Shared linear display scales are used for image comparisons; PSF cross-sections explicitly use display peak normalization, and spectral power is explicitly log mapped. Display rendering never alters the stored arrays.

NPZ SIM axes are **`(angle, phase, y, x)`**; TIFF frames flatten angle-major, phase-minor (`frame = 3*angle_index + phase_index`). Nine intensities are stored as float32; camera arrays/PSF are float64, fields/OTF complex128. The fields for other frames can be recalculated with `two_beam` and their recorded angle/phase/pupil metadata. Exported physical sampling is unchanged by figure rendering.

```python
import numpy as np
from sim_forward import SimulationConfig, Grid, imported, simulate
from sim_forward.export import export_run
c = SimulationConfig(camera_shape=(64, 64))
s = imported('specimen.png', pixel_um=0.025, grid=Grid.from_config(c))
r = simulate(c, s)
export_run(r)
```

A future full optical-path provider can implement `IlluminationProvider(grid, config, angle_deg, phase_deg) -> IlluminationResult` and be passed as `simulate(c, s, provider=...)`; detection, pixel integration, camera noise, and export stay the same. Fields must be shared-basis components on the supplied grid, with polarization/geometry documented in pupil metadata.

## Validation and scope

See [validation results](docs/VALIDATION.md) and the [implementation checklist](docs/IMPLEMENTATION.md). Tests cover interference, optical centering/attenuation, phase averaging, zero modulation, boundaries, brightness, import geometry, RNG statistics, provider replacement, convergence, and lossless NPZ/TIFF round trips.

No external biological dataset is automatically downloaded. The user-supplied `003.tif` trial and its outputs are bundled separately under `examples/003`; their provenance and assumed sampling are documented there. Check licenses, channel/plane selection, and physical sampling before supplying experimental images. No figure from the literature has been reproduced. Relevant references:

- [psfmodels](https://github.com/tlambert03/psfmodels), vectorial implementation based on Aguet et al., *Optics Express* 17(8), 6829–6848 (2009).
- [BioSR dataset] https://github.com/DeepTrackAI/biosr_dataset/tree/main (https://doi.org/10.6084/m9.figshare.13264793.v9) and [associated publication](https://doi.org/10.1038/s41592-020-01048-5); cited for possible future user-supplied specimens, not validated/bundled input.
- [User's visual reference](https://arxiv.org/pdf/1602.06904), not used for experimental specifications or a claimed reproduction.

The supplied [design document](docs/SIM_FORWARD_MODEL_PLAN.md) is retained verbatim as project context. Its historical handoff/approval statements are not independent authorizations for external actions.
