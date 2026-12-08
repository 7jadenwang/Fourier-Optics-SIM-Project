# Validation

Validated on the selected Linux Cloud CPU instance with Python 3.11.18 and the exact versions in `uv.lock`. No GPU or runtime external service was used. The vectorial backend installed and ran successfully; no fallback backend or disabled verification was used.

## Automated checks

`python -m pytest -q`: **38 passing tests**, covering:

- Invalid physical parameters, sampling, aperture geometry, and phase schedules.
- Complex-field interference against the analytic sinusoid for three directions and contrasts 0, 0.8, 1; polarization geometry and equal-beam standing-wave phase.
- PSF nonnegativity, unit sum, centered maximum, inversion symmetry, complex OTF DC and inverse-transform convention, frequency attenuation, and reuse when acquisition settings change.
- Phase averaging recovers widefield expectation, zero modulation / replacement uniform provider recovers widefield, correct nine-frame shape and background.
- No opposite-edge wraparound, centered convolution, camera-area normalization, and nonnegative expectations.
- Seed reproducibility, 300,000-sample mean and variance for Poisson(50) plus Gaussian sigma 2 (expected mean 50, variance 54), and retained negative dark measurements.
- Generated specimen repeatability and sampling convergence; imported physical FOV, normalization, deterministic crop/pad, anti-aliased area integration, PNG/TIFF support, and invalid image rejection.
- Unique run directories, exact float TIFF/NPZ round trips, explicit nine-frame mapping, units, seed, and software metadata.

Assertions use floating-point tolerances where appropriate. The phase/noise tests do not substitute a zero-test or syntax-only check for simulation validation.

## Convergence

`python -m sim_forward.validation` uses a fixed physical pair of Gaussian features in a 96×96 camera field, with 60° wavevector / 120° phase:

| Refinement | Relative camera-image L2 difference |
|---|---:|
| Internal oversampling 4× → 8× | 0.000238645 = **0.0239%** |
| PSF span 1× → 2× FOV, at 4× sampling | 0.00984078 = **0.9841%** |

The smaller PSF contains 99.0256% of the doubled kernel's normalized energy. Both differences are below the specified 1% threshold. This verifies the representative configuration, not all possible user parameters. Finite-kernel normalization alters absolute collection slightly; field-edge loss is retained separately by zero extension.

An additional 64×64 generated-specimen check over all nine SIM frames gives **0.0376%** relative L2 error for 4× → 8× sampling. Initial hard-cut filament ends failed this extra check at 1.20%; using explicit 50 nm smooth end tapers resolved that discretization error without adjusting optical physics or the assertion threshold. Synthetic feature amplitudes are fixed in physical coordinates, not renormalized per grid.

## Default demonstration and artifacts

The offline 256×256 default generated the widefield image, nine SIM frames, all signal/expected/noisy TIFFs, NPZ scientific arrays, JSON metadata, seven PNG teaching figures, six PDF summaries, and the three-phase GIF. Figures were inspected for units, directions, pupils within NA, shared scales, blur, noise, phase changes, and frequency mixing. PNGs decoded, all three GIF frames decoded, and PDF headers were checked; the PNG renderings of the same summary figures were visually inspected.

The saved camera/ground-truth arrays were compared exactly with a fresh seeded default simulation. The default phase-average identity and TIFF-versus-NPZ camera stack round trip were also checked. Performance numbers and the final output directory are recorded below by the implementation run; metadata additionally records simulation/export time and peak process RSS for each run.

## Limits

Tests establish the documented thin in-focus idealized model, not agreement with a particular physical microscope or literature figure. Convergence should be reevaluated for finer specimens or changed optical settings. Original BioSR files, licensing, and the visual-reference paper were not fetched or verified. No dataset, microscope specifications, reconstruction, or full relay model is implied. Figure downsampling is display-only; scientific arrays retain the declared sampling.

## Final measured run

Output: `outputs/20261208T201122_xlrushel` (generated outputs are ignored by Git).

- Whole-process wall time, including Python startup: **23.53 s**.
- Peak child process resident memory (Linux `getrusage`): **536.09 MiB**.
- In-process simulation: **4.44 s**; data/figure export: **16.87 s**.
- Final saved arrays exactly match a fresh seeded simulation; all six TIFF products round-trip exactly against the NPZ arrays, phase averaging passes, and all PNG/GIF frames decode.

Performance is machine-dependent; this run overlapped briefly with the test suite.
