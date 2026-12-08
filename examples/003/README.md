# Uploaded-image trial: 003.tif

This example contains the user-supplied input and the results shown during development. No external biological dataset was automatically downloaded. Source, license, and attribution beyond the upload were not supplied; this example makes no claim about the biological identity or acquisition instrument.

## What was done

- The original TIFF has shape `(128, 128, 1)`, float32 values, one grayscale plane, and no physical pixel calibration.
- Removed only the trailing singleton dimension.
- Clipped **one negative pixel**, whose original value was approximately −0.0001284, to zero in a separate copy. The original file remains unchanged.
- Assumed **65 nm per input pixel** for an illustrative trial. This is not a measured or inferred pixel size.
- Used a 128×128 camera, a field of 8.32×8.32 µm under that assumption, 4× internal oversampling, and otherwise default microscope/camera settings.
- Normalized peak density once, calculated widefield plus nine SIM exposures, and exported expectations and seeded noisy samples.

All physical axes and scale bars in these results depend on the assumed pixel size. Supply the true input sampling to generate physically calibrated results. Existing blur in the input is part of the assumed specimen, so the simulated detector adds further blur.

![Input, widefield, and one raw SIM exposure](results/003_comparison.png)

[All nine camera frames](results/camera_frames.png) · [Phase animation](results/phase_cycle.gif) · [Metadata](results/metadata.json)

The `results` directory also includes lossless camera TIFFs, `scientific_arrays.npz`, the prepared input, and PNG/PDF teaching figures. NPZ SIM axes are `(angle, phase, y, x)`; TIFF order is angle-major then phase-minor. The archived metadata preserves the original Cloud run's paths and timings; those paths are provenance, not required locations on your computer.

## Re-run

From the repository root:

```sh
uv sync --frozen
uv run --frozen python examples/003/reproduce.py
```

This verifies the prepared input against the original, regenerates the numerical simulation and standard teaching figures, and writes a new unique directory under `outputs`. The special `003_comparison.png` is an additional presentation figure from the original run. Noise/camera arrays are reproducible with the locked versions and seed; paths, timing, and output-directory names naturally differ.

No reconstructed super-resolution image is included.
