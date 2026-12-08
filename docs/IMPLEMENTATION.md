# Implementation record

The supplied design is preserved in `SIM_FORWARD_MODEL_PLAN.md`. Implementation uses the existing checkout and does not automatically download biological specimens or reproduce literature figures. The later user-supplied 003.tif trial and its outputs are archived under examples/003 with documented assumptions. Historical approval/network statements in that attachment were treated as context, not as separate user instructions.

Completed:

- Validated settings / physical grids with explicit units and sample centers.
- Deterministic synthetic 100–400 nm point pairs and curved filaments; single-plane TIFF/PNG input with physical resampling, crop/pad, peak normalization, and provenance.
- Replaceable illumination protocol with explicit s-polarized complex beams, analytic mean normalization, amplitude imbalance, pupil geometry, and amplitude-masked phase.
- `psfmodels==0.3.3` vectorial in-focus PSF, odd full-field kernel, unit-sum normalization, corresponding complex OTF, scalar Airy reference, and bounded optical cache.
- Linear zero-padded convolution, camera-area integration, uniform widefield and nine SIM frames, expectations and seeded Poisson-plus-Gaussian measurements.
- Unique output directories with lossless NPZ/TIFF camera arrays, processed ground truth, fields, optics, full config, units, frame mapping, provenance, software, timing, and peak memory.
- Microscope/pupil/field/pattern/formation/camera/PSF/OTF/spectral figures, PDF summaries, and a three-phase GIF.
- Editable `RUNME.py`, frozen `uv.lock`, automated numerical tests, standalone convergence report, default demonstration, and inspected figures.

No web app, reconstruction, full relay propagation, experimental instrument matching, GPU, or automatic biological data download is included. Literature access is not needed for execution and network policy was left unchanged.

Future extensions should implement a separate illumination provider and preserve the documented specimen, detector, camera, and export conventions. A vector field with spatially varying polarization would need a richer field-display schema than the current shared s-basis components; intensity-based detection/acquisition can already consume its computed illumination.
