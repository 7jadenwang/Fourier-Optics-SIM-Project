# Hybrid 2D-SIM Forward Model — Approved Implementation Plan

## Execution handoff

The user has approved this design and requested implementation. Implement the complete simulator, validate it, and document how to run it. No further design approval is needed.

Repository httpsgithub.com7jadenwangFourier-Optics-SIM-Project

The repository initially contained only a UTF-16 README. Inspect the current checkout and agent instructions before changing anything; preserve existing user changes. Use the existing checkout rather than creating a worktree unless necessary and authorized.

## Goal

Build an educational Python simulator that turns a generated or imported fluorescent specimen into a conventional widefield image and nine structured-illumination microscopy exposures.

The simulator must explain the physics visually and export reproducible data for a future reconstruction project. Reconstruction is outside this implementation.

## Approved approach

Use a hybrid optical model

1. Prescribe two excitation beams at the objective’s illumination pupil.
2. Calculate their electric fields and interference at the specimen.
3. Multiply the specimen’s fluorophore distribution by illumination intensity.
4. Apply the fluorescence detection PSF.
5. Integrate over camera pixels.
6. Generate both ideal expectations and noisy measurements.

Keep illumination behind a replaceable interface so a future full optical-path model can supply fields calculated through a laser, SLMgrating, apertures, and relay optics.

Do not pretend that the hybrid calculates fields after components it does not simulate.

The user considered a full optical path but selected the hybrid model initially because of complexity and computation time.

## Project structure and interfaces

Use focused modules under `sim_forward` for

- Configuration and physical grids.
- Synthetic and imported specimens.
- Coherent illumination.
- Detection PSF and OTF.
- Acquisition and camera noise.
- Visualization.
- Export.

Use `RUNME.py` as the convenient editable entrypoint for specimen, microscope, illumination, camera, display, and output parameters.

Define clear data structures

- `SimulationConfig` validated settings and defaults.
- `Grid` coordinates, shape, physical sampling, and units.
- `Specimen` processed ground truth and preprocessingprovenance metadata.
- `IlluminationResult` specimen-plane electric-field components, intensity, coordinates, and pupil metadata.
- `SimulationResult` widefieldSIM expectations, noisy measurements, optical responses, and metadata.

The illumination provider consumes a grid, configuration, direction, and phase, and returns `IlluminationResult`. A future full-path provider must be usable without rewriting detection, camera, or export.

Use native execution in the current session rather than assuming subagent implementation is required.

## Technology

- Python 3.11.
- NumPy, initially below version 2.
- SciPy.
- Matplotlib.
- tifffile.
- Pillow.
- pytest.
- `psfmodels==0.3.3`.

Published psfmodels wheels were verified for Python 3.11 during planning. Installation and numerical behavior have not yet been tested.

Validate dependency compatibility, then lock the working environment. Do not silently replace a failing physical model with another backend.

No GPU requirement.

## Physical assumptions and defaults

Model a thin, stationary, linearly fluorescent specimen in perfect focus.

Use an ideal objective and spatially invariant fluorescence detection. Initially assume matched refractive indices of 1.515 for immersion, coverslip, and specimen medium, with a 170 µm coverslip and emitter at the reference focal plane.

These are editable reference assumptions, not a claim that the configuration reproduces a particular published microscope.

 Parameter  Default 
------
 Excitation wavelength  488 nm 
 Effective emission wavelength  520 nm 
 Objective NA  1.40 
 Effective magnification  100× 
 Physical camera pixel pitch  6.5 µm 
 Specimen-plane camera pixel  65 nm 
 Camera dimensions  256 × 256 
 Internal oversampling  4× per axis 
 Internal sampling  16.25 nm 
 Pattern wavevector directions  0°, 60°, 120° 
 Relative phases  0°, 120°, 240° 
 Modulation contrast  0.8 
 Pattern frequency  0.8 × detection cutoff 
 Signal scale  1,000 detected electrons per camera pixel for a uniform unit specimen under unit illumination 
 Background  5 electrons per camera pixel per exposure 
 Read-noise standard deviation  2 electrons 
 Random seed  12345 

Directions refer to the pattern wavevector, perpendicular to the stripes.

Validate physical NA, wavelength, refractive-index, and sampling constraints.

Exclude reconstruction, 3D specimens, bleaching, motion, fluorescence saturation, hardware control, and full relay propagation.

## Specimen support

Support both modes, as explicitly requested

### Generated ground truth

Provide reproducible synthetic point pairs and filaments with known physical dimensions. Include separations around the conventional resolution scale, including approximately 100–400 nm.

Use synthetic specimens for exact numerical validation and an offline default demonstration.

### Imported ground truth

Support single-plane grayscale TIFF and PNG images.

- Require the image’s specimen-plane pixel size.
- Reject ambiguous RGBmultiplane input with clear instructions.
- Reject nonfinite or negative values.
- Normalize peak intensity once and record the scale.
- Preserve relative intensities.
- Resample while preserving physical dimensions.
- Center-crop or zero-pad to the requested field of view.
- Never silently stretch an image to fit.
- Record all transformations.
- Save the processed simulator input as the actual numerical ground truth.
- Record source, license, and attribution when supplied.

The user defines ground truth as the input or created image. An experimental image may already contain blur; it is nevertheless the exact assumed specimen for this simulation.

Do not normalize individual acquisition frames independently.

## Illumination model

Represent two symmetric, s-polarized excitation plane waves with opposite transverse wavevectors.

Calculate illumination from the electric fields

I(r) = E1(r) + E2(r)²

Normalize the analytic mean illumination to one. Obtain the requested contrast through beam-amplitude imbalance so the displayed fields and calculated intensity remain consistent.

The resulting intensity should agree with

I(r) = 1 + m cos(2π fθ · r + φ)

For symmetric beams

f_pattern = 2 n sin(α)  λ_excitation

Use the ideal incoherent detection cutoff

f_cutoff = 2 NA  λ_emission

At the default settings

- Detection cutoff ≈ 5.385 cyclesµm.
- Pattern frequency ≈ 4.308 cyclesµm.
- Stripe spacing ≈ 232 nm.
- Excitation beam effective NA ≈ 1.051, within the objective aperture.

Show pupil beam positions as schematic ideal modes, not finite-width propagated spots.

Mask phase where electric-field amplitude is negligible.

## Detection and acquisition

Use the psfmodels vectorial PSF for the primary high-NA detection model.

- Evaluate the centered in-focus response at the internal sampling.
- Use an odd-sized kernel spanning at least the simulated field.
- Normalize the discrete intensity PSF to unit sum.
- Derive the OTF from the same PSF with consistent Fourier conventions.
- Include a clearly labeled scalar circular-pupilAiry reference for teaching and comparison.
- Check finite-kernel and sampling convergence.

For each exposure

1. Form emitted fluorescence proportional to specimen × illumination.
2. Convolve with the detection intensity PSF.
3. Integrate over camera pixel area.
4. Convert to expected detected electrons.

Use zero-padded linear convolution, treating the specimen outside the simulated region as zero. Prevent circular FFT wraparound.

Keep brightness independent of internal oversampling.

Produce

- A uniform-illumination widefield exposure.
- Nine SIM exposures three directions × three phases.
- Signal-only expectations.
- Signal-plus-background expectations.
- Noisy camera measurements.

Each SIM exposure has the same exposure scale as the single widefield image. Explicitly report that the full nine-frame acquisition has nine times that total exposure.

## Camera noise

For each camera pixel

measurement =
    Poisson(expected signal + expected background)
    + Gaussian(0, read-noise variance)

- Use reproducible seeded randomness.
- Retain floating-point measurements.
- Preserve valid negative values after read noise.
- Do not add an invented ADC, clipping, or saturation model.
- Save expectations separately from noisy samples.

## Visual demonstrations

Generate

- A conceptual microscope schematic distinguishing simulated and schematic components.
- Objective pupil geometry with beam positions and NA boundary.
- Specimen-plane excitation intensity and phase.
- All nine illumination patterns.
- A phase-cycle animation at a fixed direction.
- Ground truth.
- Illuminated specimen before detection blur.
- Detected intensity before camera sampling.
- Ideal and noisy camera images.
- Widefield image and all nine SIM frames.
- Detection PSF and OTF.
- Physical cross-sections and frequency-domain illustrations of mixing.

Use physical scale bars and frequency units.

Use shared display scales where comparison requires them. Label any display-only normalization, gamma, or logarithmic mapping.

Do not add a reconstructed super-resolution panel in this version.

Save PNG figures, PDF summary figures, and a GIF phase animation. A browser application is not required.

## Export

Write each run to a unique directory under `outputs`, without overwriting previous runs.

Export

- Ground truth and relevant fieldillumination arrays in NPZ.
- Widefield and SIM signal-only expectations.
- Signal-plus-background expectations.
- Noisy measurements.
- Camera images in TIFF.
- PSF and OTF.
- Configuration and metadata in JSON.
- Figures and animation.
- Software versions, seed, timing, physical units, and preprocessing provenance.

Numerical stack order

(angle, phase, y, x)

For TIFF export, flatten frames in angle-major, phase-minor order and provide the explicit anglephase mapping in metadata.

Display downsampling must not alter stored scientific arrays.

## Public biological images and literature

Initially support user-supplied biological images without bundling or automatically downloading an unverified dataset.

Relevant sources

- Original BioSR
  httpsfigshare.comarticlesdatasetBioSR13264793
- Dataset DOI
  httpsdoi.org10.6084m9.figshare.13264793.v9
- Inspected microtubule subset
  httpsgithub.comDeepTrackAIbiosr_dataset
- Associated publication
  httpsdoi.org10.1038s41592-020-01048-5

The subset’s documentation was inspected. The original files, physical sampling, and licensing must be checked before distributing a selected example.

Do not confuse BioSR’s nine signal levels with the nine SIM phasedirection exposures.

Other inspected software references

- httpsgithub.comtlambert03psfmodels
- httpsgithub.comoptbreadiffractio
- httpsgithub.comMicroscPSFMicroscPSF-Py
- httpsgithub.comMicroscPSFMicroscPSF-Matlab
- httpsgithub.comsimtoolboxSIMToolbox
- httpsgithub.comfairSIMfairSIM

The user’s visual reference is Figure 4 of

httpsarxiv.orgpdf1602.06904

The PDF was blocked during planning and has not been inspected. Do not claim reproduction of its figure or use unverified experimental specifications.

## Networkenvironment work already authorized

The user authorized enabling these literature domains

- arxiv.org
- pmc.ncbi.nlm.nih.gov
- www.nature.com
- doi.org

No network changes were applied because the previous conversation was restricted to Plan mode.

During implementation

- Inspect current environment configuration.
- Preserve existing network rules.
- Use the supported additive configurationreview flow.
- Distinguish saving a draft from applying runtime changes.
- Verify actual access afterward.
- Keep TLS and artifact verification enabled.
- Request no credentials unless a concrete operation establishes they are needed.

At the last check, GitHub and PyPI were accessible; literature domains were blocked.

Follow the cloud environment’s setuppublication contracts when applicable. A saved draft does not prove publication or readiness in a new task.

## Implementation sequence

- [ ] Inspect the checkout, instructions, available tools, and environment.
- [ ] Save this approved design and the implementation plan in repository documentation.
- [ ] Establish and validate the Python environment.
- [ ] Implement configuration, physical grids, and both specimen modes.
- [ ] Implement the hybrid excitation provider and optical response.
- [ ] Implement fluorescence acquisition, pixel integration, and noise.
- [ ] Implement demonstrations, exports, and RUNME.
- [ ] Complete scientificnumerical validation.
- [ ] Run and inspect the default demonstration.
- [ ] Measure runtime and memory.
- [ ] Document execution, parameter meanings, assumptions, limitations, and sources.

Use focused tests alongside each implementation stage.

## Acceptance checks

### Specimens

- Imported pixel size and physical field of view are respected.
- Normalization and transformations are recorded.
- Croppad behavior is deterministic.
- Ambiguous or invalid input produces actionable errors.
- Default synthetic specimens are reproducible.

### Illumination

- Explicit beam interference agrees with the analytic sinusoid.
- Frequency, contrast, phase, and direction are correct.
- Beam geometry remains inside the objective aperture.
- Zero modulation produces uniform illumination.

### Detection

- PSF is nonnegative within numerical tolerance and has unit sum.
- OTF DC is one.
- Centering and Fourier conventions are consistent.
- Known-frequency attenuation agrees with the selected optical model.
- PSF truncation and sampling are checked.

### Acquisition

- Zero modulation recovers the expected widefield image.
- Averaging three equally spaced phases recovers the expected widefield signal.
- Convolution does not wrap features across boundaries.
- Expected electrons remain nonnegative.
- Camera brightness is invariant under internal oversampling.

### Noise

- A fixed seed reproduces measurements.
- Empirical mean and variance agree with the Poisson-plus-Gaussian model.
- Read noise can produce negative measurements without clipping.

### Convergence and performance

- Require below 1% relative image error between successive sampling refinements on a representative small specimen.
- Measure default-run wall time and peak memory.
- Cache unchanged optical calculations.
- Do not trade away physical accuracy solely to obtain a faster run.

### Export and end-to-end behavior

- All nine frames are generated with correct axis mapping.
- TIFF and NPZ data round-trip correctly.
- Configuration, units, seed, preprocessing, and provenance are present.
- The default RUNME demonstration works offline.
- Inspect the produced figures for correct labels, scales, and physically sensible behavior.

## Completion criteria

Deliver a working simulator, tested environment, reproducible default run, scientific outputs, and clear usage documentation.

Report what was implemented, which checks passed, actual runtimememory measurements, and any remaining limitations.

Do not describe unrun checks as passed or literature-dependent claims as verified.

No implementation files or dependencies were created in the planning conversation.