"""Teaching figures. Rendering never modifies scientific arrays."""
import io
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from PIL import Image


def figures(result, directory):
    r, c, g = result, result.config, result.grid
    plt.rcParams.update({'font.size': 9, 'figure.dpi': 120})
    extent = g.extent

    def image(ax, data, title, *, frequency=False, **kwargs):
        im = ax.imshow(data, origin='lower', extent=extent, **kwargs)
        ax.set(title=title, xlabel='x (µm)', ylabel='y (µm)')
        # Fixed physical 1 µm bar where it fits; otherwise 1/5 FOV.
        length = min(1.0, (extent[1] - extent[0]) / 5)
        x, y = extent[0] + 0.08 * (extent[1] - extent[0]), extent[2] + 0.08 * (extent[3] - extent[2])
        ax.plot([x, x + length], [y, y], color='cyan', lw=3)
        ax.text(x, y + 0.04 * (extent[3] - extent[2]), f'{length:g} µm', color='cyan', fontsize=7)
        return im

    def save(fig, name, pdf=False):
        fig.savefig(directory / f'{name}.png', bbox_inches='tight')
        if pdf:
            fig.savefig(directory / f'{name}.pdf', bbox_inches='tight')
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(12, 3))
    ax.set(xlim=(0, 12), ylim=(0, 3)); ax.axis('off')
    boxes = [('Laser / SLM / relay\nSCHEMATIC ONLY', 0.2, '#eeeeee'),
             ('Two pupil modes\nPRESCRIBED', 2.8, '#cde8fa'),
             ('Field interference\n× fluorophore density', 5.1, '#cde8fa'),
             ('Vectorial detection PSF\nlinear convolution', 7.5, '#cde8fa'),
             ('Pixel integration\nPoisson + read noise', 9.9, '#cde8fa')]
    for text, x, color in boxes:
        ax.text(x, 1.5, text, ha='left', va='center', bbox={'facecolor': color, 'edgecolor': 'gray', 'pad': 8})
    for x in (2.3, 4.7, 7.1, 9.5):
        ax.annotate('', xy=(x + .35, 1.5), xytext=(x, 1.5), arrowprops={'arrowstyle': '->'})
    ax.set_title('Hybrid 2D fluorescence SIM forward model — blue stages are calculated / prescribed')
    save(fig, 'microscope_schematic', True)

    illum = r.illumination[0, 0]
    field = r.representative_fields.sum(axis=0)
    masked_phase = np.ma.masked_where(abs(field) < 1e-8 * max(1, abs(field).max()), np.angle(field))
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    ax = axes[0]
    ax.add_patch(Circle((0, 0), c.na, fill=False, color='black'))
    for a in range(3):
        positions = np.array(r.metadata['tiff_frame_mapping'][3*a]['pupil']['positions_na'])
        ax.scatter(positions[:, 0], positions[:, 1], label=f'{c.angles_deg[a]:g}°')
    ax.set(xlim=(-c.na*1.15, c.na*1.15), ylim=(-c.na*1.15, c.na*1.15), aspect='equal',
           xlabel='n sin(α) along x', ylabel='n sin(α) along y', title='Schematic ideal pupil modes (not spot sizes)')
    ax.legend()
    fig.colorbar(image(axes[1], illum, 'First excitation intensity; analytic mean = 1', vmin=0, vmax=2), ax=axes[1], label='relative intensity')
    fig.colorbar(image(axes[2], masked_phase, 'Phase of E₁ + E₂ in s basis', cmap='twilight', vmin=-np.pi, vmax=np.pi), ax=axes[2], label='radians')
    save(fig, 'excitation', True)

    fig, axes = plt.subplots(3, 3, figsize=(9, 9), constrained_layout=True)
    for a in range(3):
        for p in range(3):
            image(axes[a, p], r.illumination[a, p], f'k direction {c.angles_deg[a]:g}°, phase {c.phases_deg[p]:g}°', vmin=0, vmax=2)
    fig.suptitle('Nine illumination intensities — shared linear scale [0, 2]')
    save(fig, 'illumination_patterns')

    fig, axes = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
    density_max = max(r.specimen.data.max(), r.emitted_first.max(), r.detected_first.max())
    items = [(r.specimen.data, 'Ground truth (processed input)'), (r.emitted_first, 'Specimen × first illumination'),
             (r.detected_first, 'Detected intensity before pixel sampling')]
    for ax, (data, title) in zip(axes[0], items):
        fig.colorbar(image(ax, data, title, vmin=0, vmax=density_max), ax=ax, label='relative density/intensity')
    vmax = max(r.sim_expected.max(), r.widefield_expected.max())
    vmin = min(0, r.sim_noisy.min(), r.widefield_noisy.min())
    for ax, data, title in zip(axes[1], [r.widefield_expected, r.sim_expected[0, 0], r.sim_noisy[0, 0]],
                             ['Widefield expectation + background', 'First SIM expectation + background', 'First SIM noisy measurement']):
        fig.colorbar(image(ax, data, title, vmin=vmin, vmax=vmax), ax=ax, label='electrons / pixel')
    fig.suptitle('Formation stages — linear shared scales within each row')
    save(fig, 'formation_summary', True)

    fig, axes = plt.subplots(3, 4, figsize=(13, 10), constrained_layout=True)
    vmin, vmax = min(0, r.sim_noisy.min(), r.widefield_noisy.min()), max(r.sim_noisy.max(), r.widefield_noisy.max())
    for a in range(3):
        image(axes[a, 0], r.widefield_noisy, 'Widefield (same single exposure)', vmin=vmin, vmax=vmax)
        for p in range(3):
            image(axes[a, p+1], r.sim_noisy[a, p], f'SIM {c.angles_deg[a]:g}° / {c.phases_deg[p]:g}°', vmin=vmin, vmax=vmax)
    fig.suptitle('Camera measurements (electrons); shared linear scale\nEach SIM frame = one widefield exposure; full SIM stack = 9× total exposure')
    save(fig, 'camera_frames', True)

    o = r.optics
    n = o.psf.shape[0]; mid = n // 2
    xy = (np.arange(n) - mid) * o.pixel_um
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)
    crop = abs(xy) <= .6
    axes[0, 0].imshow(o.psf[np.ix_(crop, crop)], origin='lower', extent=(-.6, .6, -.6, .6))
    axes[0, 0].set(title='Vectorial intensity PSF (central 1.2 µm)', xlabel='x (µm)', ylabel='y (µm)')
    axes[0, 1].plot(xy, o.psf[mid] / o.psf[mid, mid], label='vectorial')
    axes[0, 1].plot(xy, o.scalar_psf[mid] / o.scalar_psf[mid, mid], '--', label='scalar Airy reference')
    axes[0, 1].set(xlim=(-.6, .6), xlabel='x (µm)', ylabel='display peak normalization', title='Physical PSF cross-section'); axes[0, 1].legend()
    f = o.frequencies
    band = abs(f) <= c.cutoff * 1.3
    axes[1, 0].imshow(abs(o.otf)[np.ix_(band, band)], origin='lower', extent=(f[band][0], f[band][-1], f[band][0], f[band][-1]), vmin=0, vmax=1)
    axes[1, 0].set(title='Magnitude OTF; DC = 1', xlabel='fx (cycles/µm)', ylabel='fy (cycles/µm)')
    axes[1, 1].plot(f, abs(o.otf[mid]), label='vectorial MTF')
    axes[1, 1].axvline(c.cutoff, color='gray', ls='--', label='ideal cutoff')
    axes[1, 1].axvline(c.pattern_frequency, color='orange', ls=':', label='pattern frequency')
    axes[1, 1].set(xlim=(0, c.cutoff * 1.3), xlabel='fx (cycles/µm)', ylabel='|OTF|', title='Detection transfer'); axes[1, 1].legend()
    save(fig, 'detection', True)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    f = np.fft.fftshift(np.fft.fftfreq(g.shape[1], g.pixel_um))
    for ax, data, title in zip(axes, [r.specimen.data, r.emitted_first, r.detected_first],
                              ['Specimen spectrum', 'Illumination mixes / shifts frequencies', 'Detection attenuates mixed frequencies']):
        spectrum = abs(np.fft.fftshift(np.fft.fft2(data)))
        # Integrate power along fy; common normalization across panels below.
        ax.plot(f, np.log10(1 + np.sum(spectrum**2, axis=0)))
        ax.set(xlim=(-2*c.cutoff, 2*c.cutoff), xlabel='fx (cycles/µm)', ylabel='log₁₀(1 + power summed over fy)', title=title)
        for sign in (-1, 1):
            ax.axvline(sign * c.cutoff, color='gray', ls='--')
    limits = [ax.get_ylim() for ax in axes]
    for ax in axes:
        ax.set_ylim(min(v[0] for v in limits), max(v[1] for v in limits))
    save(fig, 'frequency_mixing', True)

    frames = []
    # Exact saved phase-cycle intensities; conversion is display-only.
    for p in range(3):
        fig, ax = plt.subplots(figsize=(4, 4))
        image(ax, r.illumination[0, p], f'Wavevector {c.angles_deg[0]:g}°, phase {c.phases_deg[p]:g}°', vmin=0, vmax=2)
        fig.tight_layout()
        buffer = io.BytesIO(); fig.savefig(buffer, format='png'); plt.close(fig)
        buffer.seek(0)
        with Image.open(buffer) as im:
            frames.append(im.convert('RGB'))
    frames[0].save(directory / 'phase_cycle.gif', save_all=True, append_images=frames[1:], duration=500, loop=0)
