from dataclasses import replace
import json
import numpy as np
import pytest
import tifffile
from PIL import Image
from sim_forward import SimulationConfig, Grid, Specimen, synthetic, imported, two_beam, simulate
from sim_forward.acquisition import blur, integrate_pixels, camera_noise
from sim_forward.optics import detection, centered_otf
from sim_forward.export import export_run


@pytest.fixture
def config():
    return SimulationConfig(camera_shape=(32, 32))


@pytest.mark.parametrize('kwargs', [dict(na=2), dict(modulation=-.1), dict(emission_um=0),
    dict(oversampling=1), dict(seed=-1), dict(background_electrons=-1),
    dict(frequency_fraction=float('nan')), dict(camera_shape=(2.5, 5)),
    dict(phases_deg=(0, 0, 0)), dict(psf_extent_factor=.5), dict(excitation_um=.9)])
def test_invalid_config(kwargs):
    with pytest.raises(ValueError):
        SimulationConfig(**kwargs)


def test_default_geometry():
    c = SimulationConfig()
    assert c.camera_pixel_um == pytest.approx(.065)
    assert c.internal_pixel_um == pytest.approx(.01625)
    assert c.cutoff == pytest.approx(5.38461538)
    assert c.pattern_frequency == pytest.approx(4.3076923)
    assert c.beam_na == pytest.approx(1.0510769)


@pytest.mark.parametrize('modulation', [0, .8, 1])
@pytest.mark.parametrize('angle', [0, 60, 120])
def test_field_interference(config, modulation, angle):
    c = replace(config, modulation=modulation)
    g = Grid.from_config(c)
    r = two_beam(g, c, angle, 120)
    theta = np.deg2rad(angle)
    analytic = 1 + modulation * np.cos(2*np.pi*c.pattern_frequency * (
        np.cos(theta)*g.x[None, :] + np.sin(theta)*g.y[:, None]) + 2*np.pi/3)
    np.testing.assert_allclose(r.intensity, analytic, atol=2e-14)
    assert r.pupil['beam_na'] <= c.na
    pol = r.pupil['s_polarization_xyz']
    assert np.dot(pol[:2], [np.cos(theta), np.sin(theta)]) == pytest.approx(0, abs=1e-15)
    if modulation == 1:
        # Equal counter-propagating beams yield a real standing field.
        assert np.max(abs((r.field1+r.field2).imag)) < 1e-15


def test_psf_and_cache(config):
    o = detection(config)
    assert detection(config) is o
    assert detection(replace(config, seed=99, modulation=0)) is o
    assert o.psf.shape[0] % 2 == 1
    assert o.psf.min() >= 0
    assert o.psf.sum() == pytest.approx(1)
    mid = o.psf.shape[0] // 2
    assert o.otf[mid, mid] == pytest.approx(1)
    assert np.argmax(o.psf) == np.ravel_multi_index((mid, mid), o.psf.shape)
    np.testing.assert_allclose(o.psf, o.psf[::-1, ::-1], atol=1e-14)
    # Fourier convention exactly recovers the original centered PSF.
    np.testing.assert_allclose(np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(o.otf))).real, o.psf, atol=1e-16)


def test_known_frequency_attenuation(config):
    o = detection(config)
    n = o.psf.shape[0]; k = 4
    x = np.arange(3*n)
    wave = np.broadcast_to(1 + .5*np.cos(2*np.pi*k*x/n), (3*n, 3*n))
    out = blur(wave, o.psf)[n:2*n, n:2*n]
    coefficient = 2 * np.mean((out-1) * np.cos(2*np.pi*k*np.arange(n)/n))
    expected = .5 * o.otf[n//2, n//2+k].real
    assert coefficient == pytest.approx(expected, abs=1e-12)
    assert 0 < coefficient < .5


def test_phase_average_and_zero_modulation(config):
    r = simulate(config)
    for angle in range(3):
        np.testing.assert_allclose(r.sim_signal[angle].mean(axis=0), r.widefield_signal, atol=5e-12)
    uniform = simulate(replace(config, modulation=0))
    np.testing.assert_allclose(uniform.sim_signal, np.broadcast_to(uniform.widefield_signal, uniform.sim_signal.shape), atol=1e-12)
    assert r.sim_signal.min() >= 0
    assert r.sim_signal.shape == (3, 3, 32, 32)
    np.testing.assert_allclose(r.sim_expected, r.sim_signal + config.background_electrons)


def test_linear_boundary_and_centering():
    data = np.zeros((32, 32)); data[0, 0] = 1
    kernel = np.ones((5, 5))/25
    out = blur(data, kernel)
    assert out[0, 0] == pytest.approx(1/25)
    assert np.max(abs(out[-3:, -3:])) < 1e-15
    data[:] = 0; data[16, 16] = 1
    out = blur(data, np.array([[0,0,0], [0,1,0], [0,0,0]]))
    assert np.unravel_index(out.argmax(), out.shape) == (16,16)


def test_pixel_brightness():
    for s in (2, 4, 8):
        np.testing.assert_array_equal(integrate_pixels(np.ones((16*s, 16*s)), s), np.ones((16,16)))


def test_noise():
    expectation = np.full(300000, 50.)
    a = camera_noise(expectation, 2, np.random.default_rng(10))
    b = camera_noise(expectation, 2, np.random.default_rng(10))
    np.testing.assert_array_equal(a, b)
    assert abs(a.mean()-50) < .05
    assert abs(a.var()-54) < .5
    dark = camera_noise(np.zeros(1000), 2, np.random.default_rng(10))
    assert dark.min() < 0
    assert dark.dtype == np.float64


def test_synthetic_reproducible(config):
    g = Grid.from_config(config)
    a, b = synthetic(g), synthetic(g)
    np.testing.assert_array_equal(a.data, b.data)
    assert a.metadata['point_pairs'][0]['separation_um'] == .1


def test_import_physical_geometry(tmp_path):
    source = np.zeros((8, 8), dtype=np.float32); source[2:6, 2:6] = 10
    path = tmp_path/'specimen.tif'; tifffile.imwrite(path, source)
    g = Grid((16, 16), .1)
    s = imported(path, .1, g, license='user-supplied')
    assert s.data.sum() == pytest.approx(16)
    np.testing.assert_allclose(s.data[4:12, 4:12], source/10, atol=1e-14)
    assert s.metadata['normalization_divisor'] == 10
    assert s.metadata['original_fov_um'] == [.8, .8]
    # Double the physical source sampling => four times the integrated area.
    assert imported(path, .2, g).data.sum() == pytest.approx(64)
    # Pixel-area downsampling preserves integrated density exactly.
    small = imported(path, .1, Grid((2,2), .4))
    assert small.data.sum() * .4**2 == pytest.approx(16*.1**2)
    crop = imported(path, .1, Grid((2,2), .1))
    np.testing.assert_array_equal(crop.data, 1)


@pytest.mark.parametrize('bad', [np.full((4,4), -1.), np.full((4,4), np.nan), np.zeros((2,4,4)), np.zeros((4,4,3))])
def test_import_rejects_invalid(tmp_path, bad):
    path = tmp_path/'bad.tif'; tifffile.imwrite(path, bad, photometric='minisblack')
    with pytest.raises(ValueError, match='2D grayscale'):
        imported(path, .1, Grid((4,4), .1))


def test_png_and_missing_sampling(tmp_path):
    path = tmp_path/'gray.png'; Image.fromarray(np.ones((4,4), dtype=np.uint8)).save(path)
    assert imported(path, .1, Grid((4,4), .1)).data.sum() == pytest.approx(16)
    with pytest.raises(ValueError, match='pixel size'):
        imported(path, None, Grid((4,4), .1))
    Image.fromarray(np.zeros((4,4,3), dtype=np.uint8)).save(path)
    with pytest.raises(ValueError, match='grayscale'):
        imported(path, .1, Grid((4,4), .1))


def test_exports(tmp_path, config):
    r = simulate(config)
    directory = export_run(r, tmp_path, make_figures=False)
    other = export_run(r, tmp_path, make_figures=False)
    assert directory != other
    with np.load(directory/'scientific_arrays.npz') as arrays:
        np.testing.assert_array_equal(arrays['sim_noisy'], r.sim_noisy)
        np.testing.assert_array_equal(arrays['ground_truth'], r.specimen.data)
        np.testing.assert_array_equal(arrays['otf'], r.optics.otf)
    np.testing.assert_array_equal(tifffile.imread(directory/'sim_noisy.tiff'), r.sim_noisy.reshape(9,32,32))
    meta = json.loads((directory/'metadata.json').read_text())
    assert [(m['angle_index'], m['phase_index']) for m in meta['tiff_frame_mapping']] == [(a,p) for a in range(3) for p in range(3)]
    assert meta['seed'] == 12345
    assert meta['units']['length'] == 'µm'
    assert meta['software']['psfmodels'] == '0.3.3'


def test_provider_is_replaceable(config):
    from dataclasses import replace
    def uniform_provider(grid, c, angle, phase):
        return two_beam(grid, replace(c, modulation=0), angle, phase)
    r = simulate(config, provider=uniform_provider)
    np.testing.assert_allclose(r.sim_signal, np.broadcast_to(r.widefield_signal, r.sim_signal.shape), atol=1e-12)


def test_sampling_and_kernel_convergence():
    from sim_forward.validation import convergence
    report = convergence()
    assert report['sampling_4_to_8_relative_L2_error'] < .01
    assert report['kernel_extent_1_to_2_relative_L2_error'] < .01


def test_generated_specimen_sampling():
    c = SimulationConfig(camera_shape=(64,64))
    coarse = simulate(c)
    fine = simulate(replace(c, oversampling=8))
    assert np.linalg.norm(coarse.sim_signal-fine.sim_signal) / np.linalg.norm(fine.sim_signal) < .01
